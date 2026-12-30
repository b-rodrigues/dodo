#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::for_kv_map, clippy::needless_borrow, clippy::too_many_arguments, dead_code)]
//! Interpreter command handlers for Stata 19 `[META]`:
//! - `meta set`, `meta esize`, `meta psycorr`, `meta update`, `meta query`, `meta clear`
//! - `meta summarize`, `meta regress`, `meta bias`, `meta trimfill`
//! - `meta forestplot`, `meta funnelplot`, `meta galbraithplot`, `meta labbeplot`
//! - `meta meregress`, `meta multilevel`, `meta mvregress`
//! - `estat bubbleplot`, `estat group`, `estat heterogeneity`, `estat recovariance`, `estat sd`
//! - `predict` after `meta regress`, `meta meregress`, `meta multilevel`, `meta mvregress`

use std::collections::{BTreeMap, HashMap};

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset};
use crate::errors::rc_err;
use crate::expression::format_with_stata_fmt;
use crate::interpreter::parser::*;
use crate::interpreter::Interpreter;
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::meta::bias::{
    run_begg_test, run_bias_regression, run_trimfill, BiasTestKind, TrimFillEstimator,
};
use crate::meta::esize::{
    run_meta_esize, run_meta_set, MetaEsizeOptions, MetaSetOptions, ZeroCellsMode, ZeroCellsScope,
};
use crate::meta::meregress::{
    fit_meta_meregress, parse_custom_cov_matrix, MetaMeOptions, MetaMeResult, ReCovKind,
    ReLevelSpec,
};
use crate::meta::mvregress::{
    fit_meta_mvregress, MetaMvOptions, MetaMvResult, MvCovKind, MvMethod, MvSeMode, MvStudy,
};
use crate::meta::plots::{
    model_subtitle, pool_note, render_bivariate_forest_svg, render_forest_svg,
    render_funnel_faceted_svg, render_funnel_svg, render_labbe_svg, render_scatter_line_svg,
    ForestPlotSpec, ForestRow, FunnelPlotSpec,
};
use crate::meta::psycorr::{
    load_psycorr_options_from_dataset, run_meta_psycorr, DichSpec, ImputeSpec, MetaPsycorrOptions,
    RelSpec, URatioSpec,
};
use crate::meta::regress::{fit_meta_regress, MetaRegOptions, MetaRegResult};
use crate::meta::summarize::{
    inv_ftukey_n, inv_ftukey_study, pool_studies, wilson_ci, PoolOptions, TransformKind,
    TransformSpec,
};
use crate::meta::{
    clear_meta_all, fmt_level, read_group_labels, read_num_col, read_str_col, set_char,
    set_or_replace_num_var, z_crit, MetaMethod, MetaModel, MetaSettings,
};
use crate::output::println;
use crate::regression::{
    expand_rhs_design_with_cons, normal_cdf, t_inv_two_sided, t_two_sided_p, DesignTerm,
    FittedRegression, ModelKind, VceMode,
};

fn subset_pool_options(base: &PoolOptions, idxs: &[usize]) -> PoolOptions {
    let mut sub = base.clone();
    if let Some((ref a, ref b, ref c, ref d)) = base.binary_2x2 {
        sub.binary_2x2 = Some((
            idxs.iter().map(|&i| a[i]).collect(),
            idxs.iter().map(|&i| b[i]).collect(),
            idxs.iter().map(|&i| c[i]).collect(),
            idxs.iter().map(|&i| d[i]).collect(),
        ));
    }
    if let Some(ref w) = base.icma_weights {
        sub.icma_weights = Some(idxs.iter().map(|&i| w[i]).collect());
    }
    sub
}

fn split_top_level_commas(s: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut in_quotes = false;
    let mut start = 0usize;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_quotes = !in_quotes,
            '(' if !in_quotes => depth += 1,
            ')' if !in_quotes => depth = (depth - 1).max(0),
            ',' if !in_quotes && depth == 0 => {
                out.push(s[start..i].trim());
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(s[start..].trim());
    out
}

fn is_group_cell_missing(ds: &Dataset, varname: &str, row: usize) -> bool {
    let Some(ci) = ds.variable_index(varname) else {
        return true;
    };
    match &ds.rows[row][ci] {
        Cell::Missing | Cell::ExtendedMissing(_) => true,
        Cell::Number(v) => !v.is_finite(),
        Cell::String(s) => s.trim().is_empty(),
    }
}

fn stata_abbrev(input: &str, full: &str, min_len: usize) -> bool {
    crate::meta::stata_abbrev(input, full, min_len)
}

fn opt_flag(opt: &str, full: &str, min_len: usize) -> bool {
    let t = opt.trim().trim_end_matches(',').trim();
    if t.contains('(') {
        return false;
    }
    stata_abbrev(t, full, min_len)
}

fn opt_paren(opt: &str, full: &str, min_len: usize) -> Option<String> {
    let t = opt.trim().trim_end_matches(',').trim();
    let open = t.find('(')?;
    let close = t.rfind(')')?;
    if close < open {
        return None;
    }
    let name = t[..open].trim();
    if stata_abbrev(name, full, min_len) {
        Some(t[open + 1..close].to_string())
    } else {
        None
    }
}

fn reject_unknown_opts(
    opts: &[String],
    allowed_flags: &[(&str, usize)],
    allowed_parens: &[(&str, usize)],
) -> Result<(), String> {
    for opt in opts {
        let t = opt.trim().trim_end_matches(',').trim();
        if t.is_empty() {
            continue;
        }
        if let Some(paren_pos) = t.find('(') {
            let name = t[..paren_pos].trim();
            if allowed_parens
                .iter()
                .any(|&(full, min_len)| stata_abbrev(name, full, min_len))
            {
                continue;
            }
            let nl = name.to_ascii_lowercase();
            return Err(rc_err(198, format!("option {nl}() not allowed")));
        }
        if allowed_flags
            .iter()
            .any(|&(full, min_len)| stata_abbrev(t, full, min_len))
        {
            continue;
        }
        return Err(rc_err(198, format!("option {t} not allowed")));
    }
    Ok(())
}

fn read_meta_ns_opt(ds: &Dataset, ms: &MetaSettings, rows: &[usize]) -> Option<Vec<f64>> {
    if let Some(ref nv) = ms.nvar {
        if let Ok(col) = read_num_col(ds, nv) {
            return Some(rows.iter().map(|&i| col[i]).collect());
        }
    }
    if let Some((a, b, c, d)) = read_binary_2x2(ds, ms, rows) {
        return Some((0..rows.len()).map(|i| a[i] + b[i] + c[i] + d[i]).collect());
    }
    if let Some(ref sv) = ms.studysize_var {
        if let Ok(col) = read_num_col(ds, sv) {
            return Some(rows.iter().map(|&i| col[i]).collect());
        }
    }
    None
}

fn fmt_extra_num(v: f64) -> String {
    if !v.is_finite() {
        return String::new();
    }
    if (v - v.round()).abs() < 1e-9 && v.abs() < 1e12 {
        format!("{v:.0}")
    } else {
        format_with_stata_fmt(v, "%9.4g")
    }
}

fn delta_method_vcov<F: Fn(&[f64]) -> Vec<f64>>(
    map_fn: F,
    theta: &[f64],
    v_theta: &[Vec<f64>],
    out_len: usize,
) -> Vec<Vec<f64>> {
    if theta.is_empty() || v_theta.len() != theta.len() {
        return vec![vec![0.0_f64; out_len]; out_len];
    }
    let n = theta.len();
    let mut jac = vec![vec![0.0_f64; n]; out_len];
    let h = 1e-6;
    for j in 0..n {
        let step = h * theta[j].abs().max(1.0);
        let mut tp = theta.to_vec();
        let mut tm = theta.to_vec();
        tp[j] += step;
        tm[j] -= step;
        let fp = map_fn(&tp);
        let fm = map_fn(&tm);
        for i in 0..out_len.min(fp.len()).min(fm.len()) {
            jac[i][j] = (fp[i] - fm[i]) / (2.0 * step);
        }
    }
    let jv = crate::meta::mat_mul(&jac, v_theta);
    let mut out = crate::meta::mat_mul(&jv, &crate::meta::mat_t(&jac));
    for i in 0..out_len {
        if !out[i][i].is_finite() || out[i][i] < 0.0 {
            out[i][i] = 0.0;
        }
    }
    out
}

fn parse_rel_spec(raw: &str) -> RelSpec {
    let (v, sub) = split_comma(raw);
    let mut unrestricted = false;
    let mut idvar = None;
    let mut idvar_is_restricted = false;
    for tok in split_option_tokens(sub) {
        let tl = tok.to_ascii_lowercase();
        if let Some(iv) = parse_paren_option(&tok, &["restricted", "rest"]) {
            let ivt = iv.trim();
            if !ivt.is_empty() {
                idvar = Some(ivt.to_string());
                idvar_is_restricted = true;
            }
        } else if let Some(iv) = parse_paren_option(&tok, &["unrestricted", "unres"]) {
            let ivt = iv.trim();
            if !ivt.is_empty() {
                idvar = Some(ivt.to_string());
                idvar_is_restricted = false;
            }
        } else if tl == "unrestricted" || tl == "unres" {
            unrestricted = true;
        } else if tl == "restricted" || tl == "rest" {
            unrestricted = false;
        } else if let Some(iv) = parse_paren_option(&tok, &["idvar", "ind"]) {
            let (ivn, ivsub) = split_comma(&iv);
            idvar = Some(ivn.trim().to_string());
            idvar_is_restricted = ivsub.to_ascii_lowercase().contains("restricted")
                && !ivsub.to_ascii_lowercase().contains("unrestricted");
        }
    }
    RelSpec {
        var: v.trim().to_string(),
        unrestricted,
        idvar,
        idvar_is_restricted,
    }
}

fn parse_u_spec(raw: &str) -> URatioSpec {
    let (v, sub) = split_comma(raw);
    let mut is_true = false;
    let mut idvar = None;
    let mut idvar_is_observed = false;
    for tok in split_option_tokens(sub) {
        let tl = tok.to_ascii_lowercase();
        if let Some(iv) = parse_paren_option(&tok, &["observed", "obs"]) {
            let ivt = iv.trim();
            if !ivt.is_empty() {
                idvar = Some(ivt.to_string());
                idvar_is_observed = true;
            }
        } else if let Some(iv) = parse_paren_option(&tok, &["true"]) {
            let ivt = iv.trim();
            if !ivt.is_empty() {
                idvar = Some(ivt.to_string());
                idvar_is_observed = false;
            }
        } else if tl == "true" {
            is_true = true;
        } else if tl == "observed" || tl == "obs" {
            is_true = false;
        } else if let Some(iv) = parse_paren_option(&tok, &["idvar", "ind"]) {
            let (ivn, ivsub) = split_comma(&iv);
            idvar = Some(ivn.trim().to_string());
            idvar_is_observed = ivsub.to_ascii_lowercase().contains("observed");
        }
    }
    URatioSpec {
        var: v.trim().to_string(),
        is_true,
        idvar,
        idvar_is_observed,
    }
}

fn parse_dich_spec(raw: &str) -> DichSpec {
    let s = raw.trim();
    if let Ok(v) = s.parse::<f64>() {
        DichSpec::Constant(v)
    } else {
        DichSpec::Var(s.to_string())
    }
}

fn parse_impute_spec(raw: &str) -> Result<ImputeSpec, String> {
    let (m, sub) = split_comma(raw);
    let mt = m.trim();
    if stata_abbrev(mt, "perfect", 4) {
        Ok(ImputeSpec::Perfect)
    } else if stata_abbrev(mt, "mean", 4) {
        Ok(ImputeSpec::Mean)
    } else if stata_abbrev(mt, "wmean", 5) {
        Ok(ImputeSpec::Wmean)
    } else if stata_abbrev(mt, "none", 4) {
        Ok(ImputeSpec::None)
    } else if stata_abbrev(mt, "bootstrap", 4) {
        let mut seed = None;
        for tok in split_option_tokens(sub) {
            if let Some(s) = opt_paren(&tok, "rseed", 5).or_else(|| opt_paren(&tok, "seed", 4)) {
                let sv: u64 = s
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid seed({s}) in impute()")))?;
                seed = Some(sv);
            } else {
                return Err(rc_err(198, format!("invalid impute() suboption: {tok}")));
            }
        }
        Ok(ImputeSpec::Bootstrap { seed })
    } else {
        Err(rc_err(198, format!("invalid impute({raw})")))
    }
}

fn expand_design_matrix(
    ds: &Dataset,
    rows: &[usize],
    tokens: &[String],
) -> Result<(Vec<Vec<f64>>, Vec<String>, Vec<DesignTerm>), String> {
    let (names, terms) = expand_rhs_design_with_cons(ds, tokens, rows, false)?;
    let mut mat = Vec::with_capacity(rows.len());
    for &ri in rows {
        let mut r = Vec::with_capacity(terms.len());
        for t in &terms {
            r.push(t.eval(&ds.rows[ri]).unwrap_or(f64::NAN));
        }
        mat.push(r);
    }
    Ok((mat, names, terms))
}

#[allow(clippy::too_many_arguments)]
fn build_meta_fitted_reg(
    depvar: String,
    names: Vec<String>,
    terms: Vec<DesignTerm>,
    coefs: Vec<f64>,
    ses: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    noconstant: bool,
    sample_mask: Vec<bool>,
    n_obs: usize,
    df_m: usize,
    df_r: usize,
    rmse: f64,
    r2: f64,
    r2_a: f64,
    rss: f64,
    f_stat: Option<f64>,
    chi2: Option<f64>,
    ll: Option<f64>,
    rank: usize,
) -> FittedRegression {
    FittedRegression {
        kind: ModelKind::Ols,
        depvar_col: 0,
        depvar_name: depvar,
        term_names: names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        ll,
        ll_0: None,
        chi2,
        r2_p: None,
        rank,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    }
}

fn expand_varlist_wildcards(ds: &Dataset, raw: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in split_names(raw) {
        if let Some((start, end)) = tok.split_once('-') {
            let s_idx = ds
                .column_index(start.trim())
                .map_err(|_| rc_err(111, format!("variable {start} not found")))?;
            let e_idx = ds
                .column_index(end.trim())
                .map_err(|_| rc_err(111, format!("variable {end} not found")))?;
            let (lo, hi) = if s_idx <= e_idx {
                (s_idx, e_idx)
            } else {
                (e_idx, s_idx)
            };
            for v in &ds.variables[lo..=hi] {
                out.push(v.name.clone());
            }
        } else if tok.contains('*') || tok.contains('?') {
            let mut matched = Vec::new();
            for v in &ds.variables {
                if wildcard_match(&tok, &v.name) {
                    matched.push(v.name.clone());
                }
            }
            if matched.is_empty() {
                return Err(rc_err(111, format!("variable {tok} not found")));
            }
            out.extend(matched);
        } else {
            // Confirm variable exists or allow case-insensitive match
            let name = resolve_var_name(ds, &tok)
                .ok_or_else(|| rc_err(111, format!("variable {tok} not found")))?;
            out.push(name);
        }
    }
    Ok(out)
}

fn wildcard_match(pat: &str, text: &str) -> bool {
    let p: Vec<char> = pat.chars().collect();
    let t: Vec<char> = text.chars().collect();
    let (m, n) = (p.len(), t.len());
    let mut dp = vec![vec![false; n + 1]; m + 1];
    dp[0][0] = true;
    for i in 1..=m {
        if p[i - 1] == '*' {
            dp[i][0] = dp[i - 1][0];
        }
    }
    for i in 1..=m {
        for j in 1..=n {
            if p[i - 1] == '*' {
                dp[i][j] = dp[i - 1][j] || dp[i][j - 1];
            } else if p[i - 1] == '?' || p[i - 1] == t[j - 1] {
                dp[i][j] = dp[i - 1][j - 1];
            }
        }
    }
    dp[m][n]
}

fn resolve_var_name(ds: &Dataset, name: &str) -> Option<String> {
    if ds.variable_index(name).is_some() {
        return Some(name.to_string());
    }
    // Check unambiguous prefix abbreviation (min 1 char if exact match failed)
    let matches: Vec<&str> = ds
        .variables
        .iter()
        .map(|v| v.name.as_str())
        .filter(|vn| vn.starts_with(name))
        .collect();
    if matches.len() == 1 {
        return Some(matches[0].to_string());
    }
    None
}

fn parse_model_method_opts(
    opts: &[String],
    default_model: MetaModel,
    default_method: MetaMethod,
    is_psycorr: bool,
) -> Result<(MetaModel, MetaMethod, Option<f64>, Option<f64>), String> {
    let mut model = default_model;
    let mut method = default_method;
    let mut tau2_fixed: Option<f64> = None;
    let mut i2_fixed: Option<f64> = None;
    let mut saw_model: Option<MetaModel> = None;
    let check_conflict = |prev: Option<MetaModel>, next: MetaModel| -> Result<(), String> {
        if let Some(p) = prev {
            if p != next {
                return Err(rc_err(
                    198,
                    "only one of random(), common(), or fixed() may be specified",
                ));
            }
        }
        Ok(())
    };

    for opt in opts {
        if opt_flag(opt, "random", 3) || opt_flag(opt, "re", 2) {
            check_conflict(saw_model, MetaModel::Random)?;
            model = MetaModel::Random;
            if saw_model.is_none() {
                method = if is_psycorr {
                    MetaMethod::Icma
                } else {
                    MetaMethod::Reml
                };
            }
            saw_model = Some(MetaModel::Random);
        } else if let Some(inner) = opt_paren(opt, "random", 3) {
            check_conflict(saw_model, MetaModel::Random)?;
            model = MetaModel::Random;
            let il = inner.trim().to_ascii_lowercase();
            if il.is_empty() {
                method = if is_psycorr { MetaMethod::Icma } else { MetaMethod::Reml };
            } else if let Some(m) = MetaMethod::parse_re(&il) {
                method = m;
            } else {
                return Err(rc_err(198, format!("invalid random() method: {inner}")));
            }
            saw_model = Some(MetaModel::Random);
        } else if opt_flag(opt, "common", 3) || opt_flag(opt, "ce", 2) {
            check_conflict(saw_model, MetaModel::Common)?;
            model = MetaModel::Common;
            method = MetaMethod::InvVariance;
            saw_model = Some(MetaModel::Common);
        } else if let Some(inner) = opt_paren(opt, "common", 3) {
            check_conflict(saw_model, MetaModel::Common)?;
            model = MetaModel::Common;
            let il = inner.trim().to_ascii_lowercase();
            if il.is_empty() {
                method = MetaMethod::InvVariance;
            } else if let Some(m) = MetaMethod::parse_cefe(&il) {
                method = m;
            } else {
                return Err(rc_err(198, format!("invalid common() method: {inner}")));
            }
            saw_model = Some(MetaModel::Common);
        } else if opt_flag(opt, "fixed", 2) || opt_flag(opt, "fe", 2) {
            check_conflict(saw_model, MetaModel::Fixed)?;
            model = MetaModel::Fixed;
            method = MetaMethod::InvVariance;
            saw_model = Some(MetaModel::Fixed);
        } else if let Some(inner) = opt_paren(opt, "fixed", 2) {
            check_conflict(saw_model, MetaModel::Fixed)?;
            model = MetaModel::Fixed;
            let il = inner.trim().to_ascii_lowercase();
            if il.is_empty() {
                method = MetaMethod::InvVariance;
            } else if let Some(m) = MetaMethod::parse_cefe(&il) {
                method = m;
            } else {
                return Err(rc_err(198, format!("invalid fixed() method: {inner}")));
            }
            saw_model = Some(MetaModel::Fixed);
        } else if let Some(inner) = opt_paren(opt, "tau2", 4) {
            let v: f64 = inner
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid tau2({inner})")))?;
            if v < 0.0 {
                return Err(rc_err(198, "tau2() must be nonnegative"));
            }
            tau2_fixed = Some(v);
            model = MetaModel::Random;
            method = MetaMethod::Reml;
        } else if let Some(inner) = opt_paren(opt, "i2", 2) {
            let v: f64 = inner
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid i2({inner})")))?;
            if !(0.0..100.0).contains(&v) {
                return Err(rc_err(198, "i2() must be in [0, 100)"));
            }
            i2_fixed = Some(v);
            model = MetaModel::Random;
            method = MetaMethod::Reml;
        } else if let Some(m) = (!opt.contains('(')).then(|| MetaMethod::parse_any(&opt.trim().trim_end_matches(',').to_ascii_lowercase())).flatten() {
            method = m;
            if matches!(
                m,
                MetaMethod::Reml
                    | MetaMethod::Mle
                    | MetaMethod::Ebayes
                    | MetaMethod::Dlaird
                    | MetaMethod::Sjonkman
                    | MetaMethod::Hedges
                    | MetaMethod::Hschmidt
                    | MetaMethod::Icma
            ) {
                model = MetaModel::Random;
            }
        }
    }
    Ok((model, method, tau2_fixed, i2_fixed))
}

fn has_explicit_model_method(opts: &[String]) -> bool {
    opts.iter().any(|opt| {
        opt_flag(opt, "random", 3)
            || opt_flag(opt, "re", 2)
            || opt_paren(opt, "random", 3).is_some()
            || opt_flag(opt, "common", 3)
            || opt_flag(opt, "ce", 2)
            || opt_paren(opt, "common", 3).is_some()
            || opt_flag(opt, "fixed", 2)
            || opt_flag(opt, "fe", 2)
            || opt_paren(opt, "fixed", 2).is_some()
            || opt_paren(opt, "tau2", 4).is_some()
            || opt_paren(opt, "i2", 2).is_some()
            || (!opt.contains('(')
                && MetaMethod::parse_any(
                    &opt.trim().trim_end_matches(',').to_ascii_lowercase(),
                )
                .is_some())
    })
}

fn parse_se_adj(opts: &[String]) -> Result<(bool, bool), String> {
    let mut kh = false;
    let mut trunc = false;
    for opt in opts {
        if let Some(inner) = opt_paren(opt, "se", 2) {
            let toks: Vec<&str> = inner
                .split(|c: char| c == ',' || c.is_whitespace())
                .filter(|s| !s.is_empty())
                .collect();
            if toks.is_empty() {
                return Err(rc_err(198, format!("invalid se({inner})")));
            }
            for t in toks {
                if stata_abbrev(t, "khartung", 2) || t.eq_ignore_ascii_case("kh") {
                    kh = true;
                } else if stata_abbrev(t, "truncated", 5) {
                    trunc = true;
                } else {
                    return Err(rc_err(198, format!("invalid se({inner})")));
                }
            }
            if !kh {
                return Err(rc_err(198, format!("invalid se({inner})")));
            }
        }
    }
    Ok((kh, trunc))
}

fn parse_level_opt(opts: &[String], default_level: f64) -> Result<f64, String> {
    for opt in opts {
        if let Some(inner) = opt_paren(opt, "level", 2) {
            let v: f64 = inner
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            if !(10.0..=99.99).contains(&v) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            return Ok(v);
        }
    }
    Ok(default_level)
}

fn parse_fmt_opt(opts: &[String], specs: &[(&str, usize)], default_fmt: &str) -> String {
    for opt in opts {
        for &(full, min_len) in specs {
            if let Some(inner) = opt_paren(opt, full, min_len) {
                let s = inner.trim();
                if !s.is_empty() {
                    return s.to_string();
                }
            }
        }
    }
    default_fmt.to_string()
}

fn print_meta_regress_output(
    res: &MetaRegResult,
    show_meta_hdr: bool,
    noheader: bool,
    notable: bool,
    eform: bool,
    level: f64,
    cfmt: &str,
    pfmt_tbl: &str,
    pfmt_hdr: &str,
) {
    if !noheader {
        if show_meta_hdr {
            println!();
            println!("  Effect-size label: {}", res.eslabel);
            println!("        Effect size: {}", res.esvar);
            println!("          Std. err.: {}", res.sevar);
        }
        println!();
        println!(
            "{:<38} Number of obs   = {:>7}",
            if res.multiplicative {
                "Multiplicative meta-regression"
            } else if res.model == MetaModel::Random {
                "Random-effects meta-regression"
            } else {
                "Fixed-effects meta-regression"
            },
            res.n
        );
        println!(
            "{:<38} Residual heterogeneity:",
            format!("Method: {}", res.method.label())
        );
        if res.model == MetaModel::Random {
            println!("{:>56} = {:>8}", "tau2", format_with_stata_fmt(res.tau2, "%9.4g"));
            println!("{:>56} = {:>8.2}", "I2 (%)", res.i2_res);
            println!("{:>56} = {:>8.2}", "H2", res.h2_res);
            println!("{:>56} = {:>8.2}", "R-squared (%)", res.r2);
        } else if res.multiplicative {
            println!("{:>56} = {:>8.2}", "Dispersion phi", res.phi);
        }
        if let Some(f) = res.f_stat {
            println!("{:>45}({}, {}) = {:>8.2}", "Model F", res.df_m, res.df_r, f);
            println!("{:>56} = {:>8}", "Prob > F", fmt_pval(res.p_model, pfmt_hdr));
        } else if let Some(c2) = res.chi2 {
            println!("{:>48}({}) = {:>8.2}", "Wald chi2", res.df_m, c2);
            println!("{:>56} = {:>8}", "Prob > chi2", fmt_pval(res.p_model, pfmt_hdr));
        }
    }
    if !notable {
        let crit = if res.use_t {
            t_inv_two_sided(1.0 - level / 100.0, res.df_r as f64)
        } else {
            z_crit(level)
        };
        println!();
        let sn = if res.use_t { "t" } else { "z" };
        let coef_hdr = if eform { "exp(b)" } else { "Coefficient" };
        println!(
            "{:>13} | {:>11}  {:>10}  {:>7}  {:>6}   [{:>2}% conf. interval]",
            res.esvar,
            coef_hdr,
            "Std. err.",
            sn,
            format!("P>|{sn}|"),
            fmt_level(level)
        );
        println!("--------------+----------------------------------------------------------------");
        for j in 0..res.p {
            let lo_raw = res.b[j] - crit * res.se[j];
            let hi_raw = res.b[j] + crit * res.se[j];
            let b = if eform { res.b[j].exp() } else { res.b[j] };
            let se_j = if eform {
                res.b[j].exp() * res.se[j]
            } else {
                res.se[j]
            };
            let lo = if eform { lo_raw.exp() } else { lo_raw };
            let hi = if eform { hi_raw.exp() } else { hi_raw };
            println!(
                "{:>13} | {:>11}  {:>10}  {:>7.2}  {:>6}   {:>10} {:>10}",
                res.col_names[j],
                fmt_num(b, cfmt),
                fmt_num(se_j, cfmt),
                res.stats[j],
                fmt_pval(res.pvals[j], pfmt_tbl),
                fmt_num(lo, cfmt),
                fmt_num(hi, cfmt),
            );
        }
        println!("--------------+----------------------------------------------------------------");
        println!(
            "Test of residual homogeneity: Q_res = chi2({}) = {:>6.2}   Prob > Q_res = {:>6}",
            res.df_q_res,
            res.q_res,
            fmt_pval(res.p_q_res, pfmt_hdr)
        );
    }
}

fn fmt_num(v: f64, fmt: &str) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    format_with_stata_fmt(v, fmt)
}

fn fmt_pval(p: f64, fmt: &str) -> String {
    if !p.is_finite() {
        return ".".to_string();
    }
    format_with_stata_fmt(p, fmt)
}

fn read_icma_weights(ds: &Dataset, ms: &MetaSettings, rows: &[usize]) -> Option<Vec<f64>> {
    if !ms.is_psycorr {
        return None;
    }
    let ns = read_num_col(ds, "_meta_studysize").ok()?;
    let aa = read_num_col(ds, "_meta_A").ok()?;
    Some(
        rows.iter()
            .map(|&i| {
                let n_i = ns[i];
                let a_i = aa[i];
                if n_i.is_finite() && a_i.is_finite() && n_i > 0.0 {
                    n_i * a_i * a_i
                } else {
                    f64::NAN
                }
            })
            .collect(),
    )
}

fn print_meta_settings_header(ms: &MetaSettings, quiet: bool) {
    if quiet {
        return;
    }
    println!();
    println!("Meta-analysis setting information");
    println!("  Study information");
    println!("    No. of studies: {:>3}", ms.k);
    if let Some(ref sl) = ms.studylabel_var {
        println!("       Study label: {sl}");
    } else {
        println!("       Study label: Generic");
    }
    if let Some(ref ss) = ms.studysize_var {
        println!("        Study size: {ss}");
    } else {
        println!("        Study size: N/A");
    }
    println!("  Data information");
    println!("         Data type: {}", ms.datatype);
    println!("         Variables: {}", ms.datavars);
    if let Some(ref zc) = ms.zcadj {
        println!("  Zero-cells adj.: {zc}");
    }
    println!("  Effect size");
    let type_str = if ms.estype.eq_ignore_ascii_case("generic") {
        "<generic>"
    } else {
        &ms.estype
    };
    println!("              Type: {type_str}");
    println!("             Label: {}", ms.eslabel);
    println!("          Variable: {}", ms.esvar);
    if ms.estype == "hedgesg" {
        println!(
            "   Bias correction: {}",
            if ms.esopt_exact { "Exact" } else { "Approximate" }
        );
    }
    if ms.estype == "hedgesg" || ms.estype == "cohend" {
        println!(
            "    Std. err. adj.: {}",
            if ms.esopt_holkinse { "Hedges-Olkin" } else { "None" }
        );
    }
    println!("  Precision");
    println!(
        "         Std. err.: {}",
        if ms.cilvar.is_some() { "_meta_se" } else { &ms.sevar }
    );
    println!("                CI: [_meta_cil, _meta_ciu]");
    if let (Some(ref cl), Some(ref cu)) = (&ms.cilvar, &ms.ciuvar) {
        println!(
            "          CI level: {}%, controlled by level()",
            fmt_level(ms.level)
        );
        println!("           User CI: [{cl}, {cu}]");
        println!(
            "     User CI level: {}%, controlled by civarlevel()",
            fmt_level(ms.civarlevel)
        );
    } else {
        println!("          CI level: {}%", fmt_level(ms.level));
    }
    println!("  Model and method");
    println!("             Model: {}", ms.model.label());
    println!("            Method: {}", ms.method.setting_label(ms.is_barebones));
}

fn read_binary_2x2(
    ds: &Dataset,
    ms: &MetaSettings,
    rows: &[usize],
) -> Option<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    let (v1, v2, v3, v4) = (
        ms.n11var.as_deref()?,
        ms.n12var.as_deref()?,
        ms.n21var.as_deref()?,
        ms.n22var.as_deref()?,
    );
    let c1 = read_num_col(ds, v1).ok()?;
    let c2 = read_num_col(ds, v2).ok()?;
    let c3 = read_num_col(ds, v3).ok()?;
    let c4 = read_num_col(ds, v4).ok()?;
    let a = rows.iter().map(|&i| c1[i]).collect();
    let b = rows.iter().map(|&i| c2[i]).collect();
    let c = rows.iter().map(|&i| c3[i]).collect();
    let d = rows.iter().map(|&i| c4[i]).collect();
    Some((a, b, c, d))
}

impl Interpreter {
    fn meta_valid_rows(
        &self,
        ms: &MetaSettings,
        qualifiers: &crate::interpreter::Qualifiers,
    ) -> Result<(Vec<usize>, Vec<f64>, Vec<f64>, Vec<String>), String> {
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let mask = self.selected_mask(ds, qualifiers)?;
        let es_all = read_num_col(ds, &ms.esvar)?;
        let se_all = read_num_col(ds, &ms.sevar)?;
        let id_all = read_num_col(ds, "_meta_id").ok();
        let labels_all = if ds.variable_index("_meta_studylabel").is_some() {
            read_str_col(ds, "_meta_studylabel")?
        } else if let Some(ref sv) = ms.studylabel_var {
            read_str_col(ds, sv)?
        } else {
            (1..=ds.row_count()).map(|i| format!("Study {i}")).collect()
        };
        let mut rows = Vec::new();
        let mut es = Vec::new();
        let mut se = Vec::new();
        let mut labels = Vec::new();
        for i in 0..ds.row_count() {
            if !mask[i] {
                continue;
            }
            if let Some(ref ids) = id_all {
                if !ids[i].is_finite() {
                    continue;
                }
            }
            if es_all[i].is_finite() && se_all[i].is_finite() && se_all[i] > 0.0 {
                rows.push(i);
                es.push(es_all[i]);
                se.push(se_all[i]);
                labels.push(labels_all[i].clone());
            }
        }
        Ok((rows, es, se, labels))
    }

    pub(super) fn exec_meta(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub, after) = if let Some(comma_pos) = trimmed.find(',') {
            let (first, rest_after_first) = split_word(trimmed[..comma_pos].trim());
            if rest_after_first.is_empty() {
                (first, &trimmed[comma_pos..])
            } else {
                split_word(trimmed)
            }
        } else {
            split_word(trimmed)
        };
        let sub_low = sub.to_ascii_lowercase();
        match sub_low.as_str() {
            "set" => self.exec_meta_set(after, quiet),
            "esize" | "esi" | "esiz" => self.exec_meta_esize(after, quiet),
            "psycorr" | "psy" | "psyc" | "psyco" | "psycor" => {
                self.exec_meta_psycorr(after, quiet)
            }
            "update" | "up" | "upd" | "upda" | "updat" => self.exec_meta_update(after, quiet),
            "query" | "q" | "qu" | "que" | "quer" => self.exec_meta_query(after, quiet),
            "clear" | "cl" | "cle" | "clea" => {
                if !after.trim().is_empty() {
                    return Err(rc_err(
                        198,
                        format!("unexpected tokens with meta clear: {}", after.trim()),
                    ));
                }
                self.exec_meta_clear(quiet)
            }
            "summarize" | "sum" | "summ" | "summa" | "summar" | "summari" | "summariz" | "su" => {
                self.exec_meta_summarize(after, quiet)
            }
            "regress" | "reg" | "regr" | "regre" | "regres" => {
                self.exec_meta_regress(after, quiet)
            }
            "bias" | "bia" | "bi" => self.exec_meta_bias(after, quiet),
            "trimfill" | "trim" | "trimf" | "trimfi" | "trimfil" => {
                self.exec_meta_trimfill(after, quiet)
            }
            "forestplot" | "for" | "fore" | "fores" | "forest" | "forestp" | "forestpl"
            | "forestplo" => self.exec_meta_forestplot(after, quiet),
            "funnelplot" | "fun" | "funn" | "funne" | "funnel" | "funnelp" | "funnelpl"
            | "funnelplo" => self.exec_meta_funnelplot(after, quiet),
            "galbraithplot" | "gal" | "galb" | "galbr" | "galbra" | "galbrai" | "galbrait"
            | "galbraith" => self.exec_meta_galbraithplot(after, quiet),
            "labbeplot" | "lab" | "labb" | "labbe" => self.exec_meta_labbeplot(after, quiet),
            "meregress" | "mereg" | "meregr" | "meregre" | "meregres" => {
                self.exec_meta_meregress(after, quiet)
            }
            "multilevel" | "multi" | "multil" | "multile" | "multilev" | "multileve" => {
                self.exec_meta_multilevel(after, quiet)
            }
            "mvregress" | "mvreg" | "mvregr" | "mvregre" | "mvregres" => {
                self.exec_meta_mvregress(after, quiet)
            }
            "" => Err(rc_err(198, "meta requires a subcommand")),
            other => Err(rc_err(198, format!("unknown meta subcommand: {other}"))),
        }
    }

    fn exec_meta_set(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (main_clean, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("random", 3), ("re", 2), ("common", 3), ("ce", 2), ("fixed", 2), ("fe", 2),
                ("nometashow", 7), ("metashow", 5), ("nometastudylabel", 11),
                ("reml", 4), ("mle", 2), ("dlaird", 2), ("ebayes", 2), ("sjonkman", 2),
                ("hedges", 2), ("hschmidt", 2), ("icma", 4), ("invvariance", 3), ("iv", 2),
                ("mhaenszel", 2), ("mh", 2), ("peto", 4),
            ],
            &[
                ("random", 3), ("common", 3), ("fixed", 2), ("level", 2),
                ("civarlevel", 4), ("civartolerance", 4), ("studylabel", 6),
                ("studysize", 6), ("eslabel", 3),
            ],
        )?;
        let varnames = split_names(main_clean.trim());
        if varnames.len() < 2 || varnames.len() > 3 {
            return Err(rc_err(198, "meta set requires esvar sevar or esvar cilvar ciuvar"));
        }
        let (model, method, _, _) =
            parse_model_method_opts(&opts, MetaModel::Random, MetaMethod::Reml, false)?;
        let level = parse_level_opt(&opts, self.level)?;
        let mut civarlevel = 95.0;
        let mut civartolerance = 1e-6;
        let mut studylabel = None;
        let mut studysize = None;
        let mut eslabel = None;
        let mut nometashow = false;
        for opt in &opts {
            if let Some(v) = opt_paren(opt, "civarlevel", 4) {
                civarlevel = v.trim().parse().unwrap_or(95.0);
            } else if let Some(v) = opt_paren(opt, "civartolerance", 4) {
                civartolerance = v.trim().parse().unwrap_or(1e-6);
            } else if let Some(v) = opt_paren(opt, "studylabel", 6) {
                studylabel = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "studysize", 6) {
                studysize = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "eslabel", 3) {
                eslabel = Some(strip_quotes(v.trim()).to_string());
            } else if opt_flag(opt, "nometashow", 7) {
                nometashow = true;
            }
        }
        let mopts = MetaSetOptions {
            civarlevel,
            civartolerance,
            model,
            method,
            studylabel,
            studysize,
            eslabel,
            level,
            nometashow,
            cmdline: format!("meta set {}", rest.trim()),
        };
        let mask = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
            self.selected_mask(ds, &qualifiers)?
        };
        let ds = self.dataset.as_mut().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let (ms, n_miss) = run_meta_set(
            ds,
            &varnames[0],
            &varnames[1],
            varnames.get(2).map(|s| s.as_str()),
            &mopts,
            &mask,
        )?;
        self.data_changed = true;
        if !quiet {
            print_meta_settings_header(&ms, false);
            if n_miss > 0 {
                println!("note: {n_miss} observation(s) with missing ES or SE");
            }
        }
        Ok(())
    }

    fn exec_meta_esize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (main_clean, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("random", 3), ("re", 2), ("common", 3), ("ce", 2), ("fixed", 2), ("fe", 2),
                ("exact", 5), ("holkinse", 5), ("unequal", 4), ("fisherz", 5),
                ("correlation", 4), ("nometashow", 7), ("metashow", 5),
                ("reml", 4), ("mle", 2), ("dlaird", 2), ("ebayes", 2), ("sjonkman", 2),
                ("hedges", 2), ("hschmidt", 2), ("invvariance", 3), ("iv", 2),
                ("mhaenszel", 2), ("mh", 2), ("peto", 4),
            ],
            &[
                ("random", 3), ("common", 3), ("fixed", 2), ("level", 2),
                ("esize", 3), ("zerocells", 5), ("studylabel", 6), ("eslabel", 3),
                ("civarlevel", 4),
            ],
        )?;
        let (varnames, mask) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
            (
                expand_varlist_wildcards(ds, main_clean.trim())?,
                self.selected_mask(ds, &qualifiers)?,
            )
        };
        if !matches!(varnames.len(), 2 | 4 | 6) {
            return Err(rc_err(
                198,
                "meta esize requires 2 (proportion/correlation), 4 (binary), or 6 (continuous) variables",
            ));
        }
        let (model, method, _, _) =
            parse_model_method_opts(&opts, MetaModel::Random, MetaMethod::Reml, false)?;
        let level = parse_level_opt(&opts, self.level)?;
        let mut esize = None;
        let mut exact = false;
        let mut holkinse = false;
        let mut unequal = false;
        let mut fisherz = false;
        let mut correlation = false;
        let mut zerocells = ZeroCellsMode::Default;
        let mut studylabel = None;
        let mut eslabel = None;
        let mut nometashow = false;
        for opt in &opts {
            if let Some(v) = opt_paren(opt, "esize", 3) {
                let (em, esub) = split_comma(&v);
                let em_t = em.trim().to_ascii_lowercase();
                if !em_t.is_empty() {
                    esize = Some(em_t);
                }
                for sopt in split_option_tokens(esub) {
                    let sl = sopt.trim().to_ascii_lowercase();
                    match sl.as_str() {
                        "exact" => exact = true,
                        "holkinse" => holkinse = true,
                        "unequal" => unequal = true,
                        "fisherz" => fisherz = true,
                        "correlation" | "corr" => correlation = true,
                        _ => {}
                    }
                }
            } else if opt_flag(opt, "exact", 5) {
                exact = true;
            } else if opt_flag(opt, "holkinse", 5) {
                holkinse = true;
            } else if opt_flag(opt, "unequal", 4) {
                unequal = true;
            } else if opt_flag(opt, "fisherz", 5) {
                fisherz = true;
            } else if opt_flag(opt, "correlation", 4) {
                correlation = true;
            } else if let Some(v) = opt_paren(opt, "zerocells", 5) {
                let (vm, vo) = split_comma(&v);
                let vml = vm.trim().to_ascii_lowercase();
                zerocells = match vml.as_str() {
                    "none" => ZeroCellsMode::None,
                    "tacc" => ZeroCellsMode::Tacc,
                    "default" | "" => ZeroCellsMode::Default,
                    _ => {
                        let val: f64 = vml
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid zerocells({v})")))?;
                        let scope_str = vo.trim().to_ascii_lowercase();
                        let scope = match scope_str.as_str() {
                            "allif0" => ZeroCellsScope::AllIf0,
                            "all" => ZeroCellsScope::All,
                            _ => ZeroCellsScope::Only0,
                        };
                        ZeroCellsMode::Constant { val, scope }
                    }
                };
            } else if let Some(v) = opt_paren(opt, "studylabel", 6) {
                studylabel = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "eslabel", 3) {
                eslabel = Some(strip_quotes(v.trim()).to_string());
            } else if opt_flag(opt, "nometashow", 7) {
                nometashow = true;
            }
        }
        let mopts = MetaEsizeOptions {
            esize,
            exact,
            holkinse,
            unequal,
            fisherz,
            correlation,
            zerocells,
            model,
            method,
            studylabel,
            eslabel,
            level,
            nometashow,
            cmdline: format!("meta esize {}", rest.trim()),
        };
        let ds = self.dataset.as_mut().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let (ms, n_miss) = run_meta_esize(ds, &varnames, &mopts, &mask)?;
        self.data_changed = true;
        if !quiet {
            if n_miss > 0 {
                println!("({n_miss} missing values generated)");
            }
            print_meta_settings_header(&ms, false);
        }
        Ok(())
    }

    fn exec_meta_psycorr(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (main_clean, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("direct", 6), ("indirect", 8), ("small", 5), ("nosmall", 7),
                ("nometashow", 7), ("metashow", 5), ("random", 3), ("re", 2),
                ("icma", 4), ("reml", 4), ("mle", 2), ("dlaird", 2), ("ebayes", 2),
                ("sjonkman", 2), ("hedges", 2), ("hschmidt", 2),
            ],
            &[
                ("xreliability", 4), ("yreliability", 4), ("xuratios", 3), ("yuratios", 3),
                ("nu", 2), ("signrxz", 7), ("signryz", 7), ("xdich", 5), ("ydich", 5),
                ("impute", 6), ("studylabel", 6), ("eslabel", 3), ("level", 2), ("random", 3),
            ],
        )?;
        let varnames = split_names(main_clean.trim());
        if varnames.len() != 2 {
            return Err(rc_err(198, "meta psycorr requires rvar nvar"));
        }
        let (model, method, _, _) =
            parse_model_method_opts(&opts, MetaModel::Random, MetaMethod::Icma, true)?;
        let level = parse_level_opt(&opts, self.level)?;
        let mut xrel = None;
        let mut yrel = None;
        let mut xuratio = None;
        let mut yuratio = None;
        let mut direct = false;
        let mut nu_var = None;
        let mut signrxz_var = None;
        let mut signryz_var = None;
        let mut xdich = None;
        let mut ydich = None;
        let mut small = false;
        let mut impute = ImputeSpec::Bootstrap { seed: None };
        let mut studylabel = None;
        let mut eslabel = None;
        let mut nometashow = false;

        for opt in &opts {
            if let Some(v) = opt_paren(opt, "xreliability", 4) {
                xrel = Some(parse_rel_spec(&v));
            } else if let Some(v) = opt_paren(opt, "yreliability", 4) {
                yrel = Some(parse_rel_spec(&v));
            } else if let Some(v) = opt_paren(opt, "xuratios", 3) {
                xuratio = Some(parse_u_spec(&v));
            } else if let Some(v) = opt_paren(opt, "yuratios", 3) {
                yuratio = Some(parse_u_spec(&v));
            } else if opt_flag(opt, "direct", 6) {
                direct = true;
            } else if let Some(v) = opt_paren(opt, "nu", 2) {
                nu_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "signrxz", 7) {
                signrxz_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "signryz", 7) {
                signryz_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "xdich", 5) {
                xdich = Some(parse_dich_spec(&v));
            } else if let Some(v) = opt_paren(opt, "ydich", 5) {
                ydich = Some(parse_dich_spec(&v));
            } else if opt_flag(opt, "small", 5) {
                small = true;
            } else if let Some(v) = opt_paren(opt, "impute", 6) {
                impute = parse_impute_spec(&v)?;
            } else if let Some(v) = opt_paren(opt, "studylabel", 6) {
                studylabel = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "eslabel", 3) {
                eslabel = Some(strip_quotes(v.trim()).to_string());
            } else if opt_flag(opt, "nometashow", 7) {
                nometashow = true;
            }
        }
        let mopts = MetaPsycorrOptions {
            xrel,
            yrel,
            xuratio,
            yuratio,
            direct,
            nu_var,
            signrxz_var,
            signryz_var,
            xdich,
            ydich,
            small,
            impute,
            studylabel,
            eslabel,
            level,
            nometashow,
            model,
            method,
            cmdline: format!("meta psycorr {}", rest.trim()),
        };
        let mask = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
            self.selected_mask(ds, &qualifiers)?
        };
        let ds = self.dataset.as_mut().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let report = run_meta_psycorr(ds, &varnames[0], &varnames[1], &mopts, &mask)?;
        self.data_changed = true;
        if !quiet {
            print_meta_settings_header(&report.settings, false);
            if report.has_initial_artifacts {
                println!("  Initial artifact corrections: Dichotomization and small-sample bias");
            }
            let total_imp = report.xrel_imp + report.yrel_imp + report.ux_imp + report.uy_imp;
            if total_imp > 0 || report.impute_method != "bootstrap" {
                println!("  Imputation method: {}", report.impute_method);
                if report.xrel_imp > 0 {
                    println!("    xreliability Imputations: {}", report.xrel_imp);
                }
                if report.yrel_imp > 0 {
                    println!("    yreliability Imputations: {}", report.yrel_imp);
                }
                if report.ux_imp > 0 {
                    println!("    u_X imputations: {}", report.ux_imp);
                }
                if report.uy_imp > 0 {
                    println!("    u_Y imputations: {}", report.uy_imp);
                }
            }
        }
        Ok(())
    }

    fn exec_meta_update(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_str) = split_comma(rest);
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("random", 3), ("re", 2), ("common", 3), ("ce", 2), ("fixed", 2), ("fe", 2),
                ("direct", 6), ("indirect", 8), ("small", 5), ("nosmall", 7),
                ("nometashow", 7), ("metashow", 5), ("exact", 5), ("holkinse", 5),
                ("unequal", 4), ("fisherz", 5), ("correlation", 4),
                ("reml", 4), ("mle", 2), ("dlaird", 2), ("ebayes", 2), ("sjonkman", 2),
                ("hedges", 2), ("hschmidt", 2), ("icma", 4), ("invvariance", 3), ("iv", 2),
                ("mhaenszel", 2), ("mh", 2), ("peto", 4),
            ],
            &[
                ("random", 3), ("common", 3), ("fixed", 2), ("level", 2),
                ("esize", 3), ("zerocells", 5), ("eslabel", 3), ("studylabel", 6),
                ("studysize", 6), ("xreliability", 4), ("yreliability", 4),
                ("xuratios", 3), ("yuratios", 3), ("xdich", 5), ("ydich", 5),
                ("nu", 2), ("signrxz", 7), ("signryz", 7), ("impute", 6),
            ],
        )?;
        let ds = self.dataset.as_mut().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let preserved_mask: Vec<bool> = match read_num_col(ds, "_meta_id") {
            Ok(col) => col.iter().map(|v| v.is_finite()).collect(),
            Err(_) => vec![true; ds.row_count()],
        };
        let (model, method, _, _) =
            parse_model_method_opts(&opts, ms.model, ms.method, ms.is_psycorr)?;
        let level = parse_level_opt(&opts, ms.level)?;

        let mut new_esize: Option<String> = None;
        let mut saw_esize_opt = false;
        let mut exact_opt = false;
        let mut holkinse_opt = false;
        let mut unequal_opt = false;
        let mut fisherz = ms.estype == "fisherz";
        let mut correlation = ms.estype == "correlation";
        let mut new_zc: Option<ZeroCellsMode> = None;
        let mut new_eslabel: Option<String> = None;
        let mut new_studylabel: Option<String> = None;
        let mut new_studysize: Option<String> = None;
        let mut new_show: Option<bool> = None;
        let mut new_nu: Option<String> = None;
        let mut new_signrxz: Option<String> = None;
        let mut new_signryz: Option<String> = None;
        let mut new_impute: Option<String> = None;
        let mut new_xrel: Option<RelSpec> = None;
        let mut new_yrel: Option<RelSpec> = None;
        let mut new_xuratio: Option<URatioSpec> = None;
        let mut new_yuratio: Option<URatioSpec> = None;
        let mut new_direct: Option<bool> = None;
        let mut new_xdich: Option<DichSpec> = None;
        let mut new_ydich: Option<DichSpec> = None;
        let mut new_small: Option<bool> = None;
        let mut psycorr_changed = false;
        let mut esize_changed = false;

        for opt in &opts {
            if let Some(v) = opt_paren(opt, "esize", 3) {
                esize_changed = true;
                saw_esize_opt = true;
                let (em, esub) = split_comma(&v);
                let em_t = em.trim().to_ascii_lowercase();
                if !em_t.is_empty() {
                    new_esize = Some(em_t);
                }
                for sopt in split_option_tokens(esub) {
                    let st = sopt.trim();
                    if stata_abbrev(st, "exact", 5) {
                        exact_opt = true;
                    } else if stata_abbrev(st, "holkinse", 5) {
                        holkinse_opt = true;
                    } else if stata_abbrev(st, "unequal", 4) {
                        unequal_opt = true;
                    } else if stata_abbrev(st, "fisherz", 5) {
                        fisherz = true;
                        correlation = false;
                    } else if stata_abbrev(st, "correlation", 4) {
                        correlation = true;
                        fisherz = false;
                    }
                }
            } else if opt_flag(opt, "exact", 5) {
                exact_opt = true;
                esize_changed = true;
            } else if opt_flag(opt, "holkinse", 5) {
                holkinse_opt = true;
                esize_changed = true;
            } else if opt_flag(opt, "unequal", 4) {
                unequal_opt = true;
                esize_changed = true;
            } else if opt_flag(opt, "fisherz", 5) {
                fisherz = true;
                correlation = false;
                esize_changed = true;
            } else if opt_flag(opt, "correlation", 4) {
                correlation = true;
                fisherz = false;
                esize_changed = true;
            } else if let Some(v) = opt_paren(opt, "zerocells", 5) {
                let (vm, vo) = split_comma(&v);
                let vml = vm.trim().to_ascii_lowercase();
                new_zc = Some(match vml.as_str() {
                    "none" => ZeroCellsMode::None,
                    "tacc" => ZeroCellsMode::Tacc,
                    "default" | "" => ZeroCellsMode::Default,
                    _ => {
                        let val: f64 = vml
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid zerocells({v})")))?;
                        let scope = match vo.trim().to_ascii_lowercase().as_str() {
                            "allif0" => ZeroCellsScope::AllIf0,
                            "all" => ZeroCellsScope::All,
                            _ => ZeroCellsScope::Only0,
                        };
                        ZeroCellsMode::Constant { val, scope }
                    }
                });
            } else if let Some(v) = opt_paren(opt, "eslabel", 3) {
                new_eslabel = Some(strip_quotes(v.trim()).to_string());
            } else if let Some(v) = opt_paren(opt, "studylabel", 6) {
                new_studylabel = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "studysize", 6) {
                new_studysize = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "xreliability", 4) {
                new_xrel = Some(parse_rel_spec(&v));
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "yreliability", 4) {
                new_yrel = Some(parse_rel_spec(&v));
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "xuratios", 3) {
                new_xuratio = Some(parse_u_spec(&v));
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "yuratios", 3) {
                new_yuratio = Some(parse_u_spec(&v));
                psycorr_changed = true;
            } else if opt_flag(opt, "direct", 6) {
                new_direct = Some(true);
                psycorr_changed = true;
            } else if opt_flag(opt, "indirect", 8) {
                new_direct = Some(false);
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "xdich", 5) {
                new_xdich = Some(parse_dich_spec(&v));
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "ydich", 5) {
                new_ydich = Some(parse_dich_spec(&v));
                psycorr_changed = true;
            } else if opt_flag(opt, "small", 5) {
                new_small = Some(true);
                psycorr_changed = true;
            } else if opt_flag(opt, "nosmall", 7) {
                new_small = Some(false);
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "nu", 2) {
                new_nu = Some(v.trim().to_string());
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "signrxz", 7) {
                new_signrxz = Some(v.trim().to_string());
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "signryz", 7) {
                new_signryz = Some(v.trim().to_string());
                psycorr_changed = true;
            } else if let Some(v) = opt_paren(opt, "impute", 6) {
                new_impute = Some(v.trim().to_string());
                psycorr_changed = true;
            } else if opt_flag(opt, "nometashow", 7) {
                new_show = Some(true);
            } else if opt_flag(opt, "metashow", 5) {
                new_show = Some(false);
            }
        }

        if let Some(ref ss) = new_studysize {
            let _ = read_num_col(ds, ss)?;
        }
        if ms.is_psycorr && psycorr_changed {
            let dvars = split_names(&ms.datavars);
            if dvars.len() == 2 {
                let mut popts = load_psycorr_options_from_dataset(ds, &ms);
                if let Some(v) = new_xrel { popts.xrel = Some(v); }
                if let Some(v) = new_yrel { popts.yrel = Some(v); }
                if let Some(v) = new_xuratio { popts.xuratio = Some(v); }
                if let Some(v) = new_yuratio { popts.yuratio = Some(v); }
                if let Some(v) = new_direct { popts.direct = v; }
                if let Some(v) = new_nu { popts.nu_var = Some(v); }
                if let Some(v) = new_signrxz { popts.signrxz_var = Some(v); }
                if let Some(v) = new_signryz { popts.signryz_var = Some(v); }
                if let Some(v) = new_xdich { popts.xdich = Some(v); }
                if let Some(v) = new_ydich { popts.ydich = Some(v); }
                if let Some(v) = new_small { popts.small = v; }
                if let Some(ref s) = new_impute { popts.impute = parse_impute_spec(s)?; }
                popts.studylabel = new_studylabel.clone().or_else(|| ms.studylabel_var.clone());
                if let Some(lbl) = new_eslabel.clone() {
                    popts.eslabel = Some(lbl);
                }
                popts.level = level;
                popts.model = model;
                popts.method = method;
                popts.nometashow = new_show.unwrap_or(ms.nometashow);
                let mut cmd_parts = vec![format!("meta psycorr {} {}", dvars[0], dvars[1])];
                let mut copts = Vec::new();
                if let Some(ref r) = popts.xrel { copts.push(format!("xreliability({})", r.var)); }
                if let Some(ref r) = popts.yrel { copts.push(format!("yreliability({})", r.var)); }
                if let Some(ref u) = popts.xuratio { copts.push(format!("xuratios({})", u.var)); }
                if let Some(ref u) = popts.yuratio { copts.push(format!("yuratios({})", u.var)); }
                if let Some(ref nv) = popts.nu_var { copts.push(format!("nu({nv})")); }
                if !copts.is_empty() {
                    cmd_parts.push(format!(", {}", copts.join(" ")));
                }
                let cmdline = cmd_parts.join("");
                popts.cmdline = cmdline.clone();
                let report = run_meta_psycorr(ds, &dvars[0], &dvars[1], &popts, &preserved_mask)?;
                self.data_changed = true;
                if !quiet {
                    println!("-> {cmdline}");
                    print_meta_settings_header(&report.settings, false);
                }
                return Ok(());
            }
        }

        if (esize_changed || new_esize.is_some() || new_zc.is_some()) && !ms.datavars.is_empty() && ms.datatype != "Generic" && !ms.is_psycorr {
            let vars = split_names(&ms.datavars);
            let restored_zc = match ms.zcopt.as_deref() {
                Some("none") => ZeroCellsMode::None,
                Some("tacc") => ZeroCellsMode::Tacc,
                Some(sc_s) => {
                    if let Some(val) = ms.zcvalue.as_deref().and_then(|s| s.parse::<f64>().ok()) {
                        let scope = match sc_s {
                            "allif0" => ZeroCellsScope::AllIf0,
                            "all" => ZeroCellsScope::All,
                            _ => ZeroCellsScope::Only0,
                        };
                        ZeroCellsMode::Constant { val, scope }
                    } else {
                        ZeroCellsMode::Default
                    }
                }
                None => ZeroCellsMode::Default,
            };
            let esize_eff = new_esize.clone().or_else(|| {
                if vars.len() == 2 && fisherz {
                    Some("fisherz".to_string())
                } else if vars.len() == 2 && correlation {
                    Some("correlation".to_string())
                } else {
                    Some(ms.estype.clone())
                }
            });
            let (exact, holkinse, unequal) = if saw_esize_opt {
                (exact_opt, holkinse_opt, unequal_opt)
            } else {
                (
                    ms.esopt_exact || exact_opt,
                    ms.esopt_holkinse || holkinse_opt,
                    ms.esopt_unequal || unequal_opt,
                )
            };
            let eopts = MetaEsizeOptions {
                esize: esize_eff,
                exact,
                holkinse,
                unequal,
                fisherz,
                correlation,
                zerocells: new_zc.unwrap_or(restored_zc),
                model,
                method,
                studylabel: new_studylabel.clone().or_else(|| ms.studylabel_var.clone()),
                eslabel: new_eslabel.clone(),
                level,
                nometashow: new_show.unwrap_or(ms.nometashow),
                cmdline: ms.setcmdline.clone(),
            };
            let (mut updated, _) = run_meta_esize(ds, &vars, &eopts, &preserved_mask)?;
            if let Some(ref ss) = new_studysize.or_else(|| ms.studysize_var.clone()) {
                set_char(ds, "_meta_studysize", ss)?;
                updated.studysize_var = Some(ss.clone());
            }
            self.data_changed = true;
            if !quiet {
                if !updated.setcmdline.is_empty() {
                    println!("-> {}", updated.setcmdline);
                }
                print_meta_settings_header(&updated, false);
            }
            return Ok(());
        }

        set_char(ds, "_meta_model", model.as_str())?;
        set_char(ds, "_meta_modellabel", model.label())?;
        set_char(ds, "_meta_method", method.as_str())?;
        set_char(ds, "_meta_methodlabel", method.label())?;
        set_char(ds, "_meta_level", &fmt_level(level))?;
        if let Some(ref lbl) = new_eslabel {
            set_char(ds, "_meta_eslabel", lbl)?;
            set_char(ds, "_meta_eslabeldb", lbl)?;
        }
        if let Some(ref sv) = new_studylabel {
            let sls = read_str_col(ds, sv)?;
            crate::meta::set_or_replace_str_var(ds, "_meta_studylabel", "Study label", sls)?;
            set_char(ds, "_meta_studylabel", sv)?;
        }
        if let Some(ref ss) = new_studysize {
            set_char(ds, "_meta_studysize", ss)?;
        }
        if let Some(ns) = new_show {
            set_char(ds, "_meta_show", if ns { "nometashow" } else { "" })?;
        }
        // Recompute _meta_cil / _meta_ciu if level changed (preserving sample mask & psycorr [-1, 1] clamp)
        let es = read_num_col(ds, &ms.esvar)?;
        let se = read_num_col(ds, &ms.sevar)?;
        let z = z_crit(level);
        let mut cil = vec![f64::NAN; es.len()];
        let mut ciu = vec![f64::NAN; es.len()];
        for i in 0..es.len() {
            if preserved_mask[i] && es[i].is_finite() && se[i].is_finite() && se[i] > 0.0 {
                let mut lo = es[i] - z * se[i];
                let mut hi = es[i] + z * se[i];
                if ms.is_psycorr {
                    lo = lo.clamp(-1.0, 1.0);
                    hi = hi.clamp(-1.0, 1.0);
                }
                cil[i] = lo;
                ciu[i] = hi;
            }
        }
        set_or_replace_num_var(
            ds,
            "_meta_cil",
            VariableType::Double,
            &format!("{}% lower CI limit for ES", fmt_level(level)),
            cil,
        )?;
        set_or_replace_num_var(
            ds,
            "_meta_ciu",
            VariableType::Double,
            &format!("{}% upper CI limit for ES", fmt_level(level)),
            ciu,
        )?;
        self.data_changed = true;
        let updated = MetaSettings::from_dataset(ds)?;
        if !quiet {
            if !updated.setcmdline.is_empty() {
                println!("-> {}", updated.setcmdline);
            }
            print_meta_settings_header(&updated, false);
        }
        Ok(())
    }

    fn exec_meta_query(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        if !main.trim().is_empty() {
            return Err(rc_err(
                198,
                format!("unexpected arguments with meta query: {}", main.trim()),
            ));
        }
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(&opts, &[("short", 2)], &[])?;
        let short = opts.iter().any(|o| opt_flag(o, "short", 2));
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = match MetaSettings::from_dataset(ds) {
            Ok(m) => m,
            Err(_) => {
                if !quiet {
                    println!("data not meta set");
                }
                self.r_results.clear();
                return Ok(());
            }
        };
        if !quiet {
            println!();
            for line in ms.format_query(short, true) {
                println!("{line}");
            }
        }
        self.r_results.clear();
        self.r_results.insert("K".to_string(), Cell::Number(ms.k as f64));
        self.r_results
            .insert("datatype".to_string(), Cell::String(ms.datatype));
        self.r_results
            .insert("estype".to_string(), Cell::String(ms.estype));
        self.r_results
            .insert("eslabel".to_string(), Cell::String(ms.eslabel));
        self.r_results
            .insert("esvar".to_string(), Cell::String(ms.esvar));
        self.r_results
            .insert("sevar".to_string(), Cell::String(ms.sevar));
        self.r_results
            .insert("model".to_string(), Cell::String(ms.model.as_str().to_string()));
        self.r_results
            .insert("method".to_string(), Cell::String(ms.method.as_str().to_string()));
        self.r_results
            .insert("level".to_string(), Cell::Number(ms.level));
        Ok(())
    }

    fn exec_meta_clear(&mut self, quiet: bool) -> Result<(), String> {
        let ds = self.dataset.as_mut().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        clear_meta_all(ds);
        self.data_changed = true;
        if !quiet {
            println!("(meta-analysis settings cleared)");
        }
        Ok(())
    }

    fn exec_meta_summarize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("random", 3), ("re", 2), ("common", 3), ("ce", 2), ("fixed", 2), ("fe", 2),
                ("tdistribution", 5), ("nostudies", 6), ("noheader", 6),
                ("leaveoneout", 5), ("loo", 3), ("eform", 5), ("or", 2), ("rr", 2),
                ("correlation", 4), ("proportion", 4), ("prevalence", 4),
                ("predinterval", 7), ("credinterval", 7), ("nometashow", 7),
                ("metashow", 5), ("nohet", 5), ("nohomtest", 5), ("nolrtest", 5),
                ("reml", 4), ("mle", 2), ("dlaird", 2), ("ebayes", 2), ("sjonkman", 2),
                ("hedges", 2), ("hschmidt", 2), ("icma", 4), ("invvariance", 3), ("iv", 2),
                ("mhaenszel", 2), ("mh", 2), ("peto", 4), ("nolog", 5), ("log", 3),
            ],
            &[
                ("random", 3), ("common", 3), ("fixed", 2), ("se", 2), ("level", 2),
                ("tau2", 4), ("i2", 2), ("cformat", 4), ("cfmt", 4), ("pformat", 4), ("pfmt", 4),
                ("citype", 3), ("transform", 5), ("subgroup", 4), ("cumulative", 3),
                ("sort", 4), ("predinterval", 7), ("credinterval", 7), ("order", 3),
                ("iterate", 4), ("tolerance", 3), ("from", 4), ("nrtolerance", 5), ("ltolerance", 5),
            ],
        )?;
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let (model, method, tau2_fixed, i2_fixed) =
            parse_model_method_opts(&opts, ms.model, ms.method, ms.is_psycorr)?;
        let (kh, trunc) = parse_se_adj(&opts)?;
        let level = parse_level_opt(&opts, ms.level)?;
        let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%7.3f");
        let pfmt_tbl = parse_fmt_opt(&opts, &[("pformat", 4), ("pfmt", 4)], "%6.3f");
        let pfmt_hdr = parse_fmt_opt(&opts, &[("pformat", 4), ("pfmt", 4)], "%6.4f");
        let mut tdist = false;
        let mut nostudies = false;
        let mut noheader = false;
        let mut subgroup_var = None;
        let mut cumulative_var = None;
        let mut sort_var = None;
        let mut leaveoneout = false;
        let mut pred_lvl = None;
        let mut cred_lvl = None;
        let mut citype_wilson = false;
        let mut transform: Option<TransformSpec> = None;

        for opt in &opts {
            if opt_flag(opt, "tdistribution", 5) {
                tdist = true;
            } else if opt_flag(opt, "nostudies", 6) {
                nostudies = true;
            } else if opt_flag(opt, "noheader", 6) {
                noheader = true;
            } else if opt_flag(opt, "leaveoneout", 5) || opt_flag(opt, "loo", 3) {
                leaveoneout = true;
            } else if opt_flag(opt, "eform", 5) {
                transform = Some(TransformSpec::parse("exp(ES):exp", "harmonic")?);
            } else if opt_flag(opt, "or", 2) {
                transform = Some(TransformSpec::parse("Odds ratio:or", "harmonic")?);
            } else if opt_flag(opt, "rr", 2) {
                transform = Some(TransformSpec::parse("Risk ratio:rr", "harmonic")?);
            } else if opt_flag(opt, "correlation", 4) {
                transform = Some(TransformSpec::parse("Correlation:tanh", "harmonic")?);
            } else if opt_flag(opt, "proportion", 4) || opt_flag(opt, "prevalence", 4) {
                let lbl = if opt_flag(opt, "prevalence", 4) { "Prevalence" } else { "Proportion" };
                transform = Some(TransformSpec::parse(&format!("{lbl}:invftukey"), "harmonic")?);
            } else if let Some(v) = opt_paren(opt, "citype", 3) {
                citype_wilson = v.trim().eq_ignore_ascii_case("wilson");
            } else if let Some(v) = opt_paren(opt, "transform", 5) {
                transform = Some(TransformSpec::parse(&v, "harmonic")?);
            } else if let Some(v) = opt_paren(opt, "subgroup", 4) {
                subgroup_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "cumulative", 3) {
                cumulative_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "sort", 4) {
                sort_var = Some(v.trim().to_string());
            } else if opt_flag(opt, "predinterval", 7) {
                pred_lvl = Some(level);
            } else if let Some(v) = opt_paren(opt, "predinterval", 7) {
                pred_lvl = Some(v.trim().parse().unwrap_or(level));
            } else if opt_flag(opt, "credinterval", 7) {
                cred_lvl = Some(80.0);
            } else if let Some(v) = opt_paren(opt, "credinterval", 7) {
                cred_lvl = Some(v.trim().parse().unwrap_or(80.0));
            }
        }

        let (mut rows, mut es, mut se, mut labels) = self.meta_valid_rows(&ms, &qualifiers)?;
        if let Some(ref sgvar_raw) = subgroup_var {
            let sgvars = split_names(sgvar_raw.trim());
            for gv in &sgvars {
                let _ = ds
                    .column_index(gv)
                    .map_err(|_| rc_err(111, format!("variable {gv} not found")))?;
            }
            let keep: Vec<usize> = (0..rows.len())
                .filter(|&li| sgvars.iter().all(|gv| !is_group_cell_missing(ds, gv, rows[li])))
                .collect();
            rows = keep.iter().map(|&li| rows[li]).collect();
            es = keep.iter().map(|&li| es[li]).collect();
            se = keep.iter().map(|&li| se[li]).collect();
            labels = keep.iter().map(|&li| labels[li].clone()).collect();
        } else if let Some(ref cvar_raw) = cumulative_var {
            let (cv_main, cv_opts) = split_comma(cvar_raw);
            let cvar = cv_main.trim();
            let order_col = read_num_col(ds, cvar)?;
            let by_var = split_option_tokens(cv_opts)
                .iter()
                .find_map(|o| opt_paren(o, "by", 2))
                .map(|s| s.trim().to_string());
            if let Some(ref gv) = by_var {
                let _ = ds
                    .column_index(gv)
                    .map_err(|_| rc_err(111, format!("variable {gv} not found")))?;
            }
            let keep: Vec<usize> = (0..rows.len())
                .filter(|&li| {
                    order_col[rows[li]].is_finite()
                        && by_var
                            .as_deref()
                            .is_none_or(|gv| !is_group_cell_missing(ds, gv, rows[li]))
                })
                .collect();
            rows = keep.iter().map(|&li| rows[li]).collect();
            es = keep.iter().map(|&li| es[li]).collect();
            se = keep.iter().map(|&li| se[li]).collect();
            labels = keep.iter().map(|&li| labels[li].clone()).collect();
        }
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let binary_2x2 = read_binary_2x2(ds, &ms, &rows);
        let icma_weights = read_icma_weights(ds, &ms, &rows);

        let popts = PoolOptions {
            model,
            method,
            level,
            khartung: kh,
            kh_truncated: trunc,
            tdist,
            tau2_fixed,
            i2_fixed,
            predinterval_level: pred_lvl,
            credinterval_level: cred_lvl,
            binary_2x2,
            estype: ms.estype.clone(),
            icma_weights,
            is_psycorr: ms.is_psycorr,
            ..Default::default()
        };
        let pool = pool_studies(&es, &se, &popts)?;
        if let Some(ref sv_raw) = sort_var {
            let (sv_main, _) = split_comma(sv_raw);
            let sv_name = sv_main.trim();
            if !matches!(sv_name, "se" | "_meta_se" | "es" | "_meta_es" | "_meta_weight") {
                let _ = read_num_col(ds, sv_name)?;
            }
        }
        let ns_opt: Option<Vec<f64>> = ms
            .nvar
            .as_deref()
            .and_then(|nv| read_num_col(ds, nv).ok())
            .map(|c| rows.iter().map(|&i| c[i]).collect());

        let tf_val = |x: f64, n_val: f64| -> f64 {
            if let Some(ref tf) = transform {
                tf.apply(x, n_val)
            } else {
                x
            }
        };
        let tf_ci = |lo: f64, hi: f64, n_val: f64| -> (f64, f64) {
            if let Some(ref tf) = transform {
                tf.apply_ci(lo, hi, n_val)
            } else {
                (lo, hi)
            }
        };
        let es_lbl = transform
            .as_ref()
            .map(|t| t.label.as_str())
            .unwrap_or(&ms.eslabel);
        let n_mode = transform
            .as_ref()
            .map(|t| t.invftukey_n_mode.as_str())
            .unwrap_or("harmonic");
        let n_pool = ns_opt
            .as_ref()
            .map(|ns| inv_ftukey_n(ns, n_mode, pool.se))
            .unwrap_or(100.0);
        let is_invft = matches!(transform.as_ref().map(|t| t.kind), Some(TransformKind::InvFtukey));
        let tf_study = |x: f64, n_val: f64| -> f64 {
            if is_invft {
                inv_ftukey_study(x, n_val)
            } else {
                tf_val(x, n_val)
            }
        };
        let tf_ci_study = |lo: f64, hi: f64, n_val: f64| -> (f64, f64) {
            if is_invft {
                let a = inv_ftukey_study(lo, n_val);
                let b = inv_ftukey_study(hi, n_val);
                if a.is_finite() && b.is_finite() && a > b { (b, a) } else { (a, b) }
            } else {
                tf_ci(lo, hi, n_val)
            }
        };

        if !quiet {
            if !noheader {
                println!();
                if !ms.nometashow {
                    for line in ms.metashow_lines() {
                        println!("{line}");
                    }
                    println!();
                }
                let summary_title = if leaveoneout {
                    "Leave-one-out meta-analysis summary"
                } else if let Some(ref cvar_raw) = cumulative_var {
                    let (_, cv_opts) = split_comma(cvar_raw);
                    if parse_paren_option(cv_opts, &["by"]).is_some()
                        || split_option_tokens(cv_opts)
                            .iter()
                            .any(|o| parse_paren_option(o, &["by"]).is_some())
                    {
                        "Stratified cumulative meta-analysis summary"
                    } else {
                        "Cumulative meta-analysis summary"
                    }
                } else if subgroup_var.is_some() {
                    "Subgroup meta-analysis summary"
                } else {
                    "Meta-analysis summary"
                };
                println!(
                    "{:<40} {:>17} = {:>7}",
                    summary_title, "Number of studies", pool.k
                );
                if subgroup_var.is_none() && cumulative_var.is_none() && !leaveoneout {
                    println!("{:<39} {}", model.header_label(), "Heterogeneity:");
                    println!("Method: {:<31} {:>24} = {:>8.4}", method.label(), "tau2", pool.tau2);
                    println!("{:>64} = {:>8.2}", "I2 (%)", pool.i2);
                    println!("{:>64} = {:>8.2}", "H2", pool.h2);
                } else {
                    println!("{}", model.header_label());
                    println!("Method: {}", method.label());
                }
                if let Some(ref adj) = pool.seadj_type {
                    println!("SE adjustment: {adj}");
                }
                if let Some(ref sv_raw) = sort_var {
                    let (sv_main, _) = split_comma(sv_raw);
                    println!("Sorted by: {}", sv_main.trim());
                }
                println!();
            }

            if leaveoneout {
                let mut order: Vec<usize> = (0..pool.k).collect();
                if let Some(ref sv_raw) = sort_var {
                    let (sv_main, sv_opts) = split_comma(sv_raw);
                    let sv_desc = sv_opts.to_ascii_lowercase().contains("desc");
                    let sv_name = sv_main.trim();
                    let col_opt = match sv_name {
                        "se" | "_meta_se" => Some(se.clone()),
                        "es" | "_meta_es" => Some(es.clone()),
                        "_meta_weight" => Some(pool.pct_weights.clone()),
                        other => {
                            let c = read_num_col(ds, other)?;
                            Some(rows.iter().map(|&r| c[r]).collect())
                        }
                    };
                    if let Some(scol) = col_opt {
                        order.sort_by(|&a, &b| {
                            let cmp = scol[a].total_cmp(&scol[b]);
                            if sv_desc { cmp.reverse() } else { cmp }
                        });
                    }
                }
                println!("  Study omitted | {:>10}   [{:>2}% conf. interval]   p-value", es_lbl, fmt_level(level));
                println!("----------------+------------------------------------------");
                for &i in &order {
                    let sub_idxs: Vec<usize> = (0..pool.k).filter(|&j| j != i).collect();
                    let y_sub: Vec<f64> = sub_idxs.iter().map(|&j| es[j]).collect();
                    let s_sub: Vec<f64> = sub_idxs.iter().map(|&j| se[j]).collect();
                    let sub_opts = subset_pool_options(&popts, &sub_idxs);
                    if let Ok(pr) = pool_studies(&y_sub, &s_sub, &sub_opts) {
                        let (lo_d, hi_d) = tf_ci(pr.ci_lb, pr.ci_ub, n_pool);
                        println!(
                            "{:>15} | {:>10}   {:>10} {:>10}   {:>7}",
                            labels[i],
                            fmt_num(tf_val(pr.theta, n_pool), &cfmt),
                            fmt_num(lo_d, &cfmt),
                            fmt_num(hi_d, &cfmt),
                            fmt_pval(pr.p, &pfmt_tbl),
                        );
                    }
                }
                println!("----------------+------------------------------------------");
            } else if let Some(ref cvar_raw) = cumulative_var {
                let (cv_main, cv_opts) = split_comma(cvar_raw);
                let cvar = cv_main.trim();
                let cv_toks = split_option_tokens(cv_opts);
                let descending = cv_toks
                    .iter()
                    .any(|o| o.to_ascii_lowercase().starts_with("desc"));
                let by_var = cv_toks
                    .iter()
                    .find_map(|o| parse_paren_option(o, &["by"]))
                    .map(|s| s.trim().to_string());
                let order_col = read_num_col(ds, cvar)?;
                println!(
                    "          Study | {:>10}   [{:>2}% conf. interval]   p-value   {:>8}",
                    "theta",
                    fmt_level(level),
                    cvar
                );
                println!("----------------+-----------------------------------------------------");
                if let Some(ref gvar) = by_var {
                    let (gvals, glbls) = read_group_labels(ds, gvar)?;
                    let mut groups: BTreeMap<String, (String, Vec<usize>)> = BTreeMap::new();
                    for (li, &ri) in rows.iter().enumerate() {
                        if is_group_cell_missing(ds, gvar, ri) || !order_col[ri].is_finite() {
                            continue;
                        }
                        groups
                            .entry(gvals[ri].clone())
                            .or_insert_with(|| (glbls[ri].clone(), Vec::new()))
                            .1
                            .push(li);
                    }
                    for (_gk, (glbl, mut idxs)) in groups {
                        idxs.sort_by(|&a, &b| {
                            let cmp = order_col[rows[a]].total_cmp(&order_col[rows[b]]);
                            if descending { cmp.reverse() } else { cmp }
                        });
                        println!("Group: {glbl}");
                        let mut yc = Vec::new();
                        let mut sc = Vec::new();
                        let mut sub_idxs = Vec::new();
                        for idx in idxs {
                            yc.push(es[idx]);
                            sc.push(se[idx]);
                            sub_idxs.push(idx);
                            let sub_opts = subset_pool_options(&popts, &sub_idxs);
                            if let Ok(pr) = pool_studies(&yc, &sc, &sub_opts) {
                                let (lo_d, hi_d) = tf_ci(pr.ci_lb, pr.ci_ub, n_pool);
                                println!(
                                    "{:>15} | {:>10}   {:>10} {:>10}   {:>7}   {:>8}",
                                    labels[idx],
                                    fmt_num(tf_val(pr.theta, n_pool), &cfmt),
                                    fmt_num(lo_d, &cfmt),
                                    fmt_num(hi_d, &cfmt),
                                    fmt_pval(pr.p, &pfmt_tbl),
                                    format_with_stata_fmt(order_col[rows[idx]], "%9.0g"),
                                );
                            }
                        }
                    }
                } else {
                    let mut order: Vec<usize> = (0..pool.k)
                        .filter(|&li| order_col[rows[li]].is_finite())
                        .collect();
                    order.sort_by(|&a, &b| {
                        let cmp = order_col[rows[a]].total_cmp(&order_col[rows[b]]);
                        if descending { cmp.reverse() } else { cmp }
                    });
                    let mut yc = Vec::new();
                    let mut sc = Vec::new();
                    let mut sub_idxs = Vec::new();
                    for &idx in &order {
                        yc.push(es[idx]);
                        sc.push(se[idx]);
                        sub_idxs.push(idx);
                        let sub_opts = subset_pool_options(&popts, &sub_idxs);
                        if let Ok(pr) = pool_studies(&yc, &sc, &sub_opts) {
                            let (lo_d, hi_d) = tf_ci(pr.ci_lb, pr.ci_ub, n_pool);
                            println!(
                                "{:>15} | {:>10}   {:>10} {:>10}   {:>7}   {:>8}",
                                labels[idx],
                                fmt_num(tf_val(pr.theta, n_pool), &cfmt),
                                fmt_num(lo_d, &cfmt),
                                fmt_num(hi_d, &cfmt),
                                fmt_pval(pr.p, &pfmt_tbl),
                                format_with_stata_fmt(order_col[rows[idx]], "%9.0g"),
                            );
                        }
                    }
                }
                println!();
            } else if let Some(ref sgvar_raw) = subgroup_var {
                let sgvars = split_names(sgvar_raw.trim());
                println!("Group: {}", sgvars.join(" "));
                let mut het_blocks: Vec<(String, Vec<(String, crate::meta::summarize::PoolResult)>)> = Vec::new();
                let mut qb_rows: Vec<(String, usize, f64, f64)> = Vec::new();
                if sgvars.len() == 1 {
                    let sgvar = &sgvars[0];
                    let (vals, lbls) = read_group_labels(ds, sgvar)?;
                    let mut groups: BTreeMap<String, (String, Vec<usize>)> = BTreeMap::new();
                    for (li, &ri) in rows.iter().enumerate() {
                        if is_group_cell_missing(ds, sgvar, ri) {
                            continue;
                        }
                        groups
                            .entry(vals[ri].clone())
                            .or_insert_with(|| (lbls[ri].clone(), Vec::new()))
                            .1
                            .push(li);
                    }
                    let z = z_crit(level);
                    println!(
                        "          Study | {:>10}   [{:>2}% conf. interval]   % weight",
                        es_lbl,
                        fmt_level(level)
                    );
                    println!("----------------+-------------------------------------------");
                    let mut group_pools = Vec::new();
                    let mut het_entries = Vec::new();
                    for (_gk, (glbl, idxs)) in &groups {
                        println!("Group: {glbl}");
                        for &i in idxs {
                            let n_i = ns_opt.as_ref().map(|ns| ns[i]).unwrap_or(100.0);
                            let (lo_d, hi_d) = tf_ci_study(es[i] - z * se[i], es[i] + z * se[i], n_i);
                            println!(
                                "{:>15} | {:>10}   {:>10} {:>10}   {:>8.2}",
                                labels[i],
                                fmt_num(tf_study(es[i], n_i), &cfmt),
                                fmt_num(lo_d, &cfmt),
                                fmt_num(hi_d, &cfmt),
                                pool.pct_weights[i]
                            );
                        }
                        let ys: Vec<f64> = idxs.iter().map(|&i| es[i]).collect();
                        let ss: Vec<f64> = idxs.iter().map(|&i| se[i]).collect();
                        let sub_opts = subset_pool_options(&popts, idxs);
                        if let Ok(pr) = pool_studies(&ys, &ss, &sub_opts) {
                            let (lo_d, hi_d) = tf_ci(pr.ci_lb, pr.ci_ub, n_pool);
                            println!(
                                "{:>15} | {:>10}   {:>10} {:>10}",
                                "theta",
                                fmt_num(tf_val(pr.theta, n_pool), &cfmt),
                                fmt_num(lo_d, &cfmt),
                                fmt_num(hi_d, &cfmt),
                            );
                            het_entries.push((glbl.clone(), pr.clone()));
                            group_pools.push(pr);
                        }
                        println!();
                    }
                    println!("Overall");
                    let (olo, ohi) = tf_ci(pool.ci_lb, pool.ci_ub, n_pool);
                    println!(
                        "{:>15} | {:>10}   {:>10} {:>10}",
                        "theta",
                        fmt_num(tf_val(pool.theta, n_pool), &cfmt),
                        fmt_num(olo, &cfmt),
                        fmt_num(ohi, &cfmt),
                    );
                    if group_pools.len() >= 2 {
                        let mut sum_w = 0.0;
                        let mut sum_wt = 0.0;
                        for pr in &group_pools {
                            let w = 1.0 / (pr.se * pr.se).max(1e-18);
                            sum_w += w;
                            sum_wt += w * pr.theta;
                        }
                        let mean_t = sum_wt / sum_w;
                        let qb: f64 = group_pools
                            .iter()
                            .map(|pr| {
                                let w = 1.0 / (pr.se * pr.se).max(1e-18);
                                w * (pr.theta - mean_t) * (pr.theta - mean_t)
                            })
                            .sum();
                        let df_b = group_pools.len() - 1;
                        let p_b = crate::regression::chi2_sf(qb.max(0.0), df_b as f64);
                        qb_rows.push((sgvar.clone(), df_b, qb, p_b));
                        self.r_results.insert("Q_b".to_string(), Cell::Number(qb));
                        self.r_results.insert("df_Q_b".to_string(), Cell::Number(df_b as f64));
                        self.r_results.insert("p_Q_b".to_string(), Cell::Number(p_b));
                    }
                    het_blocks.push((sgvar.clone(), het_entries));
                    println!();
                    println!("Heterogeneity summary");
                    println!("          Group |   df        Q    P > Q     tau2     % I2       H2");
                    println!("----------------+------------------------------------------------");
                    for (glbl, pr) in &het_blocks[0].1 {
                        println!(
                            "{:>15} | {:>4} {:>8.2} {:>8} {:>8.3} {:>8.2} {:>8.2}",
                            glbl,
                            pr.df_q,
                            pr.q,
                            fmt_pval(pr.p_q, &pfmt_tbl),
                            pr.tau2,
                            pr.i2,
                            pr.h2
                        );
                    }
                    println!("----------------+------------------------------------------------");
                    println!(
                        "{:>15} | {:>4} {:>8.2} {:>8} {:>8.3} {:>8.2} {:>8.2}",
                        "Overall",
                        pool.df_q,
                        pool.q,
                        fmt_pval(pool.p_q, &pfmt_tbl),
                        pool.tau2,
                        pool.i2,
                        pool.h2
                    );
                    if let Some((_, df_b, qb, p_b)) = qb_rows.first() {
                        println!(
                            "Test of group differences: Q_b = chi2({df_b}) = {:>6.2}   Prob > Q_b = {:>6}",
                            qb,
                            fmt_pval(*p_b, &pfmt_tbl)
                        );
                    }
                } else {
                    println!(
                        "          Group |    K   {:>10}   [{:>2}% conf. interval]   p-value",
                        es_lbl,
                        fmt_level(level)
                    );
                    println!("----------------+------------------------------------------------");
                    for sgvar in &sgvars {
                        let (vals, lbls) = read_group_labels(ds, sgvar)?;
                        let mut groups: BTreeMap<String, (String, Vec<usize>)> = BTreeMap::new();
                        for (li, &ri) in rows.iter().enumerate() {
                            if is_group_cell_missing(ds, sgvar, ri) {
                                continue;
                            }
                            groups
                                .entry(vals[ri].clone())
                                .or_insert_with(|| (lbls[ri].clone(), Vec::new()))
                                .1
                                .push(li);
                        }
                        println!("{sgvar}");
                        let mut group_pools = Vec::new();
                        let mut het_entries = Vec::new();
                        for (_gk, (glbl, idxs)) in &groups {
                            let ys: Vec<f64> = idxs.iter().map(|&i| es[i]).collect();
                            let ss: Vec<f64> = idxs.iter().map(|&i| se[i]).collect();
                            let sub_opts = subset_pool_options(&popts, idxs);
                            if let Ok(pr) = pool_studies(&ys, &ss, &sub_opts) {
                                let (lo_d, hi_d) = tf_ci(pr.ci_lb, pr.ci_ub, n_pool);
                                println!(
                                    "{:>15} | {:>4}   {:>10}   {:>10} {:>10}   {:>7}",
                                    glbl,
                                    pr.k,
                                    fmt_num(tf_val(pr.theta, n_pool), &cfmt),
                                    fmt_num(lo_d, &cfmt),
                                    fmt_num(hi_d, &cfmt),
                                    fmt_pval(pr.p, &pfmt_tbl),
                                );
                                het_entries.push((glbl.clone(), pr.clone()));
                                group_pools.push(pr);
                            }
                        }
                        if group_pools.len() >= 2 {
                            let mut sum_w = 0.0;
                            let mut sum_wt = 0.0;
                            for pr in &group_pools {
                                let w = 1.0 / (pr.se * pr.se).max(1e-18);
                                sum_w += w;
                                sum_wt += w * pr.theta;
                            }
                            let mean_t = sum_wt / sum_w;
                            let qb: f64 = group_pools
                                .iter()
                                .map(|pr| {
                                    let w = 1.0 / (pr.se * pr.se).max(1e-18);
                                    w * (pr.theta - mean_t) * (pr.theta - mean_t)
                                })
                                .sum();
                            let df_b = group_pools.len() - 1;
                            let p_b = crate::regression::chi2_sf(qb.max(0.0), df_b as f64);
                            qb_rows.push((sgvar.clone(), df_b, qb, p_b));
                        }
                        het_blocks.push((sgvar.clone(), het_entries));
                    }
                    println!("----------------+------------------------------------------------");
                    let (olo, ohi) = tf_ci(pool.ci_lb, pool.ci_ub, n_pool);
                    println!(
                        "{:>15} | {:>4}   {:>10}   {:>10} {:>10}   {:>7}",
                        "Overall",
                        pool.k,
                        fmt_num(tf_val(pool.theta, n_pool), &cfmt),
                        fmt_num(olo, &cfmt),
                        fmt_num(ohi, &cfmt),
                        fmt_pval(pool.p, &pfmt_tbl),
                    );
                    println!();
                    println!("Heterogeneity summary");
                    println!("          Group |   df        Q    P > Q     tau2     % I2       H2");
                    println!("----------------+------------------------------------------------");
                    for (sgvar, entries) in &het_blocks {
                        println!("{sgvar}");
                        for (glbl, pr) in entries {
                            println!(
                                "{:>15} | {:>4} {:>8.2} {:>8} {:>8.3} {:>8.2} {:>8.2}",
                                glbl,
                                pr.df_q,
                                pr.q,
                                fmt_pval(pr.p_q, &pfmt_tbl),
                                pr.tau2,
                                pr.i2,
                                pr.h2
                            );
                        }
                    }
                    println!("----------------+------------------------------------------------");
                    println!(
                        "{:>15} | {:>4} {:>8.2} {:>8} {:>8.3} {:>8.2} {:>8.2}",
                        "Overall",
                        pool.df_q,
                        pool.q,
                        fmt_pval(pool.p_q, &pfmt_tbl),
                        pool.tau2,
                        pool.i2,
                        pool.h2
                    );
                    if !qb_rows.is_empty() {
                        println!();
                        println!("Tests of group differences");
                        println!("                |   df      Q_b   P > Q_b");
                        println!("----------------+------------------------");
                        for (sgvar, df_b, qb, p_b) in &qb_rows {
                            println!(
                                "{:>15} | {:>4} {:>8.2}  {:>7}",
                                sgvar,
                                df_b,
                                qb,
                                fmt_pval(*p_b, &pfmt_tbl)
                            );
                        }
                    }
                }
            } else if !nostudies {
                let z = z_crit(level);
                let use_wilson = citype_wilson
                    && ms.datatype == "proportion"
                    && ms.nsvar.is_some()
                    && ms.nvar.is_some();
                if use_wilson {
                    println!("                                   Wilson");
                }
                println!(
                    "          Study | {:>10}   [{:>2}% conf. interval]   % weight",
                    es_lbl,
                    fmt_level(level)
                );
                println!("----------------+-------------------------------------------");
                let ev_col_opt = if use_wilson {
                    ms.nsvar.as_deref().and_then(|s| read_num_col(ds, s).ok())
                } else {
                    None
                };
                let n_col_opt = if use_wilson {
                    ms.nvar.as_deref().and_then(|s| read_num_col(ds, s).ok())
                } else {
                    None
                };
                let sum_iv_bb: f64 = if ms.is_barebones {
                    se.iter().map(|&s| 1.0 / (s * s)).sum()
                } else {
                    0.0
                };
                let mut order: Vec<usize> = (0..pool.k).collect();
                if let Some(ref sv_raw) = sort_var {
                    let (sv_main, sv_opts) = split_comma(sv_raw);
                    let sv_desc = sv_opts.to_ascii_lowercase().contains("desc");
                    let sv_name = sv_main.trim();
                    let col_opt = match sv_name {
                        "se" | "_meta_se" => Some(se.clone()),
                        "es" | "_meta_es" => Some(es.clone()),
                        "_meta_weight" => Some(pool.pct_weights.clone()),
                        other => {
                            let c = read_num_col(ds, other)?;
                            Some(rows.iter().map(|&r| c[r]).collect())
                        }
                    };
                    if let Some(scol) = col_opt {
                        order.sort_by(|&a, &b| {
                            let cmp = scol[a].total_cmp(&scol[b]);
                            if sv_desc { cmp.reverse() } else { cmp }
                        });
                    }
                }
                for &i in &order {
                    let n_i = ns_opt.as_ref().map(|ns| ns[i]).unwrap_or(100.0);
                    let pct_w = if ms.is_barebones && sum_iv_bb > 0.0 {
                        // Stata 19 `meta psycorr` bare-bones displays inverse-variance % weights (∝ n-1).
                        100.0 * (1.0 / (se[i] * se[i])) / sum_iv_bb
                    } else {
                        pool.pct_weights[i]
                    };
                    let (lo_d, hi_d) = if let (Some(ref ev), Some(ref nn)) = (&ev_col_opt, &n_col_opt) {
                        wilson_ci(ev[rows[i]], nn[rows[i]], level)
                    } else if ms.is_psycorr {
                        (
                            (es[i] - z * se[i]).clamp(-1.0, 1.0),
                            (es[i] + z * se[i]).clamp(-1.0, 1.0),
                        )
                    } else {
                        tf_ci_study(es[i] - z * se[i], es[i] + z * se[i], n_i)
                    };
                    println!(
                        "{:>15} | {:>10}   {:>10} {:>10}   {:>8.2}",
                        labels[i],
                        fmt_num(tf_study(es[i], n_i), &cfmt),
                        fmt_num(lo_d, &cfmt),
                        fmt_num(hi_d, &cfmt),
                        pct_w
                    );
                }
                println!("----------------+-------------------------------------------");
            }

            let theta_lbl = if let Some(ref tf) = transform {
                match tf.kind {
                    TransformKind::Exp => "exp(theta)",
                    TransformKind::Tanh => "tanh(theta)",
                    TransformKind::InvFtukey => "invftukey(theta)",
                    _ => "theta",
                }
            } else {
                "theta"
            };
            if subgroup_var.is_none() && cumulative_var.is_none() {
                let (olo, ohi) = tf_ci(pool.ci_lb, pool.ci_ub, n_pool);
                if nostudies && !leaveoneout {
                    println!(
                        "{:>15} | {:>10.6}   {:>10.6}   {:>7.2}  {:>6.3}   {:>10.6} {:>10.6}",
                        theta_lbl,
                        tf_val(pool.theta, n_pool),
                        pool.se,
                        pool.stat,
                        pool.p,
                        olo,
                        ohi,
                    );
                } else if leaveoneout {
                    println!(
                        "{:>15} | {:>10}   {:>10} {:>10}   {:>7}",
                        theta_lbl,
                        fmt_num(tf_val(pool.theta, n_pool), &cfmt),
                        fmt_num(olo, &cfmt),
                        fmt_num(ohi, &cfmt),
                        fmt_pval(pool.p, &pfmt_tbl),
                    );
                } else {
                    println!(
                        "{:>15} | {:>10}   {:>10} {:>10}",
                        theta_lbl,
                        fmt_num(tf_val(pool.theta, n_pool), &cfmt),
                        fmt_num(olo, &cfmt),
                        fmt_num(ohi, &cfmt),
                    );
                }
            }
            if citype_wilson && ms.datatype == "proportion" {
                println!("Note: Wilson CIs are reported only for individual studies.");
            }
            if let (Some(pl), Some(pu)) = (pool.pi_lb, pool.pi_ub) {
                let (plo, phi) = tf_ci(pl, pu, n_pool);
                println!(
                    "  {}% prediction interval for theta: [{}, {}]",
                    fmt_level(pred_lvl.unwrap_or(level)),
                    fmt_num(plo, &cfmt),
                    fmt_num(phi, &cfmt),
                );
            }
            if let (Some(cl), Some(cu)) = (pool.credi_lb, pool.credi_ub) {
                let (clo, chi) = tf_ci(cl, cu, n_pool);
                println!(
                    "  {}% credibility interval for theta: [{}, {}]",
                    fmt_level(cred_lvl.unwrap_or(80.0)),
                    fmt_num(clo, &cfmt),
                    fmt_num(chi, &cfmt),
                );
            }
            if subgroup_var.is_none() && cumulative_var.is_none() {
                println!();
                let (stat_disp, p_disp) = if is_invft && ms.estype == "ftukeyprop" && !pool.is_t {
                    let z0 = (1.0 / (n_pool + 1.0)).sqrt().asin();
                    let sd = (pool.theta - z0).abs() / pool.se;
                    let pd = 2.0 * (1.0 - normal_cdf(sd));
                    (sd, pd)
                } else {
                    (pool.stat, pool.p)
                };
                let stat_name = if pool.is_t {
                    format!("t({})", pool.df_t)
                } else {
                    "z".to_string()
                };
                println!(
                    "Test of theta = 0: {stat_name} = {:>6.2}   Prob > |{}| = {:>6}",
                    stat_disp,
                    if pool.is_t { "t" } else { "z" },
                    fmt_pval(p_disp, &pfmt_hdr)
                );
                if model != MetaModel::Common {
                    println!(
                        "Test of homogeneity: Q = chi2({}) = {:>6.2}   Prob > Q = {:>6}",
                        pool.df_q,
                        pool.q,
                        fmt_pval(pool.p_q, &pfmt_hdr)
                    );
                }
            }
        }

        // Populate r() (preserve subgroup Q_b if already stored)
        let saved_qb = self.r_results.get("Q_b").cloned();
        let saved_dfqb = self.r_results.get("df_Q_b").cloned();
        let saved_pqb = self.r_results.get("p_Q_b").cloned();
        self.r_results.clear();
        if let Some(v) = saved_qb { self.r_results.insert("Q_b".to_string(), v); }
        if let Some(v) = saved_dfqb { self.r_results.insert("df_Q_b".to_string(), v); }
        if let Some(v) = saved_pqb { self.r_results.insert("p_Q_b".to_string(), v); }
        self.r_results.insert("N".to_string(), Cell::Number(pool.k as f64));
        self.r_results.insert("theta".to_string(), Cell::Number(pool.theta));
        self.r_results.insert("se".to_string(), Cell::Number(pool.se));
        self.r_results.insert("ci_lb".to_string(), Cell::Number(pool.ci_lb));
        self.r_results.insert("ci_ub".to_string(), Cell::Number(pool.ci_ub));
        self.r_results.insert("tau2".to_string(), Cell::Number(pool.tau2));
        self.r_results.insert("I2".to_string(), Cell::Number(pool.i2));
        self.r_results.insert("H2".to_string(), Cell::Number(pool.h2));
        self.r_results.insert("Q".to_string(), Cell::Number(pool.q));
        self.r_results.insert("df_Q".to_string(), Cell::Number(pool.df_q as f64));
        self.r_results.insert("p_Q".to_string(), Cell::Number(pool.p_q));
        self.r_results.insert("p".to_string(), Cell::Number(pool.p));
        if pool.is_t {
            self.r_results.insert("t".to_string(), Cell::Number(pool.stat));
            self.r_results.insert("df_t".to_string(), Cell::Number(pool.df_t as f64));
        } else {
            self.r_results.insert("z".to_string(), Cell::Number(pool.stat));
        }
        if let (Some(pl), Some(pu)) = (pool.pi_lb, pool.pi_ub) {
            self.r_results.insert("pi_lb".to_string(), Cell::Number(pl));
            self.r_results.insert("pi_ub".to_string(), Cell::Number(pu));
        }
        if let Some(ref adj) = pool.seadj {
            self.r_results.insert("seadj".to_string(), Cell::Number(*adj));
        }
        self.r_results
            .insert("model".to_string(), Cell::String(model.as_str().to_string()));
        self.r_results
            .insert("method".to_string(), Cell::String(method.as_str().to_string()));
        self.r_results
            .insert("level".to_string(), Cell::Number(level));
        Ok(())
    }

    fn exec_meta_regress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed_reg = rest.trim();
        let (main, opts_str) = split_comma(trimmed_reg);
        let (rhs_str, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("random", 3), ("re", 2), ("common", 3), ("ce", 2), ("fixed", 2), ("fe", 2),
                ("noconstant", 5), ("multiplicative", 4), ("tdistribution", 5),
                ("eform", 5), ("noheader", 6), ("notable", 5), ("nometashow", 7),
                ("metashow", 5), ("reml", 4), ("mle", 2), ("dlaird", 2), ("ebayes", 2),
                ("sjonkman", 2), ("hedges", 2), ("hschmidt", 2), ("invvariance", 3), ("iv", 2),
                ("nolog", 5), ("log", 3),
            ],
            &[
                ("random", 3), ("common", 3), ("fixed", 2), ("se", 2), ("level", 2),
                ("tau2", 4), ("i2", 2), ("cformat", 4), ("cfmt", 4), ("pformat", 4), ("pfmt", 4),
                ("sformat", 4), ("iterate", 4), ("tolerance", 3), ("from", 4),
            ],
        )?;
        // Replay mode when called with empty RHS (e.g., `meta regress` or `meta regress, eform`)
        if rhs_str.trim().is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none()
            && self.last_meta_reg.is_some()
            && matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "meta regress")
            && (trimmed_reg.is_empty() || trimmed_reg.starts_with(','))
        {
            let res = self.last_meta_reg.clone().unwrap();
            let level = parse_level_opt(&opts, res.level)?;
            let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");
            let pfmt_tbl = parse_fmt_opt(&opts, &[("pformat", 4), ("pfmt", 4)], "%6.3f");
            let pfmt_hdr = parse_fmt_opt(&opts, &[("pformat", 4), ("pfmt", 4)], "%6.4f");
            let eform = opts.iter().any(|o| opt_flag(o, "eform", 5));
            let noheader = opts.iter().any(|o| opt_flag(o, "noheader", 6));
            let notable = opts.iter().any(|o| opt_flag(o, "notable", 5));
            let nometashow_opt = opts.iter().any(|o| opt_flag(o, "nometashow", 7));
            let metashow_opt = opts.iter().any(|o| opt_flag(o, "metashow", 5));
            let ms_nometashow = self
                .dataset
                .as_ref()
                .and_then(|ds| MetaSettings::from_dataset(ds).ok())
                .is_some_and(|m| m.nometashow);
            let show_meta_hdr = (!ms_nometashow && !nometashow_opt) || metashow_opt;
            if !quiet {
                print_meta_regress_output(
                    &res,
                    show_meta_hdr,
                    noheader,
                    notable,
                    eform,
                    level,
                    &cfmt,
                    &pfmt_tbl,
                    &pfmt_hdr,
                );
            }
            return Ok(());
        }
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let explicit_model_method = has_explicit_model_method(&opts);
        let (mut model, mut method, tau2_fixed, i2_fixed) =
            parse_model_method_opts(&opts, ms.model, ms.method, ms.is_psycorr)?;
        if ms.is_psycorr && method == MetaMethod::Icma {
            if !quiet {
                println!("note: method icma is not allowed with meta regress; using reml method");
            }
            model = MetaModel::Random;
            method = MetaMethod::Reml;
        }
        if explicit_model_method && matches!(method, MetaMethod::Mhaenszel | MetaMethod::Peto) {
            return Err(rc_err(
                198,
                format!("method {} not allowed with meta regress", method.as_str()),
            ));
        }
        let (kh, trunc) = parse_se_adj(&opts)?;
        let level = parse_level_opt(&opts, ms.level)?;
        let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");
        let pfmt_tbl = parse_fmt_opt(&opts, &[("pformat", 4), ("pfmt", 4)], "%6.3f");
        let pfmt_hdr = parse_fmt_opt(&opts, &[("pformat", 4), ("pfmt", 4)], "%6.4f");
        let noconstant = opts.iter().any(|o| opt_flag(o, "noconstant", 5));
        let multiplicative = opts.iter().any(|o| opt_flag(o, "multiplicative", 4));
        let tdist = opts.iter().any(|o| opt_flag(o, "tdistribution", 5));
        let eform = opts.iter().any(|o| opt_flag(o, "eform", 5));
        let noheader = opts.iter().any(|o| opt_flag(o, "noheader", 6));
        let notable = opts.iter().any(|o| opt_flag(o, "notable", 5));
        let nometashow_opt = opts.iter().any(|o| opt_flag(o, "nometashow", 7));
        let metashow_opt = opts.iter().any(|o| opt_flag(o, "metashow", 5));
        let show_meta_hdr = (!ms.nometashow && !nometashow_opt) || metashow_opt;

        let (mut rows, mut es, mut se, _labels) = self.meta_valid_rows(&ms, &qualifiers)?;
        let rhs_tokens: Vec<String> = split_names(&rhs_str)
            .into_iter()
            .filter(|t| t != "_cons")
            .collect();
        if model == MetaModel::Common && !rhs_tokens.is_empty() {
            return Err(rc_err(
                498,
                "common-effect meta-regression with moderators is not allowed",
            ));
        }
        if !explicit_model_method && matches!(method, MetaMethod::Mhaenszel | MetaMethod::Peto) {
            if !quiet {
                println!(
                    "note: method {} is not allowed with meta regress; using invvariance method",
                    method.as_str()
                );
            }
            method = MetaMethod::InvVariance;
        }
        let mut x_rows: Vec<Vec<f64>> = vec![Vec::new(); rows.len()];
        let mut mod_names: Vec<String> = Vec::new();
        let mut mod_terms: Vec<DesignTerm> = Vec::new();
        if !rhs_tokens.is_empty() {
            let (mat, names, terms) = expand_design_matrix(ds, &rows, &rhs_tokens)?;
            let keep: Vec<usize> = mat
                .iter()
                .enumerate()
                .filter(|(_, r)| r.iter().all(|v| v.is_finite()))
                .map(|(i, _)| i)
                .collect();
            if keep.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            rows = keep.iter().map(|&i| rows[i]).collect();
            es = keep.iter().map(|&i| es[i]).collect();
            se = keep.iter().map(|&i| se[i]).collect();
            x_rows = keep.iter().map(|&i| mat[i].clone()).collect();
            mod_names = names;
            mod_terms = terms;
        }
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let mut col_names = mod_names.clone();
        if !noconstant {
            for r in &mut x_rows {
                r.push(1.0);
            }
            col_names.push("_cons".to_string());
        }

        let ropts = MetaRegOptions {
            model,
            method,
            multiplicative,
            khartung: kh,
            kh_truncated: trunc,
            tdist,
            tau2_fixed,
            i2_fixed,
            noconstant,
            level,
            ..Default::default()
        };
        let res = fit_meta_regress(
            &es,
            &se,
            &x_rows,
            col_names,
            mod_names,
            rows.clone(),
            ms.eslabel.clone(),
            ms.esvar.clone(),
            ms.sevar.clone(),
            &ropts,
        )?;

        if !quiet {
            print_meta_regress_output(
                &res,
                show_meta_hdr,
                noheader,
                notable,
                eform,
                level,
                &cfmt,
                &pfmt_tbl,
                &pfmt_hdr,
            );
        }

        // Store e() results & FittedRegression so margins / predict work
        let mut sample_mask = vec![false; ds.row_count()];
        for &r in &rows {
            sample_mask[r] = true;
        }
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("meta regress".to_string()));
        self.e_results
            .insert("cmd2".to_string(), Cell::String("meta".to_string()));
        self.e_results
            .insert("depvar".to_string(), Cell::String(ms.esvar.clone()));
        self.e_results
            .insert("model".to_string(), Cell::String(model.as_str().to_string()));
        self.e_results
            .insert("method".to_string(), Cell::String(method.as_str().to_string()));
        self.e_results.insert("N".to_string(), Cell::Number(res.n as f64));
        self.e_results.insert("rank".to_string(), Cell::Number(res.p as f64));
        self.e_results.insert("df_m".to_string(), Cell::Number(res.df_m as f64));
        if res.use_t {
            self.e_results.insert("df_r".to_string(), Cell::Number(res.df_r as f64));
        }
        self.e_results.insert("tau2".to_string(), Cell::Number(res.tau2));
        self.e_results.insert("I2".to_string(), Cell::Number(res.i2_res));
        self.e_results.insert("H2".to_string(), Cell::Number(res.h2_res));
        self.e_results.insert("I2_res".to_string(), Cell::Number(res.i2_res));
        self.e_results.insert("H2_res".to_string(), Cell::Number(res.h2_res));
        self.e_results.insert("R2".to_string(), Cell::Number(res.r2));
        self.e_results.insert("Q_res".to_string(), Cell::Number(res.q_res));
        self.e_results
            .insert("df_Q_res".to_string(), Cell::Number(res.df_q_res as f64));
        self.e_results
            .insert("p_Q_res".to_string(), Cell::Number(res.p_q_res));
        self.e_results.insert("p".to_string(), Cell::Number(res.p_model));
        if let Some(c2) = res.chi2 {
            self.e_results.insert("chi2".to_string(), Cell::Number(c2));
        }
        if let Some(f) = res.f_stat {
            self.e_results.insert("F".to_string(), Cell::Number(f));
        }
        let mut b_mat = StataMatrix::new(1, res.p, res.b.clone());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = res.col_names.clone();
        let v_flat: Vec<f64> = res.vcov.iter().flat_map(|r| r.iter().copied()).collect();
        let mut v_mat = StataMatrix::new(res.p, res.p, v_flat);
        v_mat.row_names = res.col_names.clone();
        v_mat.col_names = res.col_names.clone();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        let mut bc = HashMap::new();
        let mut sc = HashMap::new();
        for (j, nm) in res.col_names.iter().enumerate() {
            bc.insert(nm.clone(), res.b[j]);
            sc.insert(nm.clone(), res.se[j]);
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);
        self.e_sample = Some(sample_mask.clone());
        self.last_meta_reg = Some(res.clone());
        self.last_meta_me = None;
        self.last_meta_mv = None;
        // Mirror into FittedRegression so `margins` / `test` work out of the box
        let f_reg = build_meta_fitted_reg(
            ms.esvar.clone(),
            res.moderators.clone(),
            mod_terms,
            res.b.clone(),
            res.se.clone(),
            res.vcov.clone(),
            res.noconstant,
            sample_mask,
            res.n,
            res.df_m,
            if res.use_t { res.df_r } else { 0 },
            res.tau2.sqrt(),
            res.r2 / 100.0,
            res.r2 / 100.0,
            res.q_res,
            res.f_stat,
            res.chi2,
            None,
            res.p,
        );
        self.last_regression = Some(f_reg);
        Ok(())
    }

    fn exec_meta_bias(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (mod_str, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("egger", 3), ("harbord", 4), ("peters", 3), ("begg", 4),
                ("traditional", 4), ("tdistribution", 5), ("detail", 3),
                ("random", 3), ("re", 2), ("common", 3), ("ce", 2), ("fixed", 2), ("fe", 2),
                ("reml", 4), ("mle", 2), ("dlaird", 2), ("ebayes", 2), ("sjonkman", 2),
                ("hedges", 2), ("hschmidt", 2), ("invvariance", 3), ("iv", 2),
                ("multiplicative", 4), ("nometashow", 7), ("metashow", 5),
                ("nolog", 5), ("log", 3),
            ],
            &[
                ("random", 3), ("common", 3), ("fixed", 2), ("se", 2), ("level", 2),
                ("tau2", 4), ("i2", 2), ("iterate", 4), ("tolerance", 3), ("from", 4),
            ],
        )?;
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let (mut rows, mut es, mut se, _) = self.meta_valid_rows(&ms, &qualifiers)?;
        let mod_tokens = split_names(&mod_str);
        let mut kind = BiasTestKind::Egger;
        let mut traditional = false;
        let mut tdist = false;
        let mut detail = false;
        for opt in &opts {
            if opt_flag(opt, "egger", 3) {
                kind = BiasTestKind::Egger;
            } else if opt_flag(opt, "harbord", 4) {
                kind = BiasTestKind::Harbord;
            } else if opt_flag(opt, "peters", 3) {
                kind = BiasTestKind::Peters;
            } else if opt_flag(opt, "begg", 4) {
                kind = BiasTestKind::Begg;
            } else if opt_flag(opt, "traditional", 4) {
                traditional = true;
            } else if opt_flag(opt, "tdistribution", 5) {
                tdist = true;
            } else if opt_flag(opt, "detail", 3) {
                detail = true;
            }
        }
        let explicit_model_method = has_explicit_model_method(&opts);
        let (mut model, mut method, tau2_fixed, i2_fixed) = if traditional {
            (MetaModel::Fixed, MetaMethod::InvVariance, None, None)
        } else {
            parse_model_method_opts(&opts, ms.model, ms.method, false)?
        };
        if kind != BiasTestKind::Begg && !traditional {
            if explicit_model_method
                && matches!(method, MetaMethod::Icma | MetaMethod::Mhaenszel | MetaMethod::Peto)
            {
                return Err(rc_err(
                    198,
                    format!("method {} not allowed with meta bias", method.as_str()),
                ));
            }
        }
        if kind != BiasTestKind::Begg && model == MetaModel::Common && !mod_tokens.is_empty() {
            return Err(rc_err(
                498,
                "meta bias with moderators not supported with a common-effect model",
            ));
        }
        if kind != BiasTestKind::Begg && !traditional && !explicit_model_method {
            if method == MetaMethod::Icma {
                if !quiet {
                    println!("note: method icma is not allowed with meta bias; using reml method");
                }
                model = MetaModel::Random;
                method = MetaMethod::Reml;
            } else if matches!(method, MetaMethod::Mhaenszel | MetaMethod::Peto) {
                if !quiet {
                    println!(
                        "note: method {} is not allowed with meta bias; using invvariance method",
                        method.as_str()
                    );
                }
                method = MetaMethod::InvVariance;
            }
        }
        let mut mod_cols = Vec::new();
        let mut mod_names = Vec::new();
        if !mod_tokens.is_empty() {
            let (mat, names, _) = expand_design_matrix(ds, &rows, &mod_tokens)?;
            let keep: Vec<usize> = mat
                .iter()
                .enumerate()
                .filter(|(_, r)| r.iter().all(|v| v.is_finite()))
                .map(|(i, _)| i)
                .collect();
            if keep.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            rows = keep.iter().map(|&i| rows[i]).collect();
            es = keep.iter().map(|&i| es[i]).collect();
            se = keep.iter().map(|&i| se[i]).collect();
            for j in 0..names.len() {
                mod_cols.push(keep.iter().map(|&i| mat[i][j]).collect());
            }
            mod_names = names;
        }
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        self.r_results.clear();
        if kind == BiasTestKind::Begg {
            let br = run_begg_test(&es, &se)?;
            if !quiet {
                println!();
                println!("Begg's test for small-study effects");
                println!("  Kendall's score = {:>8.2}", br.score);
                println!("  SE of score     = {:>8.2}", br.se_score);
                println!("  z               = {:>8.2}", br.z);
                println!("  Prob > |z|      = {:>8.4}", br.p);
            }
            self.r_results.insert("N".to_string(), Cell::Number(br.k as f64));
            self.r_results.insert("score".to_string(), Cell::Number(br.score));
            self.r_results.insert("se_score".to_string(), Cell::Number(br.se_score));
            self.r_results.insert("z".to_string(), Cell::Number(br.z));
            self.r_results.insert("p".to_string(), Cell::Number(br.p));
            self.r_results
                .insert("test".to_string(), Cell::String("begg".to_string()));
            self.r_results
                .insert("testtype".to_string(), Cell::String("begg".to_string()));
            return Ok(());
        }
        let ropts = MetaRegOptions {
            model,
            method,
            multiplicative: traditional,
            tdist: tdist || traditional,
            tau2_fixed,
            i2_fixed,
            level: self.level,
            ..Default::default()
        };
        let b22 = read_binary_2x2(ds, &ms, &rows);
        let b22_ref = b22
            .as_ref()
            .map(|(a, b, c, d)| (a.as_slice(), b.as_slice(), c.as_slice(), d.as_slice()));
        let res = run_bias_regression(
            kind,
            &es,
            &se,
            b22_ref,
            &ms.estype,
            &mod_cols,
            &mod_names,
            &ropts,
        )?;
        if !quiet {
            println!();
            println!(
                "Regression-based {} test for small-study effects",
                kind.label()
            );
            println!("  Number of studies = {:>4}", res.reg.n);
            println!("  Model: {}  Method: {}", model.label(), method.label());
            if !mod_tokens.is_empty() {
                let disp_mods: Vec<String> = mod_tokens
                    .iter()
                    .map(|t| t.rsplit('.').next().unwrap_or(t).to_string())
                    .collect();
                println!("  Moderators: {}", disp_mods.join(" "));
            }
            if traditional {
                println!("  Dispersion phi = {:>6.2}", res.reg.phi);
            }
            if let Some(fv) = res.reg.f_stat {
                println!(
                    "  Model F({}, {}) = {:>6.2}",
                    res.reg.df_m, res.reg.df_r, fv
                );
            }
            if detail {
                let sn = if res.reg.use_t { "t" } else { "z" };
                println!();
                println!(
                    "{:>13} | {:>11}  {:>10}  {:>7}  {:>6}   [{:>2}% conf. interval]",
                    ms.esvar,
                    "Coefficient",
                    "Std. err.",
                    sn,
                    format!("P>|{sn}|"),
                    fmt_level(self.level)
                );
                println!("--------------+----------------------------------------------------------------");
                for j in 0..res.reg.p {
                    println!(
                        "{:>13} | {:>11}  {:>10}  {:>7.2}  {:>6.3}   {:>10} {:>10}",
                        res.reg.col_names[j],
                        fmt_num(res.reg.b[j], "%9.7g"),
                        fmt_num(res.reg.se[j], "%9.7g"),
                        res.reg.stats[j],
                        res.reg.pvals[j],
                        fmt_num(res.reg.ci_lb[j], "%9.7g"),
                        fmt_num(res.reg.ci_ub[j], "%9.7g"),
                    );
                }
                println!("--------------+----------------------------------------------------------------");
                println!();
            }
            println!("  beta1       = {:>6.2}", res.beta1);
            println!("  SE of beta1 = {:>6.3}", res.se);
            let sn = if res.is_t { "t" } else { "z" };
            println!("  {sn}           = {:>6.2}", res.stat);
            println!("  Prob > |{sn}| = {:>6.4}", res.p);
        }
        self.r_results.insert("N".to_string(), Cell::Number(res.reg.n as f64));
        self.r_results.insert("beta1".to_string(), Cell::Number(res.beta1));
        self.r_results.insert("se".to_string(), Cell::Number(res.se));
        self.r_results.insert("p".to_string(), Cell::Number(res.p));
        if res.is_t {
            self.r_results.insert("t".to_string(), Cell::Number(res.stat));
            self.r_results.insert("df".to_string(), Cell::Number(res.df as f64));
        } else {
            self.r_results.insert("z".to_string(), Cell::Number(res.stat));
        }
        self.r_results
            .insert("test".to_string(), Cell::String(kind.as_str().to_string()));
        self.r_results
            .insert("testtype".to_string(), Cell::String(kind.as_str().to_string()));
        Ok(())
    }

    fn exec_meta_trimfill(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("eform", 5), ("or", 2), ("rr", 2), ("left", 4), ("right", 5),
                ("funnel", 3), ("random", 3), ("re", 2), ("common", 3), ("ce", 2),
                ("fixed", 2), ("fe", 2), ("reml", 4), ("mle", 2), ("dlaird", 2),
                ("ebayes", 2), ("sjonkman", 2), ("hedges", 2), ("hschmidt", 2),
                ("invvariance", 3), ("iv", 2), ("nometashow", 7), ("metashow", 5),
                ("nolog", 5), ("log", 3), ("noheader", 6), ("notable", 5),
            ],
            &[
                ("estimator", 3), ("itermethod", 5), ("poolmethod", 5), ("funnel", 3),
                ("level", 2), ("random", 3), ("common", 3), ("fixed", 2),
                ("iterate", 4), ("tolerance", 3), ("saving", 3), ("cformat", 4),
                ("pformat", 4), ("transform", 5),
            ],
        )?;
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let (rows, es, se, _) = self.meta_valid_rows(&ms, &qualifiers)?;
        let level = parse_level_opt(&opts, ms.level)?;
        let explicit_model_method = has_explicit_model_method(&opts);
        let (def_model, def_method, _, _) =
            parse_model_method_opts(&opts, ms.model, ms.method, false)?;
        if explicit_model_method
            && matches!(def_method, MetaMethod::Icma | MetaMethod::Mhaenszel | MetaMethod::Peto)
        {
            return Err(rc_err(
                198,
                format!("method {} not allowed with meta trimfill", def_method.as_str()),
            ));
        }
        let mut transform: Option<TransformSpec> = None;
        let mut estimator = TrimFillEstimator::Linear;
        let mut side = None;
        let mut iter_model = def_model;
        let mut iter_method = def_method;
        let mut pool_model = def_model;
        let mut pool_method = def_method;
        let mut do_funnel = false;
        let mut funnel_contours: Vec<f64> = Vec::new();
        let mut funnel_contour_side = String::new();
        let mut has_saving = false;
        for opt in &opts {
            if opt_flag(opt, "eform", 5) {
                transform = Some(TransformSpec::parse("exp(ES):exp", "harmonic")?);
            } else if opt_flag(opt, "or", 2) {
                transform = Some(TransformSpec::parse("Odds ratio:or", "harmonic")?);
            } else if opt_flag(opt, "rr", 2) {
                transform = Some(TransformSpec::parse("Risk ratio:rr", "harmonic")?);
            } else if let Some(v) = opt_paren(opt, "transform", 5) {
                transform = Some(TransformSpec::parse(&v, "harmonic")?);
            } else if let Some(v) = opt_paren(opt, "estimator", 3) {
                estimator = match v.trim().to_ascii_lowercase().as_str() {
                    "linear" | "lin" | "l0" => TrimFillEstimator::Linear,
                    "run" | "r0" => TrimFillEstimator::Run,
                    "quadratic" | "quad" | "q0" => TrimFillEstimator::Quadratic,
                    other => return Err(rc_err(198, format!("invalid estimator({other})"))),
                };
            } else if opt_flag(opt, "left", 4) {
                side = Some(true);
            } else if opt_flag(opt, "right", 5) {
                side = Some(false);
            } else if let Some(v) = opt_paren(opt, "itermethod", 5) {
                let vl = v.trim().to_ascii_lowercase();
                let (m_model, m_method) = match vl.as_str() {
                    "fixed" | "fix" | "fe" => (MetaModel::Fixed, MetaMethod::InvVariance),
                    "common" | "comm" | "com" | "ce" => (MetaModel::Common, MetaMethod::InvVariance),
                    "random" | "rand" | "ran" | "re" => (MetaModel::Random, MetaMethod::Reml),
                    _ => {
                        let m = MetaMethod::parse_any(&vl)
                            .ok_or_else(|| rc_err(198, format!("invalid itermethod({})", v.trim())))?;
                        if matches!(m, MetaMethod::Mhaenszel | MetaMethod::Peto | MetaMethod::Icma) {
                            return Err(rc_err(198, format!("method {} not allowed in itermethod()", v.trim())));
                        }
                        let md = if m == MetaMethod::InvVariance {
                            MetaModel::Fixed
                        } else {
                            MetaModel::Random
                        };
                        (md, m)
                    }
                };
                iter_model = m_model;
                iter_method = m_method;
            } else if let Some(v) = opt_paren(opt, "poolmethod", 5) {
                let vl = v.trim().to_ascii_lowercase();
                let (m_model, m_method) = match vl.as_str() {
                    "fixed" | "fix" | "fe" => (MetaModel::Fixed, MetaMethod::InvVariance),
                    "common" | "comm" | "com" | "ce" => (MetaModel::Common, MetaMethod::InvVariance),
                    "random" | "rand" | "ran" | "re" => (MetaModel::Random, MetaMethod::Reml),
                    _ => {
                        let m = MetaMethod::parse_any(&vl)
                            .ok_or_else(|| rc_err(198, format!("invalid poolmethod({})", v.trim())))?;
                        if matches!(m, MetaMethod::Mhaenszel | MetaMethod::Peto | MetaMethod::Icma) {
                            return Err(rc_err(198, format!("method {} not allowed in poolmethod()", v.trim())));
                        }
                        let md = if m == MetaMethod::InvVariance {
                            MetaModel::Fixed
                        } else {
                            MetaModel::Random
                        };
                        (md, m)
                    }
                };
                pool_model = m_model;
                pool_method = m_method;
            } else if opt_flag(opt, "funnel", 3) {
                do_funnel = true;
            } else if let Some(fsub) = opt_paren(opt, "funnel", 3) {
                do_funnel = true;
                for ft in split_option_tokens(&fsub) {
                    if let Some(cv) = opt_paren(&ft, "contours", 7) {
                        let (cnums, csub) = split_comma(&cv);
                        funnel_contours = cnums
                            .split(|ch: char| ch.is_whitespace() || ch == ',')
                            .filter(|s| !s.is_empty())
                            .filter_map(|s| s.parse::<f64>().ok())
                            .collect();
                        let csub_l = csub.to_ascii_lowercase();
                        if csub_l.contains("upper") {
                            funnel_contour_side = "upper".to_string();
                        } else if csub_l.contains("lower") {
                            funnel_contour_side = "lower".to_string();
                        }
                    }
                }
            } else if opt_paren(opt, "saving", 3).is_some() {
                has_saving = true;
            }
        }
        if iter_method == MetaMethod::Icma || pool_method == MetaMethod::Icma {
            if !quiet {
                println!("note: method icma is not allowed with meta trimfill; using reml method");
            }
            if iter_method == MetaMethod::Icma {
                iter_model = MetaModel::Random;
                iter_method = MetaMethod::Reml;
            }
            if pool_method == MetaMethod::Icma {
                pool_model = MetaModel::Random;
                pool_method = MetaMethod::Reml;
            }
        } else if matches!(iter_method, MetaMethod::Mhaenszel | MetaMethod::Peto)
            || matches!(pool_method, MetaMethod::Mhaenszel | MetaMethod::Peto)
        {
            let bad_m = if matches!(iter_method, MetaMethod::Mhaenszel | MetaMethod::Peto) {
                iter_method
            } else {
                pool_method
            };
            if !quiet {
                println!(
                    "note: method {} is not allowed with meta trimfill; using invvariance method",
                    bad_m.as_str()
                );
            }
            if matches!(iter_method, MetaMethod::Mhaenszel | MetaMethod::Peto) {
                iter_method = MetaMethod::InvVariance;
            }
            if matches!(pool_method, MetaMethod::Mhaenszel | MetaMethod::Peto) {
                pool_method = MetaMethod::InvVariance;
            }
        }
        let tf = run_trimfill(
            &es,
            &se,
            estimator,
            side,
            iter_model,
            iter_method,
            pool_model,
            pool_method,
            level,
            100,
        )?;
        let tx = |x: f64| -> f64 {
            if let Some(ref tr) = transform {
                tr.apply(x, 100.0)
            } else {
                x
            }
        };
        let tx_ci = |lo: f64, hi: f64| -> (f64, f64) {
            if let Some(ref tr) = transform {
                tr.apply_ci(lo, hi, 100.0)
            } else {
                (lo, hi)
            }
        };
        let hdr_lbl = transform
            .as_ref()
            .map(|t| t.label.as_str())
            .unwrap_or("Effect size");
        if !quiet {
            let (obs_lo, obs_hi) = tx_ci(tf.obs_pool.ci_lb, tf.obs_pool.ci_ub);
            let (full_lo, full_hi) = tx_ci(tf.full_pool.ci_lb, tf.full_pool.ci_ub);
            println!();
            println!("Nonparametric trim-and-fill analysis of publication bias");
            println!("{} estimator, imputing on the {}", estimator.label(), if tf.side_left { "left" } else { "right" });
            println!("  Number of studies = {:>4}", tf.k_tot);
            println!("           observed = {:>4}", tf.k_obs);
            println!("            imputed = {:>4}", tf.k_imp);
            println!();
            println!("     Studies | {:>10}   [{:>2}% conf. interval]", hdr_lbl, fmt_level(level));
            println!("-------------+-----------------------------------");
            println!(
                "    Observed | {:>10.4}   {:>10.4} {:>10.4}",
                tx(tf.obs_pool.theta),
                obs_lo,
                obs_hi
            );
            println!(
                "Observed + Imputed | {:>10.4}   {:>10.4} {:>10.4}",
                tx(tf.full_pool.theta),
                full_lo,
                full_hi
            );
        }
        if do_funnel || has_saving {
            let fspec = FunnelPlotSpec {
                title: "Funnel plot (trim-and-fill)".to_string(),
                x_label: ms.eslabel.clone(),
                y_label: "Standard error".to_string(),
                xs: es.clone(),
                ys: se.clone(),
                theta: tf.full_pool.theta,
                metric: "se".to_string(),
                levels: vec![level],
                contours: funnel_contours,
                contour_side: funnel_contour_side,
                imputed_xs: tf.imp_es.clone(),
                imputed_ys: tf.imp_se.clone(),
            };
            let svg = render_funnel_svg(&fspec);
            if has_saving {
                self.save_svg_opts(svg, &opts, quiet)?;
            } else {
                self.last_graph_svg = Some(svg);
            }
        }
        let mut table = StataMatrix::new(
            2,
            3,
            vec![
                tf.obs_pool.theta,
                tf.obs_pool.ci_lb,
                tf.obs_pool.ci_ub,
                tf.full_pool.theta,
                tf.full_pool.ci_lb,
                tf.full_pool.ci_ub,
            ],
        );
        table.row_names = vec!["Observed".to_string(), "Obs+Imputed".to_string()];
        table.col_names = vec!["theta".to_string(), "ci_lb".to_string(), "ci_ub".to_string()];
        self.r_results.clear();
        self.r_results.insert("K_observed".to_string(), Cell::Number(tf.k_obs as f64));
        self.r_results.insert("K_imputed".to_string(), Cell::Number(tf.k_imp as f64));
        self.r_results.insert("K_total".to_string(), Cell::Number(tf.k_tot as f64));
        self.r_results.insert("converged".to_string(), Cell::Number(if tf.converged { 1.0 } else { 0.0 }));
        self.r_results.insert(
            "side".to_string(),
            Cell::String(if tf.side_left { "left" } else { "right" }.to_string()),
        );
        self.r_results.insert(
            "estimator".to_string(),
            Cell::String(estimator.as_str().to_string()),
        );
        self.r_matrices.insert("table".to_string(), table);
        let _ = rows;
        Ok(())
    }

    fn save_svg_opts(&mut self, svg: String, opts: &[String], quiet: bool) -> Result<(), String> {
        for opt in opts {
            if let Some(nm) = parse_paren_option(opt, &["name"]) {
                let (nstr, _) = split_comma(&nm);
                let key = nstr.trim().to_string();
                if !key.is_empty() {
                    self.named_graphs.insert(key, svg.clone());
                }
            }
            if let Some(sv) = parse_paren_option(opt, &["saving"]) {
                let (fname, fopts) = split_comma(&sv);
                let fname = strip_quotes(fname.trim());
                let replace = fopts.to_ascii_lowercase().contains("replace");
                let mut path = self.resolve_path(fname)?;
                if path.extension().is_none() {
                    path.set_extension("svg");
                }
                if path.exists() && !replace {
                    return Err(rc_err(
                        602,
                        format!("file {} already exists; specify replace", path.display()),
                    ));
                }
                if let Some(p) = path.parent() {
                    if !p.as_os_str().is_empty() {
                        let _ = std::fs::create_dir_all(p);
                    }
                }
                std::fs::write(&path, &svg)
                    .map_err(|e| format!("could not write {}: {e}", path.display()))?;
                if !quiet {
                    println!("(file {} written in SVG format)", path.display());
                }
            }
        }
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    fn exec_meta_forestplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (col_str, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let (model, method, tau2_fixed, i2_fixed) =
            parse_model_method_opts(&opts, ms.model, ms.method, ms.is_psycorr)?;
        let (kh, trunc) = parse_se_adj(&opts)?;
        let level = parse_level_opt(&opts, ms.level)?;
        let (mut rows, mut es, mut se, mut labels) = self.meta_valid_rows(&ms, &qualifiers)?;
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let mut transform: Option<TransformSpec> = None;
        let mut subgroup_var = None;
        let mut cumulative_var = None;
        let mut sort_var = None;
        let mut leaveoneout = false;
        let mut crop_lo = None;
        let mut crop_hi = None;
        let mut null_line = Some(0.0);
        let mut es_line = None;
        let mut pred_lvl = None;
        let mut cred_lvl = None;
        let mut tdist = false;
        let mut title = String::new();
        let mut rob_vars: Vec<String> = Vec::new();
        let mut rob_labels: Vec<String> = Vec::new();
        let mut plot_specs: Vec<String> = Vec::new();

        for opt in &opts {
            if opt_flag(opt, "eform", 5) {
                transform = Some(TransformSpec::parse("exp(ES):exp", "harmonic")?);
                null_line = Some(1.0);
            } else if opt_flag(opt, "or", 2) {
                transform = Some(TransformSpec::parse("Odds ratio:or", "harmonic")?);
                null_line = Some(1.0);
            } else if opt_flag(opt, "rr", 2) {
                transform = Some(TransformSpec::parse("Risk ratio:rr", "harmonic")?);
                null_line = Some(1.0);
            } else if opt_flag(opt, "proportion", 4) || opt_flag(opt, "prevalence", 4) {
                let lbl = if opt_flag(opt, "prevalence", 4) { "Prevalence" } else { "Proportion" };
                transform = Some(TransformSpec::parse(&format!("{lbl}:invftukey"), "harmonic")?);
                null_line = None;
            } else if opt_flag(opt, "tdistribution", 5) {
                tdist = true;
            } else if let Some(v) = opt_paren(opt, "transform", 5) {
                let tf = TransformSpec::parse(&v, "harmonic")?;
                null_line = if matches!(
                    tf.kind,
                    crate::meta::summarize::TransformKind::Exp
                ) {
                    Some(1.0)
                } else {
                    Some(0.0)
                };
                transform = Some(tf);
            } else if let Some(v) = opt_paren(opt, "subgroup", 4) {
                subgroup_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "cumulative", 3) {
                cumulative_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "sort", 4) {
                sort_var = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "plot", 4) {
                plot_specs.push(v.trim().to_string());
            } else if opt_flag(opt, "leaveoneout", 5) || opt_flag(opt, "loo", 3) {
                leaveoneout = true;
            } else if let Some(v) = opt_paren(opt, "crop", 4) {
                let nums: Vec<f64> = v
                    .split_whitespace()
                    .filter_map(|s| s.parse::<f64>().ok())
                    .collect();
                if nums.len() >= 2 {
                    crop_lo = Some(nums[0]);
                    crop_hi = Some(nums[1]);
                }
            } else if opt_flag(opt, "nonullrefline", 9) {
                null_line = None;
            } else if opt_flag(opt, "esrefline", 6) {
                es_line = Some(f64::NAN); // fill with theta below
            } else if opt_flag(opt, "predinterval", 7) {
                pred_lvl = Some(level);
            } else if let Some(v) = opt_paren(opt, "predinterval", 7) {
                pred_lvl = Some(v.trim().parse().unwrap_or(level));
            } else if opt_flag(opt, "credinterval", 7) {
                cred_lvl = Some(80.0);
            } else if let Some(v) = opt_paren(opt, "credinterval", 7) {
                cred_lvl = Some(v.trim().parse().unwrap_or(80.0));
            } else if let Some(v) = opt_paren(opt, "title", 5) {
                title = strip_quotes(v.trim()).to_string();
            } else if let Some(v) = opt_paren(opt, "robias", 3) {
                let (rv, _) = split_comma(&v);
                if let Ok(expanded) = expand_varlist_wildcards(ds, &rv) {
                    for (ri, rname) in expanded.into_iter().enumerate() {
                        rob_labels.push(format!("D{}", ri + 1));
                        rob_vars.push(rname);
                    }
                }
            }
        }

        if let Some(ref sgvar_raw) = subgroup_var {
            let sgvars = split_names(sgvar_raw.trim());
            for gv in &sgvars {
                let _ = ds
                    .column_index(gv)
                    .map_err(|_| rc_err(111, format!("variable {gv} not found")))?;
            }
            let keep: Vec<usize> = (0..rows.len())
                .filter(|&li| sgvars.iter().all(|gv| !is_group_cell_missing(ds, gv, rows[li])))
                .collect();
            rows = keep.iter().map(|&li| rows[li]).collect();
            es = keep.iter().map(|&li| es[li]).collect();
            se = keep.iter().map(|&li| se[li]).collect();
            labels = keep.iter().map(|&li| labels[li].clone()).collect();
        } else if let Some(ref cvar_raw) = cumulative_var {
            let (cv_main, cv_opts) = split_comma(cvar_raw);
            let cvar = cv_main.trim();
            let order_col = read_num_col(ds, cvar)?;
            let by_var = split_option_tokens(cv_opts)
                .iter()
                .find_map(|o| opt_paren(o, "by", 2))
                .map(|s| s.trim().to_string());
            if let Some(ref gv) = by_var {
                let _ = ds
                    .column_index(gv)
                    .map_err(|_| rc_err(111, format!("variable {gv} not found")))?;
            }
            let keep: Vec<usize> = (0..rows.len())
                .filter(|&li| {
                    order_col[rows[li]].is_finite()
                        && by_var
                            .as_deref()
                            .is_none_or(|gv| !is_group_cell_missing(ds, gv, rows[li]))
                })
                .collect();
            rows = keep.iter().map(|&li| rows[li]).collect();
            es = keep.iter().map(|&li| es[li]).collect();
            se = keep.iter().map(|&li| se[li]).collect();
            labels = keep.iter().map(|&li| labels[li].clone()).collect();
        }
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let popts = PoolOptions {
            model,
            method,
            level,
            khartung: kh,
            kh_truncated: trunc,
            tdist,
            tau2_fixed,
            i2_fixed,
            predinterval_level: pred_lvl,
            credinterval_level: cred_lvl,
            binary_2x2: read_binary_2x2(ds, &ms, &rows),
            estype: ms.estype.clone(),
            icma_weights: read_icma_weights(ds, &ms, &rows),
            is_psycorr: ms.is_psycorr,
            ..Default::default()
        };
        let pool = pool_studies(&es, &se, &popts)?;
        let ns_opt = read_meta_ns_opt(ds, &ms, &rows);
        let n_mode = transform
            .as_ref()
            .map(|t| t.invftukey_n_mode.as_str())
            .unwrap_or("harmonic");
        let n_pool = ns_opt
            .as_ref()
            .map(|ns| inv_ftukey_n(ns, n_mode, pool.se))
            .unwrap_or(100.0);
        let is_invft = matches!(transform.as_ref().map(|t| t.kind), Some(TransformKind::InvFtukey));
        let tx = |x: f64| -> f64 {
            if let Some(ref tf) = transform {
                tf.apply(x, n_pool)
            } else {
                x
            }
        };
        let tx_ci = |lo: f64, hi: f64| -> (f64, f64) {
            if let Some(ref tf) = transform {
                tf.apply_ci(lo, hi, n_pool)
            } else {
                (lo, hi)
            }
        };
        let tx_study = |x: f64, n_i: f64| -> f64 {
            if is_invft {
                inv_ftukey_study(x, n_i)
            } else {
                tx(x)
            }
        };
        let tx_ci_study = |lo: f64, hi: f64, n_i: f64| -> (f64, f64) {
            if is_invft {
                let a = inv_ftukey_study(lo, n_i);
                let b = inv_ftukey_study(hi, n_i);
                if a.is_finite() && b.is_finite() && a > b { (b, a) } else { (a, b) }
            } else {
                tx_ci(lo, hi)
            }
        };
        if es_line.map(|v| v.is_nan()).unwrap_or(false) {
            es_line = Some(tx(pool.theta));
        }
        let log_scale = transform
            .as_ref()
            .map(|t| matches!(t.kind, crate::meta::summarize::TransformKind::Exp))
            .unwrap_or(false);
        let z = z_crit(level);

        let rob_color_for = |val: &str| -> String {
            let l = val.trim().to_ascii_lowercase();
            if l.contains("low") || l == "1" {
                "#2b8a3e".to_string()
            } else if l.contains("high") || l == "3" {
                "#c92a2a".to_string()
            } else if l.contains("some") || l.contains("mod") || l == "2" {
                "#e67700".to_string()
            } else {
                "#868e96".to_string()
            }
        };
        let rob_cols_data: Vec<Vec<String>> = rob_vars
            .iter()
            .map(|rv| {
                read_str_col(ds, rv).unwrap_or_else(|_| vec!["".to_string(); ds.row_count()])
            })
            .collect();

        let extra_names: Vec<String> = split_names(&col_str)
            .into_iter()
            .filter(|n| !n.starts_with('_') && ds.variable_index(n).is_some())
            .collect();

        let mut frows = Vec::new();
        if leaveoneout {
            for i in 0..pool.k {
                let sub_idxs: Vec<usize> = (0..pool.k).filter(|&j| j != i).collect();
                let y_sub: Vec<f64> = sub_idxs.iter().map(|&j| es[j]).collect();
                let s_sub: Vec<f64> = sub_idxs.iter().map(|&j| se[j]).collect();
                let sub_opts = subset_pool_options(&popts, &sub_idxs);
                if let Ok(pr) = pool_studies(&y_sub, &s_sub, &sub_opts) {
                    let (ci_lo, ci_hi) = tx_ci(pr.ci_lb, pr.ci_ub);
                    frows.push(ForestRow {
                        label: format!("Omitting {}", labels[i]),
                        es: tx(pr.theta),
                        ci_lo,
                        ci_hi,
                        weight_pct: f64::NAN,
                        is_header: false,
                        is_summary: false,
                        is_overall: false,
                        is_spacer: false,
                        p_text: String::new(),
                        extra_cols: Vec::new(),
                        rob_colors: Vec::new(),
                        group_es_line: None,
                    });
                }
            }
        } else if let Some(ref cvar_raw) = cumulative_var {
            let (cv_main, cv_opts) = split_comma(cvar_raw);
            let cvar = cv_main.trim();
            let cv_toks = split_option_tokens(cv_opts);
            let descending = cv_toks
                .iter()
                .any(|o| o.to_ascii_lowercase().starts_with("desc"));
            let by_var = cv_toks
                .iter()
                .find_map(|o| parse_paren_option(o, &["by"]))
                .map(|s| s.trim().to_string());
            let order_col = read_num_col(ds, cvar)?;
            if let Some(ref gvar) = by_var {
                let (vals, lbls) = read_group_labels(ds, gvar)?;
                let mut groups: BTreeMap<String, (String, Vec<usize>)> = BTreeMap::new();
                for (li, &ri) in rows.iter().enumerate() {
                    if is_group_cell_missing(ds, gvar, ri) || !order_col[ri].is_finite() {
                        continue;
                    }
                    groups
                        .entry(vals[ri].clone())
                        .or_insert_with(|| (lbls[ri].clone(), Vec::new()))
                        .1
                        .push(li);
                }
                for (_gk, (glbl, mut idxs)) in groups {
                    frows.push(ForestRow {
                        label: glbl.clone(),
                        es: f64::NAN,
                        ci_lo: f64::NAN,
                        ci_hi: f64::NAN,
                        weight_pct: f64::NAN,
                        is_header: true,
                        is_summary: false,
                        is_overall: false,
                        is_spacer: false,
                        p_text: String::new(),
                        extra_cols: Vec::new(),
                        rob_colors: Vec::new(),
                        group_es_line: None,
                    });
                    idxs.sort_by(|&a, &b| {
                        let cmp = order_col[rows[a]].total_cmp(&order_col[rows[b]]);
                        if descending { cmp.reverse() } else { cmp }
                    });
                    let mut yc = Vec::new();
                    let mut sc = Vec::new();
                    let mut sub_idxs = Vec::new();
                    for idx in idxs {
                        yc.push(es[idx]);
                        sc.push(se[idx]);
                        sub_idxs.push(idx);
                        let sub_opts = subset_pool_options(&popts, &sub_idxs);
                        if let Ok(pr) = pool_studies(&yc, &sc, &sub_opts) {
                            let (ci_lo, ci_hi) = tx_ci(pr.ci_lb, pr.ci_ub);
                            frows.push(ForestRow {
                                label: labels[idx].clone(),
                                es: tx(pr.theta),
                                ci_lo,
                                ci_hi,
                                weight_pct: f64::NAN,
                                is_header: false,
                                is_summary: false,
                                is_overall: false,
                                is_spacer: false,
                                p_text: String::new(),
                                extra_cols: Vec::new(),
                                rob_colors: Vec::new(),
                                group_es_line: None,
                            });
                        }
                    }
                }
            } else {
                let mut order: Vec<usize> = (0..pool.k)
                    .filter(|&li| order_col[rows[li]].is_finite())
                    .collect();
                order.sort_by(|&a, &b| {
                    let cmp = order_col[rows[a]].total_cmp(&order_col[rows[b]]);
                    if descending { cmp.reverse() } else { cmp }
                });
                let mut yc = Vec::new();
                let mut sc = Vec::new();
                let mut sub_idxs = Vec::new();
                for &idx in &order {
                    yc.push(es[idx]);
                    sc.push(se[idx]);
                    sub_idxs.push(idx);
                    let sub_opts = subset_pool_options(&popts, &sub_idxs);
                    if let Ok(pr) = pool_studies(&yc, &sc, &sub_opts) {
                        let (ci_lo, ci_hi) = tx_ci(pr.ci_lb, pr.ci_ub);
                        frows.push(ForestRow {
                            label: labels[idx].clone(),
                            es: tx(pr.theta),
                            ci_lo,
                            ci_hi,
                            weight_pct: f64::NAN,
                            is_header: false,
                            is_summary: false,
                            is_overall: false,
                            is_spacer: false,
                            p_text: String::new(),
                            extra_cols: Vec::new(),
                            rob_colors: Vec::new(),
                            group_es_line: None,
                        });
                    }
                }
            }
        } else if let Some(ref sgvar_raw) = subgroup_var {
            let sgvars = split_names(sgvar_raw.trim());
            for sgvar in &sgvars {
                let (vals, lbls) = read_group_labels(ds, sgvar)?;
                let mut groups: BTreeMap<String, (String, Vec<usize>)> = BTreeMap::new();
                for (li, &ri) in rows.iter().enumerate() {
                    if is_group_cell_missing(ds, sgvar, ri) {
                        continue;
                    }
                    groups
                        .entry(vals[ri].clone())
                        .or_insert_with(|| (lbls[ri].clone(), Vec::new()))
                        .1
                        .push(li);
                }
                for (_gk, (glbl, idxs)) in &groups {
                    frows.push(ForestRow {
                        label: glbl.clone(),
                        es: f64::NAN,
                        ci_lo: f64::NAN,
                        ci_hi: f64::NAN,
                        weight_pct: f64::NAN,
                        is_header: true,
                        is_summary: false,
                        is_overall: false,
                        is_spacer: false,
                        p_text: String::new(),
                        extra_cols: Vec::new(),
                        rob_colors: Vec::new(),
                        group_es_line: None,
                    });
                    let ys: Vec<f64> = idxs.iter().map(|&i| es[i]).collect();
                    let ss: Vec<f64> = idxs.iter().map(|&i| se[i]).collect();
                    let sub_opts = subset_pool_options(&popts, idxs);
                    if sgvars.len() == 1 {
                        for &i in idxs {
                            let n_i = ns_opt.as_ref().map(|ns| ns[i]).unwrap_or(100.0);
                            let (ci_lo, ci_hi) = tx_ci_study(es[i] - z * se[i], es[i] + z * se[i], n_i);
                            frows.push(ForestRow {
                                label: labels[i].clone(),
                                es: tx_study(es[i], n_i),
                                ci_lo,
                                ci_hi,
                                weight_pct: pool.pct_weights[i],
                                is_header: false,
                                is_summary: false,
                                is_overall: false,
                                is_spacer: false,
                                p_text: String::new(),
                                extra_cols: Vec::new(),
                                rob_colors: Vec::new(),
                                group_es_line: None,
                            });
                        }
                    }
                    if let Ok(pr) = pool_studies(&ys, &ss, &sub_opts) {
                        let (ci_lo, ci_hi) = tx_ci(pr.ci_lb, pr.ci_ub);
                        frows.push(ForestRow {
                            label: format!("theta ({glbl})"),
                            es: tx(pr.theta),
                            ci_lo,
                            ci_hi,
                            weight_pct: f64::NAN,
                            is_header: false,
                            is_summary: true,
                            is_overall: false,
                            is_spacer: false,
                            p_text: String::new(),
                            extra_cols: Vec::new(),
                            rob_colors: Vec::new(),
                            group_es_line: None,
                        });
                    }
                }
            }
        } else {
            let mut order: Vec<usize> = (0..pool.k).collect();
            if let Some(ref sv_raw) = sort_var {
                let (sv_main, sv_opts) = split_comma(sv_raw);
                let sv_desc = sv_opts.to_ascii_lowercase().contains("desc");
                let sv_name = sv_main.trim();
                let col_opt = match sv_name {
                    "se" | "_meta_se" => Some(se.clone()),
                    "es" | "_meta_es" => Some(es.clone()),
                    "_meta_weight" => Some(pool.pct_weights.clone()),
                    other => {
                        let c = read_num_col(ds, other)?;
                        Some(rows.iter().map(|&r| c[r]).collect())
                    }
                };
                if let Some(scol) = col_opt {
                    order.sort_by(|&a, &b| {
                        let cmp = scol[a].total_cmp(&scol[b]);
                        if sv_desc { cmp.reverse() } else { cmp }
                    });
                }
            }
            for &i in &order {
                let extra_cols: Vec<String> = extra_names
                    .iter()
                    .map(|nm| match ds.variable_index(nm).map(|ci| &ds.rows[rows[i]][ci]) {
                        Some(Cell::Number(v)) => fmt_extra_num(*v),
                        Some(Cell::String(s)) => s.clone(),
                        _ => String::new(),
                    })
                    .collect();
                let rob_colors: Vec<String> = rob_cols_data
                    .iter()
                    .map(|col| rob_color_for(&col[rows[i]]))
                    .collect();
                let n_i = ns_opt.as_ref().map(|ns| ns[i]).unwrap_or(100.0);
                let (ci_lo, ci_hi) = tx_ci_study(es[i] - z * se[i], es[i] + z * se[i], n_i);
                frows.push(ForestRow {
                    label: labels[i].clone(),
                    es: tx_study(es[i], n_i),
                    ci_lo,
                    ci_hi,
                    weight_pct: pool.pct_weights[i],
                    is_header: false,
                    is_summary: false,
                    is_overall: false,
                    is_spacer: false,
                    p_text: String::new(),
                    extra_cols,
                    rob_colors,
                    group_es_line: None,
                });
            }
        }

        if !leaveoneout {
            let (ci_lo, ci_hi) = tx_ci(pool.ci_lb, pool.ci_ub);
            frows.push(ForestRow {
                label: "Overall".to_string(),
                es: tx(pool.theta),
                ci_lo,
                ci_hi,
                weight_pct: 100.0,
                is_header: false,
                is_summary: true,
                is_overall: true,
                is_spacer: false,
                p_text: String::new(),
                extra_cols: Vec::new(),
                rob_colors: Vec::new(),
                group_es_line: None,
            });
        }

        let (pred_lo, pred_hi) = match (pool.pi_lb, pool.pi_ub) {
            (Some(lo), Some(hi)) => {
                let (a, b) = tx_ci(lo, hi);
                (Some(a), Some(b))
            }
            _ => (None, None),
        };
        let (cred_lo, cred_hi) = match (pool.credi_lb, pool.credi_ub) {
            (Some(lo), Some(hi)) => {
                let (a, b) = tx_ci(lo, hi);
                (Some(a), Some(b))
            }
            _ => (None, None),
        };
        let spec = ForestPlotSpec {
            title: title.clone(),
            subtitle: model_subtitle(model, method.label()),
            es_label: transform
                .as_ref()
                .map(|t| t.label.clone())
                .unwrap_or_else(|| ms.eslabel.clone()),
            ci_label: format!("with {}% CI", fmt_level(level)),
            col_headers: extra_names,
            rows: frows,
            null_line,
            es_line,
            log_scale,
            crop_lo,
            crop_hi,
            pred_lo,
            pred_hi,
            cred_lo,
            cred_hi,
            note: pool_note(&pool, model),
            has_rob: !rob_vars.is_empty(),
            rob_labels,
        };
        let svg = if !plot_specs.is_empty() {
            let mut panels: Vec<(String, ForestPlotSpec)> = Vec::with_capacity(plot_specs.len());
            for (pi, ps) in plot_specs.iter().enumerate() {
                let (pvars_str, popts_str) = split_comma(ps);
                let pvars = split_names(pvars_str.trim());
                if pvars.len() < 3 {
                    return Err(rc_err(
                        198,
                        format!("plot() requires esvar cilvar ciuvar, got: {pvars_str}"),
                    ));
                }
                let p_es = read_num_col(ds, &pvars[0])?;
                let p_cil = read_num_col(ds, &pvars[1])?;
                let p_ciu = read_num_col(ds, &pvars[2])?;
                let mut p_title = if title.is_empty() {
                    format!("Panel {}", pi + 1)
                } else {
                    format!("{} ({})", title, pvars[0])
                };
                let mut p_xtitle = pvars[0].clone();
                let mut p_overall: Option<(f64, f64, f64)> = None;
                let mut p_xline: Option<f64> = None;
                for tok in split_option_tokens(popts_str) {
                    if let Some(ov) = opt_paren(&tok, "overall", 4) {
                        let nums: Vec<f64> = ov
                            .split_whitespace()
                            .filter_map(|s| s.parse::<f64>().ok())
                            .collect();
                        if nums.len() >= 3 {
                            p_overall = Some((nums[0], nums[1], nums[2]));
                        }
                    } else if let Some(tv) = opt_paren(&tok, "title", 5) {
                        p_title = strip_quotes(tv.trim()).to_string();
                    } else if let Some(xt) = opt_paren(&tok, "xtitle", 4) {
                        p_xtitle = strip_quotes(xt.trim()).to_string();
                    } else if let Some(xl) = opt_paren(&tok, "xline", 5) {
                        let (xv, _) = split_comma(&xl);
                        if let Ok(v) = xv.trim().parse::<f64>() {
                            p_xline = Some(v);
                        }
                    }
                }
                let mut p_rows: Vec<ForestRow> = Vec::with_capacity(rows.len() + 1);
                for (li, &ri) in rows.iter().enumerate() {
                    p_rows.push(ForestRow {
                        label: labels[li].clone(),
                        es: p_es[ri],
                        ci_lo: p_cil[ri],
                        ci_hi: p_ciu[ri],
                        weight_pct: f64::NAN,
                        is_header: false,
                        is_summary: false,
                        is_overall: false,
                        is_spacer: false,
                        p_text: String::new(),
                        extra_cols: Vec::new(),
                        rob_colors: Vec::new(),
                        group_es_line: None,
                    });
                }
                if let Some((ov_es, ov_lo, ov_hi)) = p_overall {
                    p_rows.push(ForestRow {
                        label: "Overall".to_string(),
                        es: ov_es,
                        ci_lo: ov_lo,
                        ci_hi: ov_hi,
                        weight_pct: f64::NAN,
                        is_header: false,
                        is_summary: true,
                        is_overall: true,
                        is_spacer: false,
                        p_text: String::new(),
                        extra_cols: Vec::new(),
                        rob_colors: Vec::new(),
                        group_es_line: None,
                    });
                }
                let pspec = ForestPlotSpec {
                    title: p_title.clone(),
                    subtitle: String::new(),
                    es_label: p_xtitle,
                    ci_label: format!("with {}% CI", fmt_level(level)),
                    col_headers: Vec::new(),
                    rows: p_rows,
                    null_line: None,
                    es_line: p_xline,
                    log_scale: false,
                    crop_lo,
                    crop_hi,
                    pred_lo: None,
                    pred_hi: None,
                    cred_lo: None,
                    cred_hi: None,
                    note: String::new(),
                    has_rob: false,
                    rob_labels: Vec::new(),
                };
                panels.push((p_title, pspec));
            }
            render_bivariate_forest_svg(&panels)
        } else {
            render_forest_svg(&spec)
        };
        self.save_svg_opts(svg, &opts, quiet)?;

        if !quiet {
            let (ov_lo, ov_hi) = tx_ci(pool.ci_lb, pool.ci_ub);
            println!(
                "  Effect-size label: {}   Overall theta = {:.4} [{:.4}, {:.4}]",
                spec.es_label,
                tx(pool.theta),
                ov_lo,
                ov_hi
            );
        }
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(pool.k as f64));
        self.r_results.insert("theta".to_string(), Cell::Number(pool.theta));
        self.r_results.insert("ci_lb".to_string(), Cell::Number(pool.ci_lb));
        self.r_results.insert("ci_ub".to_string(), Cell::Number(pool.ci_ub));
        self.r_results.insert("tau2".to_string(), Cell::Number(pool.tau2));
        self.r_results.insert("I2".to_string(), Cell::Number(pool.i2));
        self.r_results.insert("H2".to_string(), Cell::Number(pool.h2));
        Ok(())
    }

    fn exec_meta_funnelplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let (def_model, def_method) = if ms.is_psycorr {
            (ms.model, ms.method)
        } else {
            (MetaModel::Common, MetaMethod::InvVariance)
        };
        let (model, method, tau2_fixed, i2_fixed) =
            parse_model_method_opts(&opts, def_model, def_method, ms.is_psycorr)?;
        let level = parse_level_opt(&opts, ms.level)?;
        let (mut rows, mut es, mut se, _) = self.meta_valid_rows(&ms, &qualifiers)?;
        let mut metric = "se".to_string();
        let mut contours: Vec<f64> = Vec::new();
        let mut contour_side = String::new();
        let mut by_var: Option<String> = None;
        let mut title = "Funnel plot".to_string();
        for opt in &opts {
            if let Some(v) = opt_paren(opt, "metric", 3) {
                metric = v.trim().to_ascii_lowercase();
            } else if let Some(v) = opt_paren(opt, "contours", 7) {
                let (cnums, csub) = split_comma(&v);
                contours = cnums
                    .split(|ch: char| ch.is_whitespace() || ch == ',')
                    .filter(|s| !s.is_empty())
                    .filter_map(|s| s.parse::<f64>().ok())
                    .collect();
                let csub_l = csub.to_ascii_lowercase();
                if csub_l.contains("upper") {
                    contour_side = "upper".to_string();
                } else if csub_l.contains("lower") {
                    contour_side = "lower".to_string();
                }
            } else if let Some(v) = opt_paren(opt, "by", 2) {
                let (bv, _) = split_comma(&v);
                let bt = bv.trim();
                if !bt.is_empty() {
                    by_var = Some(bt.to_string());
                }
            } else if let Some(v) = opt_paren(opt, "title", 5) {
                title = strip_quotes(v.trim()).to_string();
            }
        }
        if let Some(ref gvar) = by_var {
            let _ = ds
                .column_index(gvar)
                .map_err(|_| rc_err(111, format!("variable {gvar} not found")))?;
            let keep: Vec<usize> = (0..rows.len())
                .filter(|&li| !is_group_cell_missing(ds, gvar, rows[li]))
                .collect();
            rows = keep.iter().map(|&li| rows[li]).collect();
            es = keep.iter().map(|&li| es[li]).collect();
            se = keep.iter().map(|&li| se[li]).collect();
        }
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let pool = pool_studies(
            &es,
            &se,
            &PoolOptions {
                model,
                method,
                level,
                tau2_fixed,
                i2_fixed,
                binary_2x2: read_binary_2x2(ds, &ms, &rows),
                estype: ms.estype.clone(),
                icma_weights: read_icma_weights(ds, &ms, &rows),
                is_psycorr: ms.is_psycorr,
                ..Default::default()
            },
        )?;
        let ys: Vec<f64> = match metric.as_str() {
            "invse" => se.iter().map(|s| 1.0 / s).collect(),
            "var" => se.iter().map(|s| s * s).collect(),
            "invvar" => se.iter().map(|s| 1.0 / (s * s)).collect(),
            "n" => {
                if let Some(ref nv) = ms.nvar {
                    let nc = read_num_col(ds, nv)?;
                    rows.iter().map(|&i| nc[i]).collect()
                } else {
                    se.iter().map(|s| 1.0 / (s * s)).collect()
                }
            }
            "invn" => {
                if let Some(ref nv) = ms.nvar {
                    let nc = read_num_col(ds, nv)?;
                    rows.iter().map(|&i| 1.0 / nc[i].max(1.0)).collect()
                } else {
                    se.iter().map(|s| s * s).collect()
                }
            }
            _ => se.clone(),
        };
        let y_label = match metric.as_str() {
            "invse" => "1 / Standard error",
            "var" => "Variance",
            "invvar" => "1 / Variance",
            "n" => "Sample size",
            "invn" => "1 / Sample size",
            _ => "Standard error",
        }
        .to_string();
        let base_popts = PoolOptions {
            model,
            method,
            level,
            tau2_fixed,
            i2_fixed,
            binary_2x2: read_binary_2x2(ds, &ms, &rows),
            estype: ms.estype.clone(),
            icma_weights: read_icma_weights(ds, &ms, &rows),
            is_psycorr: ms.is_psycorr,
            ..Default::default()
        };
        let svg = if let Some(ref gvar) = by_var {
            let (vals, lbls) = read_group_labels(ds, gvar)?;
            let mut groups: BTreeMap<String, (String, Vec<usize>)> = BTreeMap::new();
            for (li, &ri) in rows.iter().enumerate() {
                if is_group_cell_missing(ds, gvar, ri) {
                    continue;
                }
                groups
                    .entry(vals[ri].clone())
                    .or_insert_with(|| (lbls[ri].clone(), Vec::new()))
                    .1
                    .push(li);
            }
            let mut panels = Vec::new();
            for (_gk, (glbl, idxs)) in groups {
                let g_es: Vec<f64> = idxs.iter().map(|&i| es[i]).collect();
                let g_se: Vec<f64> = idxs.iter().map(|&i| se[i]).collect();
                let g_ys: Vec<f64> = idxs.iter().map(|&i| ys[i]).collect();
                let g_opts = subset_pool_options(&base_popts, &idxs);
                let g_theta = pool_studies(&g_es, &g_se, &g_opts)
                    .map(|pr| pr.theta)
                    .unwrap_or(pool.theta);
                panels.push((
                    glbl,
                    FunnelPlotSpec {
                        title: title.clone(),
                        x_label: ms.eslabel.clone(),
                        y_label: y_label.clone(),
                        xs: g_es,
                        ys: g_ys,
                        theta: g_theta,
                        metric: metric.clone(),
                        levels: vec![level],
                        contours: contours.clone(),
                        contour_side: contour_side.clone(),
                        imputed_xs: Vec::new(),
                        imputed_ys: Vec::new(),
                    },
                ));
            }
            render_funnel_faceted_svg(&title, &ms.eslabel, &y_label, &panels)
        } else {
            render_funnel_svg(&FunnelPlotSpec {
                title,
                x_label: ms.eslabel.clone(),
                y_label,
                xs: es,
                ys,
                theta: pool.theta,
                metric: metric.clone(),
                levels: vec![level],
                contours,
                contour_side,
                imputed_xs: Vec::new(),
                imputed_ys: Vec::new(),
            })
        };
        self.save_svg_opts(svg, &opts, quiet)?;
        self.r_results.clear();
        self.r_results.insert("theta".to_string(), Cell::Number(pool.theta));
        self.r_results.insert("model".to_string(), Cell::String(model.as_str().to_string()));
        self.r_results.insert("method".to_string(), Cell::String(method.as_str().to_string()));
        self.r_results.insert("metric".to_string(), Cell::String(metric));
        if !quiet {
            println!("(funnel plot rendered; theta = {:.4})", pool.theta);
        }
        Ok(())
    }

    fn exec_meta_galbraithplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let (def_model, def_method) = if ms.is_psycorr {
            (ms.model, ms.method)
        } else {
            (MetaModel::Common, MetaMethod::InvVariance)
        };
        let (model, method, tau2_fixed, i2_fixed) =
            parse_model_method_opts(&opts, def_model, def_method, ms.is_psycorr)?;
        let level = parse_level_opt(&opts, ms.level)?;
        let (rows, es, se, _) = self.meta_valid_rows(&ms, &qualifiers)?;
        let pool = pool_studies(
            &es,
            &se,
            &PoolOptions {
                model,
                method,
                level,
                tau2_fixed,
                i2_fixed,
                binary_2x2: read_binary_2x2(ds, &ms, &rows),
                estype: ms.estype.clone(),
                icma_weights: read_icma_weights(ds, &ms, &rows),
                is_psycorr: ms.is_psycorr,
                ..Default::default()
            },
        )?;
        let xs: Vec<f64> = se
            .iter()
            .map(|s| 1.0 / (s * s + pool.tau2).sqrt())
            .collect();
        let ys: Vec<f64> = es
            .iter()
            .zip(se.iter())
            .map(|(y, s)| y / (s * s + pool.tau2).sqrt())
            .collect();
        let z = z_crit(level);
        let lines = vec![
            (0.0, pool.theta, "#b22222", ""),
            (z, pool.theta, "#666666", "4,3"),
            (-z, pool.theta, "#666666", "4,3"),
        ];
        let svg = render_scatter_line_svg(
            "Galbraith plot",
            "Precision (1 / sqrt(se^2 + tau^2))",
            "Standardized effect size",
            &xs,
            &ys,
            None,
            &lines,
            None,
            false,
        );
        self.save_svg_opts(svg, &opts, quiet)?;
        self.r_results.clear();
        self.r_results.insert("theta".to_string(), Cell::Number(pool.theta));
        self.r_results.insert("model".to_string(), Cell::String(model.as_str().to_string()));
        self.r_results.insert("method".to_string(), Cell::String(method.as_str().to_string()));
        if !quiet {
            println!("(Galbraith plot rendered; theta = {:.4})", pool.theta);
        }
        Ok(())
    }

    fn exec_meta_labbeplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let ms = MetaSettings::from_dataset(ds)?;
        let (model, method, tau2_fixed, i2_fixed) =
            parse_model_method_opts(&opts, ms.model, ms.method, ms.is_psycorr)?;
        let esize_override = opts
            .iter()
            .find_map(|o| parse_paren_option(o, &["esize", "esi"]))
            .map(|s| s.trim().to_ascii_lowercase());
        let es_kind = match esize_override.as_deref() {
            Some("lnoratio") | Some("lnor") | Some("or") => "lnoratio",
            Some("lnrratio") | Some("lnrr") | Some("rr") => "lnrratio",
            Some("rdiff") | Some("rd") => "rdiff",
            Some(other) => return Err(rc_err(198, format!("invalid esize({other}) for meta labbeplot"))),
            None => ms.estype.as_str(),
        };
        let (rows, es, se, _) = self.meta_valid_rows(&ms, &qualifiers)?;
        let Some((a, b, c, d)) = read_binary_2x2(ds, &ms, &rows) else {
            return Err(rc_err(198, "meta labbeplot requires binary 2x2 data"));
        };
        let mut xs = Vec::with_capacity(rows.len());
        let mut ys = Vec::with_capacity(rows.len());
        let mut sz = Vec::with_capacity(rows.len());
        for i in 0..rows.len() {
            let n1 = a[i] + b[i];
            let n2 = c[i] + d[i];
            ys.push(if n1 > 0.0 { a[i] / n1 } else { 0.0 });
            xs.push(if n2 > 0.0 { c[i] / n2 } else { 0.0 });
            sz.push(n1 + n2);
        }
        let (es_use, se_use, a_use, b_use, c_use, d_use) = if es_kind != ms.estype {
            let mut e_u = Vec::with_capacity(rows.len());
            let mut s_u = Vec::with_capacity(rows.len());
            let mut au = Vec::with_capacity(rows.len());
            let mut bu = Vec::with_capacity(rows.len());
            let mut cu = Vec::with_capacity(rows.len());
            let mut du = Vec::with_capacity(rows.len());
            for i in 0..rows.len() {
                let (ai, bi, ci, di) = (a[i], b[i], c[i], d[i]);
                let (ev, sv) = match es_kind {
                    "lnoratio" => {
                        let (aa, bb, cc, dd) = if ai == 0.0 || bi == 0.0 || ci == 0.0 || di == 0.0 {
                            (ai + 0.5, bi + 0.5, ci + 0.5, di + 0.5)
                        } else {
                            (ai, bi, ci, di)
                        };
                        (((aa * dd) / (bb * cc)).ln(), (1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd).sqrt())
                    }
                    "lnrratio" => {
                        let (aa, bb, cc, dd) = if ai == 0.0 || bi == 0.0 || ci == 0.0 || di == 0.0 {
                            (ai + 0.5, bi + 0.5, ci + 0.5, di + 0.5)
                        } else {
                            (ai, bi, ci, di)
                        };
                        let n1 = aa + bb;
                        let n2 = cc + dd;
                        (((aa / n1) / (cc / n2)).ln(), (1.0 / aa - 1.0 / n1 + 1.0 / cc - 1.0 / n2).sqrt())
                    }
                    "rdiff" => {
                        let n1 = ai + bi;
                        let n2 = ci + di;
                        if n1 <= 0.0 || n2 <= 0.0 {
                            (f64::NAN, f64::NAN)
                        } else {
                            let p1 = ai / n1;
                            let p2 = ci / n2;
                            (p1 - p2, (p1 * (1.0 - p1) / n1 + p2 * (1.0 - p2) / n2).max(1e-18).sqrt())
                        }
                    }
                    _ => (es[i], se[i]),
                };
                if ev.is_finite() && sv.is_finite() && sv > 0.0 {
                    e_u.push(ev);
                    s_u.push(sv);
                    au.push(ai);
                    bu.push(bi);
                    cu.push(ci);
                    du.push(di);
                }
            }
            (e_u, s_u, au, bu, cu, du)
        } else {
            (es, se, a, b, c, d)
        };
        if es_use.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let pool = pool_studies(
            &es_use,
            &se_use,
            &PoolOptions {
                model,
                method,
                level: ms.level,
                tau2_fixed,
                i2_fixed,
                binary_2x2: Some((a_use, b_use, c_use, d_use)),
                estype: es_kind.to_string(),
                ..Default::default()
            },
        )?;
        let mut curve = Vec::with_capacity(101);
        for s in 0..=100 {
            let pc = 0.005 + 0.99 * (s as f64) / 100.0;
            let pt = match es_kind {
                "lnrratio" => (pool.theta.exp() * pc).clamp(0.0, 1.0),
                "rdiff" => (pc + pool.theta).clamp(0.0, 1.0),
                _ => {
                    let odds = pool.theta.exp() * (pc / (1.0 - pc));
                    (odds / (1.0 + odds)).clamp(0.0, 1.0)
                }
            };
            curve.push((pc, pt));
        }
        let xmin = xs.iter().copied().fold(f64::INFINITY, f64::min);
        let xmax = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let ymin = ys.iter().copied().fold(f64::INFINITY, f64::min);
        let ymax = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let svg = render_labbe_svg(
            "L'Abbe plot",
            "Control group event proportion",
            "Treatment group event proportion",
            &xs,
            &ys,
            &sz,
            &curve,
        );
        self.save_svg_opts(svg, &opts, quiet)?;
        self.r_results.clear();
        self.r_results.insert("theta".to_string(), Cell::Number(pool.theta));
        self.r_results.insert("xmin".to_string(), Cell::Number(xmin));
        self.r_results.insert("xmax".to_string(), Cell::Number(xmax));
        self.r_results.insert("ymin".to_string(), Cell::Number(ymin));
        self.r_results.insert("ymax".to_string(), Cell::Number(ymax));
        if !quiet {
            println!("(L'Abbe plot rendered; theta = {:.4})", pool.theta);
        }
        Ok(())
    }

    pub(super) fn exec_estat_bubbleplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "meta regress") {
            return Err(rc_err(301, "estat bubbleplot requires prior meta regress"));
        }
        let reg = self
            .last_meta_reg
            .clone()
            .ok_or_else(|| rc_err(301, "estat bubbleplot requires prior meta regress"))?;
        let (_, opts_str) = split_comma(rest);
        let opts = split_option_tokens(opts_str);
        if reg.moderators.is_empty() {
            return Err(rc_err(198, "estat bubbleplot requires a continuous moderator"));
        }
        let mod_idx = 0usize;
        let xs: Vec<f64> = reg.x.iter().map(|r| r[mod_idx]).collect();
        let ys = reg.y.clone();
        let ws: Vec<f64> = reg
            .se_obs
            .iter()
            .map(|s| 1.0 / (s * s + reg.tau2))
            .collect();
        let xmin = xs.iter().copied().fold(f64::INFINITY, f64::min);
        let xmax = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let b0 = if !reg.noconstant {
            reg.b[reg.p - 1]
        } else {
            0.0
        };
        let b1 = reg.b[mod_idx];
        let z = if reg.use_t {
            t_inv_two_sided(1.0 - reg.level / 100.0, reg.df_r as f64)
        } else {
            z_crit(reg.level)
        };
        let mut band = Vec::new();
        for g in 0..=40 {
            let x = xmin + (xmax - xmin) * (g as f64) / 40.0;
            let yhat = b0 + b1 * x;
            let se_f = if !reg.noconstant {
                let c = reg.p - 1;
                (reg.vcov[c][c] + 2.0 * x * reg.vcov[c][mod_idx] + x * x * reg.vcov[mod_idx][mod_idx])
                    .max(0.0)
                    .sqrt()
            } else {
                (x * x * reg.vcov[mod_idx][mod_idx]).max(0.0).sqrt()
            };
            band.push((x, yhat - z * se_f, yhat + z * se_f));
        }
        let svg = render_scatter_line_svg(
            "Bubble plot",
            &reg.moderators[mod_idx],
            &reg.eslabel,
            &xs,
            &ys,
            Some(&ws),
            &[(b0, b1, "#b22222", "")],
            Some(&band),
            false,
        );
        self.save_svg_opts(svg, &opts, quiet)?;
        if !quiet {
            println!("(bubble plot rendered)");
        }
        Ok(())
    }

    // =========================================================================
    // meta meregress & meta multilevel
    // =========================================================================

    fn exec_meta_meregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Replay mode when called with no args or only options (starts with ',')
        if trimmed.is_empty() || trimmed.starts_with(',') {
            if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "meta meregress") {
                return Err(rc_err(301, "last estimates not found"));
            }
            let prev = self
                .last_meta_me
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let (_, opts_str) = split_comma(trimmed);
            let opts = split_option_tokens(opts_str);
            reject_unknown_opts(
                &opts,
                &[
                    ("variance", 3), ("stddeviations", 3), ("noheader", 6),
                    ("nofetable", 6), ("nogroup", 5), ("nolrtest", 5),
                ],
                &[
                    ("level", 2), ("cformat", 4), ("cfmt", 4), ("pformat", 4),
                    ("pfmt", 4), ("sformat", 4),
                ],
            )?;
            let mut variance = opts.iter().any(|o| opt_flag(o, "variance", 3));
            if opts.iter().any(|o| opt_flag(o, "stddeviations", 3)) {
                variance = false;
            }
            let noheader = opts.iter().any(|o| opt_flag(o, "noheader", 6));
            let nofetable = opts.iter().any(|o| opt_flag(o, "nofetable", 6));
            let level = parse_level_opt(&opts, self.level)?;
            let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");
            if !quiet {
                self.print_meta_me(&prev, variance, noheader, nofetable, level, &cfmt);
            }
            return Ok(());
        }

        // Split on `||` into fixed equation and random-effects equations
        let parts: Vec<&str> = trimmed.split("||").collect();
        let fixed_part = parts[0].trim();
        let mut re_parts: Vec<String> = Vec::new();
        let mut last_re_opts_str = String::new();
        let mut global_opts_str = String::new();
        if parts.len() == 1 {
            return Err(rc_err(198, "meta meregress requires at least one random-effects equation (|| level:)"));
        }
        for (idx, part) in parts[1..].iter().enumerate() {
            let p_trim = part.trim();
            if idx == parts.len() - 2 {
                let segs = split_top_level_commas(p_trim);
                re_parts.push(segs[0].to_string());
                if segs.len() >= 3 {
                    // Stata two-comma syntax: || study: x, covariance(unstructured), essevariable(se)
                    last_re_opts_str = segs[1].to_string();
                    global_opts_str = segs[2..].join(" ");
                } else if segs.len() == 2 {
                    // Single-comma syntax: || study: x, noconstant covariance(unstructured) essevariable(se)
                    let mut g_toks = Vec::new();
                    let mut r_toks = Vec::new();
                    for tok in split_option_tokens(segs[1]) {
                        let tclean = tok.trim().trim_end_matches(',').trim();
                        if tclean.is_empty() {
                            continue;
                        }
                        if opt_flag(tclean, "noconstant", 5)
                            || opt_paren(tclean, "covariance", 3).is_some()
                        {
                            r_toks.push(tclean.to_string());
                        } else {
                            g_toks.push(tclean.to_string());
                        }
                    }
                    last_re_opts_str = r_toks.join(" ");
                    global_opts_str = g_toks.join(" ");
                }
            } else {
                re_parts.push(p_trim.to_string());
            }
        }
        let (fixed_main, fixed_opts_str) = split_comma(fixed_part);
        let (fe_vars_str, mut qualifiers) = split_qualifiers(fixed_main)?;
        // Allow trailing [if]/[in] on the final `||` RE segment when fixed part has no qualifiers
        if qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            if let Some(last_rp) = re_parts.last_mut() {
                let (rmain, ropts) = split_comma(last_rp);
                let (rclean, rqual) = split_qualifiers(rmain)?;
                if rqual.condition.is_some() || rqual.in_range.is_some() {
                    qualifiers = rqual;
                    *last_rp = if ropts.is_empty() {
                        rclean.to_string()
                    } else {
                        format!("{rclean}, {ropts}")
                    };
                }
            }
        }
        let fe_tokens = split_names(&fe_vars_str);
        if fe_tokens.is_empty() {
            return Err(rc_err(198, "meta meregress requires a dependent variable"));
        }
        let depvar = fe_tokens[0].clone();
        let fe_indep = fe_tokens[1..].to_vec();

        let fixed_opts = split_option_tokens(fixed_opts_str);
        let mut all_opts = split_option_tokens(&global_opts_str);
        let noconstant_fe = fixed_opts.iter().any(|o| opt_flag(o, "noconstant", 5));
        all_opts.extend(fixed_opts);
        reject_unknown_opts(
            &all_opts,
            &[
                ("mle", 2), ("reml", 4), ("variance", 3), ("stddeviations", 3),
                ("noheader", 6), ("nofetable", 6), ("noconstant", 5), ("nolog", 5),
                ("log", 3), ("nogroup", 5), ("nolrtest", 5),
            ],
            &[
                ("essevariable", 4), ("esvarvariable", 5), ("level", 2),
                ("cformat", 4), ("cfmt", 4), ("pformat", 4), ("pfmt", 4), ("sformat", 4),
                ("iterate", 4), ("tolerance", 3), ("emiterate", 4), ("emtolerance", 5),
                ("from", 4), ("ltolerance", 5), ("nrtolerance", 5),
            ],
        )?;

        let mut reml = true;
        let mut variance = false;
        let mut noheader = false;
        let mut nofetable = false;
        let noconstant = noconstant_fe;
        let mut essevar = None;
        let mut esvarvar = None;
        let last_re_opts = split_option_tokens(&last_re_opts_str);
        reject_unknown_opts(&last_re_opts, &[("noconstant", 5)], &[("covariance", 3)])?;
        let last_cov_opt: Option<String> = last_re_opts
            .iter()
            .find_map(|o| opt_paren(o, "covariance", 3))
            .map(|s| s.trim().to_string());
        let last_re_nc = last_re_opts.iter().any(|o| opt_flag(o, "noconstant", 5));
        for opt in &all_opts {
            let opt_clean = opt.trim().trim_end_matches(',').trim();
            if opt_flag(opt_clean, "mle", 2) {
                reml = false;
            } else if opt_flag(opt_clean, "reml", 4) {
                reml = true;
            } else if opt_flag(opt_clean, "variance", 3) {
                variance = true;
            } else if opt_flag(opt_clean, "noheader", 6) {
                noheader = true;
            } else if opt_flag(opt_clean, "nofetable", 6) {
                nofetable = true;
            } else if let Some(v) = opt_paren(opt_clean, "essevariable", 4) {
                essevar = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt_clean, "esvarvariable", 5) {
                esvarvar = Some(v.trim().to_string());
            }
        }
        let level = parse_level_opt(&all_opts, self.level)?;
        let cfmt = parse_fmt_opt(&all_opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let y_all = read_num_col(ds, &depvar)?;
        let v_all = if let Some(ref sv) = essevar {
            read_num_col(ds, sv)?
                .into_iter()
                .map(|s| s * s)
                .collect::<Vec<_>>()
        } else if let Some(ref vv) = esvarvar {
            read_num_col(ds, vv)?
        } else {
            return Err(rc_err(
                198,
                "meta meregress requires essevariable() or esvarvariable()",
            ));
        };

        let mut rows = Vec::new();
        for i in 0..ds.row_count() {
            if mask[i] && y_all[i].is_finite() && v_all[i].is_finite() && v_all[i] > 0.0 {
                rows.push(i);
            }
        }
        // Pre-filter missing group IDs and random-slope covariates BEFORE expanding design/building clusters
        let mut level_vars_raw: Vec<String> = Vec::with_capacity(re_parts.len());
        let mut re_slope_vars_all: Vec<String> = Vec::new();
        for rp in &re_parts {
            let (rmain, _) = split_comma(rp);
            let Some((lvl_var_raw, re_vars_raw)) = rmain.split_once(':') else {
                return Err(rc_err(198, format!("invalid random-effects specification: {rp}")));
            };
            level_vars_raw.push(lvl_var_raw.trim().to_string());
            re_slope_vars_all.extend(split_names(re_vars_raw.trim()));
        }
        let re_slope_cols: Vec<Vec<f64>> = re_slope_vars_all
            .iter()
            .map(|rv| read_num_col(ds, rv))
            .collect::<Result<_, _>>()?;
        rows.retain(|&r| {
            !level_vars_raw.iter().any(|lv| is_group_cell_missing(ds, lv, r))
                && re_slope_cols.iter().all(|col| col[r].is_finite())
        });
        let mut x_rows: Vec<Vec<f64>> = vec![Vec::new(); rows.len()];
        let mut indep_names: Vec<String> = Vec::new();
        if !fe_indep.is_empty() {
            let (mat, names, _) = expand_design_matrix(ds, &rows, &fe_indep)?;
            let keep: Vec<usize> = mat
                .iter()
                .enumerate()
                .filter(|(_, r)| r.iter().all(|v| v.is_finite()))
                .map(|(i, _)| i)
                .collect();
            rows = keep.iter().map(|&i| rows[i]).collect();
            x_rows = keep.iter().map(|&i| mat[i].clone()).collect();
            indep_names = names;
        }
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let n = rows.len();
        if !noconstant {
            for r in &mut x_rows {
                r.push(1.0);
            }
        }

        // Parse random-effects levels
        let mut levels: Vec<ReLevelSpec> = Vec::with_capacity(re_parts.len());
        for (li, rp) in re_parts.iter().enumerate() {
            let (rmain, ropts_s) = split_comma(rp);
            let Some((lvl_var_raw, re_vars_raw)) = rmain.split_once(':') else {
                return Err(rc_err(198, format!("invalid random-effects specification: {rp}")));
            };
            let lvl_var = lvl_var_raw.trim().to_string();
            let ropts = split_option_tokens(ropts_s);
            reject_unknown_opts(&ropts, &[("noconstant", 5)], &[("covariance", 3)])?;
            let mut re_nc = ropts.iter().any(|o| opt_flag(o, "noconstant", 5));
            if !re_nc && li == re_parts.len() - 1 && last_re_nc {
                re_nc = true;
            }
            let mut cov_str = ropts.iter().find_map(|o| opt_paren(o, "covariance", 3));
            if cov_str.is_none() && li == re_parts.len() - 1 {
                cov_str = last_cov_opt.clone();
            }
            let re_vars = split_names(re_vars_raw.trim());
            let mut col_names = Vec::new();
            let mut z_cols = Vec::new();
            for rv in &re_vars {
                let col = read_num_col(ds, rv)?;
                z_cols.push(rows.iter().map(|&r| col[r]).collect());
                col_names.push(rv.clone());
            }
            if !re_nc {
                z_cols.push(vec![1.0; n]);
                col_names.push("_cons".to_string());
            } else if col_names.is_empty() {
                return Err(rc_err(
                    198,
                    format!("level {lvl_var} has no random effects specified with noconstant"),
                ));
            }

            let mut cov_kind = ReCovKind::Independent;
            let mut custom_mat = None;
            let mut custom_entries = Vec::new();
            let mut n_custom_free = 0;
            if let Some(ref cs) = cov_str {
                let ct = cs.trim();
                let (cword, _) = split_word(ct);
                if stata_abbrev(cword, "unstructured", 2) {
                    cov_kind = ReCovKind::Unstructured;
                } else if stata_abbrev(cword, "exchangeable", 2) {
                    cov_kind = ReCovKind::Exchangeable;
                } else if stata_abbrev(cword, "identity", 2) {
                    cov_kind = ReCovKind::Identity;
                } else if stata_abbrev(cword, "custom", 4) {
                    let mat_name = ct
                        .split_whitespace()
                        .nth(1)
                        .ok_or_else(|| rc_err(198, "covariance(custom matname) requires a matrix name"))?;
                    let mat = resolve_matrix(
                        mat_name,
                        &self.matrices,
                        &self.r_matrices,
                        &self.e_matrices,
                        self.last_regression.as_ref(),
                    )
                    .ok_or_else(|| rc_err(111, format!("matrix {mat_name} not found")))?;
                    let (ent, nf) = parse_custom_cov_matrix(&mat)?;
                    if mat.rows != col_names.len() {
                        return Err(rc_err(
                            503,
                            format!(
                                "custom covariance matrix must be {}x{} for level {lvl_var}",
                                col_names.len(),
                                col_names.len()
                            ),
                        ));
                    }
                    cov_kind = ReCovKind::Custom;
                    custom_mat = Some(mat);
                    custom_entries = ent;
                    n_custom_free = nf;
                } else if !stata_abbrev(cword, "independent", 3) {
                    return Err(rc_err(198, format!("unknown covariance structure: {cs}")));
                }
            }

            let (raw_all, _lbls) = read_group_labels(ds, &lvl_var)?;
            let raw_ids: Vec<String> = rows.iter().map(|&r| raw_all[r].clone()).collect();
            levels.push(ReLevelSpec {
                var_name: lvl_var,
                cov_kind,
                col_names,
                has_cons: !re_nc,
                custom_mat,
                custom_entries,
                n_custom_free,
                raw_ids,
                fixed_sd: None,
                z_cols,
                group_idx: Vec::new(),
                group_labels: Vec::new(),
                n_groups: 0,
            });
        }
        assign_nested_group_ids(&mut levels, n);

        let y: Vec<f64> = rows.iter().map(|&r| y_all[r]).collect();
        let v: Vec<f64> = rows.iter().map(|&r| v_all[r]).collect();
        let mut sample_mask = vec![false; ds.row_count()];
        for &r in &rows {
            sample_mask[r] = true;
        }
        let mopts = MetaMeOptions {
            is_multilevel: false,
            reml,
            depvar,
            indepvars: indep_names,
            has_cons: !noconstant,
            level,
            std_display: !variance,
            max_iter: 300,
            sample_mask,
        };
        let res = fit_meta_meregress(&y, &v, &x_rows, levels, rows, &mopts)?;
        self.store_meta_me_eclass(&res);
        if !quiet {
            self.print_meta_me(&res, variance, noheader, nofetable, level, &cfmt);
        }
        Ok(())
    }

    fn exec_meta_multilevel(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() || trimmed.starts_with(',') {
            if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "meta multilevel") {
                return Err(rc_err(301, "last estimates not found"));
            }
            let prev = self
                .last_meta_me
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let (_, opts_str) = split_comma(trimmed);
            let opts = split_option_tokens(opts_str);
            reject_unknown_opts(
                &opts,
                &[
                    ("variance", 3), ("stddeviations", 3), ("noheader", 6),
                    ("nofetable", 6), ("nogroup", 5), ("nolrtest", 5),
                ],
                &[
                    ("level", 2), ("cformat", 4), ("cfmt", 4), ("pformat", 4),
                    ("pfmt", 4), ("sformat", 4),
                ],
            )?;
            let mut variance = opts.iter().any(|o| opt_flag(o, "variance", 3));
            if opts.iter().any(|o| opt_flag(o, "stddeviations", 3)) {
                variance = false;
            }
            let noheader = opts.iter().any(|o| opt_flag(o, "noheader", 6));
            let nofetable = opts.iter().any(|o| opt_flag(o, "nofetable", 6));
            let level = parse_level_opt(&opts, self.level)?;
            let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");
            if !quiet {
                self.print_meta_me(&prev, variance, noheader, nofetable, level, &cfmt);
            }
            return Ok(());
        }
        let (main, opts_str) = split_comma(rest);
        let (fe_vars_str, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("mle", 2), ("reml", 4), ("variance", 3), ("stddeviations", 3),
                ("noheader", 6), ("nofetable", 6), ("noconstant", 5), ("nolog", 5),
                ("log", 3), ("nogroup", 5), ("nolrtest", 5),
            ],
            &[
                ("essevariable", 4), ("esvarvariable", 5), ("relevels", 5), ("level", 2),
                ("cformat", 4), ("cfmt", 4), ("pformat", 4), ("pfmt", 4), ("sformat", 4),
                ("iterate", 4), ("tolerance", 3), ("emiterate", 4), ("emtolerance", 5),
                ("from", 4),
            ],
        )?;
        let fe_tokens = split_names(&fe_vars_str);
        if fe_tokens.is_empty() {
            return Err(rc_err(198, "meta multilevel requires a dependent variable"));
        }
        let depvar = fe_tokens[0].clone();
        let fe_indep = fe_tokens[1..].to_vec();

        let mut reml = true;
        let mut variance = false;
        let mut noheader = false;
        let mut nofetable = false;
        let mut noconstant = false;
        let mut essevar = None;
        let mut esvarvar = None;
        let mut relevels_raw = None;
        for opt in &opts {
            if opt_flag(opt, "mle", 2) {
                reml = false;
            } else if opt_flag(opt, "reml", 4) {
                reml = true;
            } else if opt_flag(opt, "variance", 3) {
                variance = true;
            } else if opt_flag(opt, "noheader", 6) {
                noheader = true;
            } else if opt_flag(opt, "nofetable", 6) {
                nofetable = true;
            } else if opt_flag(opt, "noconstant", 5) {
                noconstant = true;
            } else if let Some(v) = opt_paren(opt, "essevariable", 4) {
                essevar = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "esvarvariable", 5) {
                esvarvar = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "relevels", 5) {
                relevels_raw = Some(v.trim().to_string());
            }
        }
        let Some(rl_raw) = relevels_raw else {
            return Err(rc_err(198, "meta multilevel requires relevels()"));
        };
        let (rl_vars_s, rl_opts_s) = split_comma(&rl_raw);
        let rl_vars = split_names(rl_vars_s.trim());
        let rl_opts = split_option_tokens(rl_opts_s);
        let mut fixed_sds: Vec<Option<f64>> = vec![None; rl_vars.len()];
        for ro in &rl_opts {
            if let Some(sv) = parse_paren_option(ro, &["sd"]) {
                for (i, tok) in sv.split_whitespace().enumerate() {
                    if i < fixed_sds.len() && tok != "." {
                        fixed_sds[i] = Some(tok.parse::<f64>().map_err(|_| {
                            rc_err(198, format!("invalid sd({tok}) in relevels()"))
                        })?);
                    }
                }
            } else if let Some(vv) = parse_paren_option(ro, &["variance", "var"]) {
                for (i, tok) in vv.split_whitespace().enumerate() {
                    if i < fixed_sds.len() && tok != "." {
                        let fv: f64 = tok.parse().map_err(|_| {
                            rc_err(198, format!("invalid variance({tok}) in relevels()"))
                        })?;
                        fixed_sds[i] = Some(fv.max(0.0).sqrt());
                    }
                }
            }
        }

        let level = parse_level_opt(&opts, self.level)?;
        let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let y_all = read_num_col(ds, &depvar)?;
        let v_all = if let Some(ref sv) = essevar {
            read_num_col(ds, sv)?.into_iter().map(|s| s * s).collect::<Vec<_>>()
        } else if let Some(ref vv) = esvarvar {
            read_num_col(ds, vv)?
        } else {
            return Err(rc_err(198, "meta multilevel requires essevariable() or esvarvariable()"));
        };
        let mut rows = Vec::new();
        for i in 0..ds.row_count() {
            if mask[i]
                && y_all[i].is_finite()
                && v_all[i].is_finite()
                && v_all[i] > 0.0
                && !rl_vars.iter().any(|lv| is_group_cell_missing(ds, lv, i))
            {
                rows.push(i);
            }
        }
        let mut x_rows: Vec<Vec<f64>> = vec![Vec::new(); rows.len()];
        let mut indep_names: Vec<String> = Vec::new();
        if !fe_indep.is_empty() {
            let (mat, names, _) = expand_design_matrix(ds, &rows, &fe_indep)?;
            let keep: Vec<usize> = mat
                .iter()
                .enumerate()
                .filter(|(_, r)| r.iter().all(|v| v.is_finite()))
                .map(|(i, _)| i)
                .collect();
            rows = keep.iter().map(|&i| rows[i]).collect();
            x_rows = keep.iter().map(|&i| mat[i].clone()).collect();
            indep_names = names;
        }
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let n = rows.len();
        if !noconstant {
            for r in &mut x_rows {
                r.push(1.0);
            }
        }
        let mut levels = Vec::with_capacity(rl_vars.len());
        for (li, lv) in rl_vars.iter().enumerate() {
            let (raw_all, _) = read_group_labels(ds, lv)?;
            let raw_ids: Vec<String> = rows.iter().map(|&r| raw_all[r].clone()).collect();
            levels.push(ReLevelSpec {
                var_name: lv.clone(),
                cov_kind: ReCovKind::Identity,
                col_names: vec!["_cons".to_string()],
                has_cons: true,
                custom_mat: None,
                custom_entries: Vec::new(),
                n_custom_free: 0,
                raw_ids,
                fixed_sd: fixed_sds[li],
                z_cols: vec![vec![1.0; n]],
                group_idx: Vec::new(),
                group_labels: Vec::new(),
                n_groups: 0,
            });
        }
        assign_nested_group_ids(&mut levels, n);

        let y: Vec<f64> = rows.iter().map(|&r| y_all[r]).collect();
        let v: Vec<f64> = rows.iter().map(|&r| v_all[r]).collect();
        let mut sample_mask = vec![false; ds.row_count()];
        for &r in &rows {
            sample_mask[r] = true;
        }
        let mopts = MetaMeOptions {
            is_multilevel: true,
            reml,
            depvar,
            indepvars: indep_names,
            has_cons: !noconstant,
            level,
            std_display: !variance,
            max_iter: 300,
            sample_mask,
        };
        let res = fit_meta_meregress(&y, &v, &x_rows, levels, rows, &mopts)?;
        self.store_meta_me_eclass(&res);
        if !quiet {
            self.print_meta_me(&res, variance, noheader, nofetable, level, &cfmt);
        }
        Ok(())
    }

    fn store_meta_me_eclass(&mut self, res: &MetaMeResult) {
        self.e_results.clear();
        self.e_matrices.clear();
        let cmd = if res.is_multilevel {
            "meta multilevel"
        } else {
            "meta meregress"
        };
        self.e_results
            .insert("cmd".to_string(), Cell::String(cmd.to_string()));
        self.e_results
            .insert("cmd2".to_string(), Cell::String("meta".to_string()));
        self.e_results
            .insert("depvar".to_string(), Cell::String(res.depvar.clone()));
        self.e_results
            .insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.e_results
            .insert("ll".to_string(), Cell::Number(res.ll));
        self.e_results
            .insert("rank".to_string(), Cell::Number(res.full_b.len() as f64));
        self.e_results
            .insert("k".to_string(), Cell::Number(res.full_b.len() as f64));
        self.e_results
            .insert("k_f".to_string(), Cell::Number(res.p as f64));
        self.e_results
            .insert("k_r".to_string(), Cell::Number(res.theta.len() as f64));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(res.chi2));
        self.e_results
            .insert("df_m".to_string(), Cell::Number(res.df_m as f64));
        self.e_results
            .insert("p".to_string(), Cell::Number(res.p_m));
        self.e_results
            .insert("Q_M".to_string(), Cell::Number(res.q_res));
        self.e_results
            .insert("df_Q_M".to_string(), Cell::Number(res.df_res as f64));
        self.e_results
            .insert("p_Q_M".to_string(), Cell::Number(res.p_q_res));
        self.e_results
            .insert("I2_Q".to_string(), Cell::Number(res.i2_q));
        self.e_results
            .insert("H2_Q".to_string(), Cell::Number(res.h2_q));
        self.e_results
            .insert("I2_HT".to_string(), Cell::Number(res.i2_ht_total));
        self.e_results
            .insert("H2_HT".to_string(), Cell::Number(res.h2_ht_total));
        for (li, g) in res.g_mats.iter().enumerate() {
            if !g.is_empty() {
                let sd = g[0][0].max(0.0).sqrt();
                self.e_results
                    .insert(format!("sd{}", li + 1), Cell::Number(sd));
                self.e_results
                    .insert(format!("var{}", li + 1), Cell::Number(g[0][0]));
            }
        }
        let stripe_names: Vec<String> = res
            .full_eqs
            .iter()
            .zip(res.full_names.iter())
            .map(|(eq, nm)| format!("{eq}:{nm}"))
            .collect();
        let mut b_mat = StataMatrix::new(1, res.full_b.len(), res.full_b.clone());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = stripe_names.clone();
        let v_flat: Vec<f64> = res.full_v.iter().flat_map(|r| r.iter().copied()).collect();
        let mut v_mat = StataMatrix::new(res.full_b.len(), res.full_b.len(), v_flat);
        v_mat.row_names = stripe_names.clone();
        v_mat.col_names = stripe_names.clone();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        let mut bc = HashMap::new();
        let mut sc = HashMap::new();
        for (j, nm) in stripe_names.iter().enumerate() {
            bc.insert(nm.clone(), res.full_b[j]);
            sc.insert(nm.clone(), res.full_v[j][j].max(0.0).sqrt());
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);
        self.e_sample = Some(res.sample_mask.clone());
        self.last_meta_me = Some(res.clone());
        self.last_meta_reg = None;
        self.last_meta_mv = None;
        // Populate FittedRegression so `estimates table` works directly with eq:name stripes
        let f_reg = build_meta_fitted_reg(
            res.depvar.clone(),
            stripe_names,
            Vec::new(),
            res.full_b.clone(),
            (0..res.full_b.len())
                .map(|j| res.full_v[j][j].max(0.0).sqrt())
                .collect(),
            res.full_v.clone(),
            !res.has_cons,
            res.sample_mask.clone(),
            res.n_obs,
            res.df_m,
            0,
            res.tau2_total.sqrt(),
            0.0,
            0.0,
            res.q_res,
            None,
            Some(res.chi2),
            Some(res.ll),
            res.full_b.len(),
        );
        self.last_regression = Some(f_reg);
    }

    fn print_meta_me(
        &self,
        res: &MetaMeResult,
        variance: bool,
        noheader: bool,
        nofetable: bool,
        level: f64,
        cfmt: &str,
    ) {
        println!();
        if !noheader {
            println!(
                "{:<42} Number of obs   = {:>7}",
                if res.is_multilevel {
                    "Multilevel meta-analysis"
                } else {
                    "Mixed-effects meta-regression"
                },
                res.n_obs
            );
            println!(
                "Method: {:<34} Number of groups = {:>7}",
                if res.reml { "REML" } else { "ML" },
                res.levels.first().map(|l| l.n_groups).unwrap_or(0)
            );
            if res.levels.len() >= 2 {
                println!();
                println!("--------------------------------------------------------------");
                println!("                |   No. of       Observations per group");
                println!(" Group variable |   groups    Minimum    Average    Maximum");
                println!("----------------+---------------------------------------------");
                for lvl in &res.levels {
                    let (mn, avg, mx) = group_counts_summary(&lvl.group_idx, lvl.n_groups);
                    println!(
                        "{:>15} | {:>8}  {:>9}  {:>9.1}  {:>9}",
                        lvl.var_name, lvl.n_groups, mn, avg, mx
                    );
                }
                println!("--------------------------------------------------------------");
            }
            if res.df_m > 0 {
                println!(
                    "Wald chi2({}) = {:>8.2}   Prob > chi2 = {:>6.4}",
                    res.df_m, res.chi2, res.p_m
                );
            }
            println!(
                "{} = {:>10.7}",
                if res.reml {
                    "Log restricted-likelihood"
                } else {
                    "Log likelihood"
                },
                res.ll
            );
            println!();
        }
        if !nofetable {
            let zc = z_crit(level);
            println!(
                "{:>13} | {:>11}  {:>10}  {:>7}  {:>6}   [{:>2}% conf. interval]",
                res.depvar,
                "Coefficient",
                "Std. err.",
                "z",
                "P>|z|",
                fmt_level(level)
            );
            println!("--------------+----------------------------------------------------------------");
            for j in 0..res.p {
                let nm = if j < res.indepvars.len() {
                    res.indepvars[j].as_str()
                } else {
                    "_cons"
                };
                let b = res.beta[j];
                let se = res.se_beta[j];
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = if z.is_finite() {
                    2.0 * (1.0 - normal_cdf(z.abs()))
                } else {
                    f64::NAN
                };
                println!(
                    "{:>13} | {:>11}  {:>10}  {:>7.2}  {:>6.3}   {:>10} {:>10}",
                    nm,
                    fmt_num(b, cfmt),
                    fmt_num(se, cfmt),
                    z,
                    p,
                    fmt_num(b - zc * se, cfmt),
                    fmt_num(b + zc * se, cfmt),
                );
            }
            println!("--------------+----------------------------------------------------------------");
        }
        // Random-effects parameter table
        println!("Random-effects parameters     |   Estimate");
        println!("------------------------------+-----------");
        for (li, lvl) in res.levels.iter().enumerate() {
            println!("{}: {}", lvl.var_name, lvl.cov_kind.as_str());
            let g = &res.g_mats[li];
            let q = g.len();
            if let Some(fsd) = lvl.fixed_sd {
                let val = if variance { fsd * fsd } else { fsd };
                let tag = if variance { "var" } else { "sd" };
                println!("{:>29} | {:>9.7}*", format!("{tag}(_cons)"), val);
            } else if lvl.cov_kind == ReCovKind::Custom {
                let mut seen_free = std::collections::HashSet::new();
                for j in 0..q {
                    if let crate::meta::meregress::CustomEntry::Free(pi) = lvl.custom_entries[j][j] {
                        if !seen_free.insert(pi) {
                            continue;
                        }
                        let shared: Vec<&str> = (0..q)
                            .filter(|&k| matches!(lvl.custom_entries[k][k], crate::meta::meregress::CustomEntry::Free(pk) if pk == pi))
                            .map(|k| lvl.col_names[k].as_str())
                            .collect();
                        let val = if variance { g[j][j] } else { g[j][j].max(0.0).sqrt() };
                        let tag = if variance { "var" } else { "sd" };
                        println!(
                            "{:>29} | {:>9}",
                            format!("{tag}({})", shared.join(" ")),
                            fmt_num(val, cfmt)
                        );
                        continue;
                    }
                    let is_fixed = matches!(lvl.custom_entries[j][j], crate::meta::meregress::CustomEntry::Fixed(_));
                    let val = if variance { g[j][j] } else { g[j][j].max(0.0).sqrt() };
                    let tag = if variance { "var" } else { "sd" };
                    println!(
                        "{:>29} | {:>9}{}",
                        format!("{tag}({})", lvl.col_names[j]),
                        fmt_num(val, cfmt),
                        if is_fixed { "*" } else { "" }
                    );
                }
                for j in 0..q {
                    for k in (j + 1)..q {
                        let is_fixed = matches!(lvl.custom_entries[j][k], crate::meta::meregress::CustomEntry::Fixed(_));
                        let denom = (g[j][j] * g[k][k]).max(1e-18).sqrt();
                        let val = if variance { g[j][k] } else { g[j][k] / denom };
                        let tag = if variance { "cov" } else { "corr" };
                        println!(
                            "{:>29} | {:>9}{}",
                            format!("{tag}({},{})", lvl.col_names[j], lvl.col_names[k]),
                            fmt_num(val, cfmt),
                            if is_fixed { "*" } else { "" }
                        );
                    }
                }
            } else {
                let tag = if variance { "var" } else { "sd" };
                if matches!(lvl.cov_kind, ReCovKind::Identity | ReCovKind::Exchangeable) && q > 1 {
                    let val = if variance { g[0][0] } else { g[0][0].max(0.0).sqrt() };
                    println!(
                        "{:>29} | {:>10}",
                        format!("{tag}({})", lvl.col_names.join(" ")),
                        fmt_num(val, cfmt)
                    );
                    if lvl.cov_kind == ReCovKind::Exchangeable {
                        let c = g[0][1];
                        let denom = g[0][0].max(1e-18);
                        let cv = if variance { c } else { c / denom };
                        let ctag = if variance { "cov" } else { "corr" };
                        println!(
                            "{:>29} | {:>10}",
                            format!("{ctag}({})", lvl.col_names.join(",")),
                            fmt_num(cv, cfmt)
                        );
                    }
                } else {
                    for j in 0..q {
                        let val = if variance { g[j][j] } else { g[j][j].max(0.0).sqrt() };
                        println!(
                            "{:>29} | {:>10}",
                            format!("{tag}({})", lvl.col_names[j]),
                            fmt_num(val, cfmt)
                        );
                    }
                    if lvl.cov_kind == ReCovKind::Unstructured {
                        for j in 0..q {
                            for k in (j + 1)..q {
                                let denom = (g[j][j] * g[k][k]).max(1e-18).sqrt();
                                let val = if variance { g[j][k] } else { g[j][k] / denom };
                                let ctag = if variance { "cov" } else { "corr" };
                                println!(
                                    "{:>29} | {:>10}",
                                    format!("{ctag}({},{})", lvl.col_names[j], lvl.col_names[k]),
                                    fmt_num(val, cfmt)
                                );
                            }
                        }
                    }
                }
            }
        }
        println!("------------------------------+-----------");
        println!(
            "Test of residual homogeneity: Q_M = chi2({}) = {:>6.2}  Prob > Q_M = {:>6.4}",
            res.df_res, res.q_res, res.p_q_res
        );
    }

    // =========================================================================
    // meta mvregress
    // =========================================================================

    fn exec_meta_mvregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed_mv = rest.trim();
        if trimmed_mv.is_empty() || trimmed_mv.starts_with(',') {
            if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "meta mvregress") {
                return Err(rc_err(301, "last estimates not found"));
            }
            let prev = self
                .last_meta_mv
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let (_, opts_str) = split_comma(trimmed_mv);
            let opts = split_option_tokens(opts_str);
            reject_unknown_opts(
                &opts,
                &[
                    ("variance", 3), ("stddeviations", 3), ("noheader", 6),
                    ("notable", 5), ("nofetable", 6),
                ],
                &[
                    ("level", 2), ("cformat", 4), ("cfmt", 4), ("pformat", 4),
                    ("pfmt", 4), ("sformat", 4),
                ],
            )?;
            let mut variance = opts.iter().any(|o| opt_flag(o, "variance", 3));
            if opts.iter().any(|o| opt_flag(o, "stddeviations", 3)) {
                variance = false;
            }
            let level = parse_level_opt(&opts, self.level)?;
            let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");
            if !quiet {
                self.print_meta_mv(&prev, variance, level, &cfmt);
            }
            return Ok(());
        }
        let (main, opts_str) = split_comma(rest);
        let (eq_str, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(
            &opts,
            &[
                ("fixed", 2), ("fe", 2), ("random", 3), ("re", 2),
                ("variance", 3), ("stddeviations", 3), ("noconstant", 5),
                ("noheader", 6), ("notable", 5), ("nofetable", 6),
                ("nolog", 5), ("log", 3), ("tdistribution", 5),
            ],
            &[
                ("wcovvariables", 4), ("wsevariables", 3), ("wcorrelations", 5),
                ("random", 3), ("level", 2), ("cformat", 4), ("cfmt", 4),
                ("pformat", 4), ("pfmt", 4), ("sformat", 4), ("iterate", 4),
                ("tolerance", 3), ("from", 4),
            ],
        )?;
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;

        let (dep_str, indep_str) = if let Some((l, r)) = eq_str.split_once('=') {
            (l.trim(), r.trim())
        } else {
            (eq_str.trim(), "")
        };
        let depvars = expand_varlist_wildcards(ds, dep_str)?;
        if depvars.is_empty() {
            return Err(rc_err(198, "meta mvregress requires at least one dependent variable"));
        }
        let d = depvars.len();

        let mut method = MvMethod::Reml;
        let mut cov_kind = MvCovKind::Unstructured;
        let mut fixed_sigma: Option<Vec<Vec<f64>>> = None;
        let mut se_mode = MvSeMode::Default;
        let mut variance = false;
        let mut noconstant = false;
        let mut wcov_raw = None;
        let mut wse_raw = None;
        let mut wcorr_raw = None;
        for opt in &opts {
            if opt_flag(opt, "fixed", 2) || opt_flag(opt, "fe", 2) {
                method = MvMethod::Fixed;
            } else if opt_flag(opt, "variance", 3) {
                variance = true;
            } else if opt_flag(opt, "noconstant", 5) {
                noconstant = true;
            } else if let Some(v) = opt_paren(opt, "wcovvariables", 4) {
                wcov_raw = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "wsevariables", 3) {
                wse_raw = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "wcorrelations", 5) {
                wcorr_raw = Some(v.trim().to_string());
            } else if let Some(v) = opt_paren(opt, "random", 3) {
                let (rm, ropts_s) = split_comma(&v);
                let rmt = rm.trim();
                method = if rmt.is_empty() || stata_abbrev(rmt, "reml", 3) {
                    MvMethod::Reml
                } else if stata_abbrev(rmt, "mle", 2) {
                    MvMethod::Mle
                } else if stata_abbrev(rmt, "jwriley", 3) {
                    MvMethod::JwRiley
                } else {
                    return Err(rc_err(198, format!("unknown random() method: {rmt}")));
                };
                for ro in split_option_tokens(ropts_s) {
                    if let Some(cv) = opt_paren(&ro, "covariance", 3) {
                        let ct = cv.trim();
                        if let Some(mat_name) = opt_paren(&cv, "fixed", 3) {
                            let mat = resolve_matrix(
                                mat_name.trim(),
                                &self.matrices,
                                &self.r_matrices,
                                &self.e_matrices,
                                self.last_regression.as_ref(),
                            )
                            .ok_or_else(|| rc_err(111, format!("matrix {mat_name} not found")))?;
                            if mat.rows != d || mat.cols != d {
                                return Err(rc_err(503, format!("fixed covariance matrix must be {d}x{d}")));
                            }
                            let mut fs = vec![vec![0.0; d]; d];
                            for i in 0..d {
                                for j in 0..d {
                                    fs[i][j] = mat.data[i * d + j];
                                }
                            }
                            cov_kind = MvCovKind::FixedMat;
                            fixed_sigma = Some(fs);
                        } else if stata_abbrev(ct, "independent", 3) {
                            cov_kind = MvCovKind::Independent;
                        } else if stata_abbrev(ct, "exchangeable", 2) {
                            cov_kind = MvCovKind::Exchangeable;
                        } else if stata_abbrev(ct, "identity", 2) {
                            cov_kind = MvCovKind::Identity;
                        } else if stata_abbrev(ct, "unstructured", 2) {
                            cov_kind = MvCovKind::Unstructured;
                        } else {
                            return Err(rc_err(198, format!("unknown covariance({cv})")));
                        }
                    } else if let Some(sv) = opt_paren(&ro, "se", 2) {
                        let toks: Vec<&str> = sv
                            .split(|c: char| c == ',' || c.is_whitespace())
                            .filter(|s| !s.is_empty())
                            .collect();
                        if toks.is_empty() {
                            return Err(rc_err(198, format!("invalid se({sv})")));
                        }
                        let mut saw_jr = false;
                        let mut saw_tjr = false;
                        let mut saw_trunc = false;
                        for tok in toks {
                            if stata_abbrev(tok, "truncjriley", 6) || tok.eq_ignore_ascii_case("tjr") {
                                saw_tjr = true;
                            } else if stata_abbrev(tok, "jriley", 2) || tok.eq_ignore_ascii_case("jr") {
                                saw_jr = true;
                            } else if stata_abbrev(tok, "truncated", 5) {
                                saw_trunc = true;
                            } else {
                                return Err(rc_err(198, format!("invalid se({sv})")));
                            }
                        }
                        se_mode = if saw_tjr || (saw_jr && saw_trunc) {
                            MvSeMode::TruncJRiley
                        } else if saw_jr {
                            MvSeMode::JRiley
                        } else {
                            return Err(rc_err(198, format!("invalid se({sv})")));
                        };
                    }
                }
            }
        }
        let level = parse_level_opt(&opts, self.level)?;
        let cfmt = parse_fmt_opt(&opts, &[("cformat", 4), ("cfmt", 4)], "%9.7g");

        let mask = self.selected_mask(ds, &qualifiers)?;
        let n_all = ds.row_count();
        let dep_cols: Vec<Vec<f64>> = depvars
            .iter()
            .map(|dv| read_num_col(ds, dv))
            .collect::<Result<_, _>>()?;

        // Read within-study covariance matrices (full d × d per row)
        let mut s_full: Vec<Vec<Vec<f64>>> = vec![vec![vec![f64::NAN; d]; d]; n_all];
        if let Some(ref wc) = wcov_raw {
            let vnames = expand_varlist_wildcards(ds, wc)?;
            let need = d * (d + 1) / 2;
            if vnames.len() != need {
                return Err(rc_err(
                    198,
                    format!("wcovvariables() requires {need} variables for {d} outcomes"),
                ));
            }
            let cols: Vec<Vec<f64>> = vnames
                .iter()
                .map(|nm| read_num_col(ds, nm))
                .collect::<Result<_, _>>()?;
            for row in 0..n_all {
                let mut idx = 0usize;
                for j in 0..d {
                    for k in j..d {
                        let v = cols[idx][row];
                        s_full[row][j][k] = v;
                        s_full[row][k][j] = v;
                        idx += 1;
                    }
                }
            }
        } else if let Some(ref ws) = wse_raw {
            let vnames = expand_varlist_wildcards(ds, ws)?;
            if vnames.len() != d {
                return Err(rc_err(198, format!("wsevariables() requires {d} variables")));
            }
            let se_cols: Vec<Vec<f64>> = vnames
                .iter()
                .map(|nm| read_num_col(ds, nm))
                .collect::<Result<_, _>>()?;
            let mut rho_mat = vec![vec![0.0; d]; d];
            for j in 0..d {
                rho_mat[j][j] = 1.0;
            }
            if let Some(ref cr) = wcorr_raw {
                let cr_t = cr.trim();
                let n_tri = d * (d - 1) / 2;
                let fill_upper = |rho: &mut [Vec<f64>], vals: &[f64]| -> Result<(), String> {
                    if vals.len() != n_tri {
                        return Err(rc_err(
                            198,
                            format!("wcorrelations() requires {n_tri} values for {d} outcomes"),
                        ));
                    }
                    let mut idx = 0usize;
                    for j in 0..d {
                        for k in (j + 1)..d {
                            let r = vals[idx];
                            if !r.is_finite() || r <= -1.0 || r >= 1.0 {
                                return Err(rc_err(
                                    198,
                                    format!("invalid correlation {r} in wcorrelations(); must be in (-1, 1)"),
                                ));
                            }
                            rho[j][k] = r;
                            rho[k][j] = r;
                            idx += 1;
                        }
                    }
                    Ok(())
                };
                if let Ok(r) = cr_t.parse::<f64>() {
                    if !r.is_finite() || r <= -1.0 || r >= 1.0 {
                        return Err(rc_err(
                            198,
                            format!("invalid wcorrelations({cr_t}); must be in (-1, 1)"),
                        ));
                    }
                    for j in 0..d {
                        for k in (j + 1)..d {
                            rho_mat[j][k] = r;
                            rho_mat[k][j] = r;
                        }
                    }
                } else if cr_t.contains(' ')
                    && cr_t.split_whitespace().all(|tok| tok.parse::<f64>().is_ok())
                {
                    let vals: Vec<f64> = cr_t
                        .split_whitespace()
                        .map(|tok| tok.parse::<f64>().unwrap())
                        .collect();
                    fill_upper(&mut rho_mat, &vals)?;
                } else if let Some(mat) = resolve_matrix(
                    cr_t,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) {
                    if mat.rows == d && mat.cols == d {
                        for j in 0..d {
                            if (mat.data[j * d + j] - 1.0).abs() > 1e-8 {
                                return Err(rc_err(
                                    505,
                                    format!("wcorrelations matrix {cr_t} must have unit diagonal"),
                                ));
                            }
                            for k in 0..d {
                                let v = mat.data[j * d + k];
                                if !v.is_finite() || v < -1.0 || v > 1.0 {
                                    return Err(rc_err(
                                        198,
                                        format!("wcorrelations matrix {cr_t} has value out of [-1, 1]"),
                                    ));
                                }
                                if (v - mat.data[k * d + j]).abs() > 1e-8 {
                                    return Err(rc_err(
                                        505,
                                        format!("wcorrelations matrix {cr_t} is not symmetric"),
                                    ));
                                }
                                rho_mat[j][k] = v;
                            }
                        }
                    } else if (mat.rows == 1 && mat.cols == n_tri)
                        || (mat.cols == 1 && mat.rows == n_tri)
                    {
                        fill_upper(&mut rho_mat, &mat.data)?;
                    } else {
                        return Err(rc_err(
                            503,
                            format!(
                                "conformability error: wcorrelations matrix {cr_t} must be {d}x{d} or 1x{n_tri}"
                            ),
                        ));
                    }
                } else {
                    return Err(rc_err(
                        198,
                        format!("invalid wcorrelations({cr_t}): expected scalar, numlist, or matrix name"),
                    ));
                }
                if crate::meta::cholesky(&rho_mat).is_none() {
                    return Err(rc_err(
                        506,
                        "wcorrelations() matrix is not positive definite",
                    ));
                }
            }
            for row in 0..n_all {
                for j in 0..d {
                    for k in 0..d {
                        s_full[row][j][k] = rho_mat[j][k] * se_cols[j][row] * se_cols[k][row];
                    }
                }
            }
        } else {
            return Err(rc_err(
                198,
                "meta mvregress requires wcovvariables() or wsevariables()",
            ));
        }

        // Predictor matrix across all rows
        let all_rows: Vec<usize> = (0..n_all).collect();
        let indep_tokens = split_names(indep_str);
        let mut x_all: Vec<Vec<f64>> = vec![Vec::new(); n_all];
        let mut indep_names: Vec<String> = Vec::new();
        if !indep_tokens.is_empty() {
            let (mat, names, _) = expand_design_matrix(ds, &all_rows, &indep_tokens)?;
            x_all = mat;
            indep_names = names;
        }
        if !noconstant {
            for r in &mut x_all {
                r.push(1.0);
            }
        }

        let mut studies = Vec::new();
        let mut sample_mask = vec![false; n_all];
        for row in 0..n_all {
            if !mask[row] {
                continue;
            }
            if x_all[row].iter().any(|xv| !xv.is_finite()) {
                continue;
            }
            let obs: Vec<usize> = (0..d)
                .filter(|&j| dep_cols[j][row].is_finite() && s_full[row][j][j].is_finite() && s_full[row][j][j] > 0.0)
                .collect();
            if obs.is_empty() {
                continue;
            }
            let k = obs.len();
            let y: Vec<f64> = obs.iter().map(|&j| dep_cols[j][row]).collect();
            let mut s = vec![vec![0.0_f64; k]; k];
            let mut s_ok = true;
            for (a, &oa) in obs.iter().enumerate() {
                for (b, &ob) in obs.iter().enumerate() {
                    let val = s_full[row][oa][ob];
                    if !val.is_finite() {
                        s_ok = false;
                    }
                    s[a][b] = val;
                }
            }
            if !s_ok {
                continue;
            }
            sample_mask[row] = true;
            studies.push(MvStudy {
                orig_idx: row,
                obs,
                y,
                s,
                x: x_all[row].clone(),
            });
        }

        let mopts = MetaMvOptions {
            depvars: depvars.clone(),
            indepvars: indep_names,
            has_cons: !noconstant,
            method,
            cov_kind,
            fixed_sigma,
            se_mode,
            level,
            max_iter: 300,
            sample_mask: sample_mask.clone(),
        };
        let res = fit_meta_mvregress(studies, &mopts)?;
        self.store_meta_mv_eclass(&res);
        if !quiet {
            self.print_meta_mv(&res, variance, level, &cfmt);
        }
        Ok(())
    }

    fn store_meta_mv_eclass(&mut self, res: &MetaMvResult) {
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("meta mvregress".to_string()));
        self.e_results
            .insert("cmd2".to_string(), Cell::String("meta".to_string()));
        self.e_results
            .insert("depvar".to_string(), Cell::String(res.depvars.join(" ")));
        self.e_results
            .insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.e_results
            .insert("N_studies".to_string(), Cell::Number(res.n_studies as f64));
        if let Some(ll) = res.ll {
            self.e_results.insert("ll".to_string(), Cell::Number(ll));
        }
        self.e_results
            .insert("rank".to_string(), Cell::Number(res.full_b.len() as f64));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(res.chi2));
        if res.f_stat.is_finite() {
            self.e_results.insert("F".to_string(), Cell::Number(res.f_stat));
            self.e_results.insert("df_r".to_string(), Cell::Number(res.df_r));
        }
        self.e_results
            .insert("df_m".to_string(), Cell::Number(res.df_m as f64));
        self.e_results.insert("p".to_string(), Cell::Number(res.p_m));
        self.e_results.insert("Q".to_string(), Cell::Number(res.q_res));
        self.e_results
            .insert("df_Q".to_string(), Cell::Number(res.df_res as f64));
        self.e_results
            .insert("p_Q".to_string(), Cell::Number(res.p_q_res));
        let sig_flat: Vec<f64> = res.sigma.iter().flat_map(|r| r.iter().copied()).collect();
        let mut sig_mat = StataMatrix::new(res.d, res.d, sig_flat);
        sig_mat.row_names = res.depvars.clone();
        sig_mat.col_names = res.depvars.clone();
        self.e_matrices.insert("Sigma".to_string(), sig_mat);

        let stripe_names: Vec<String> = res
            .full_eqs
            .iter()
            .zip(res.full_names.iter())
            .map(|(eq, nm)| format!("{eq}:{nm}"))
            .collect();
        let mut b_mat = StataMatrix::new(1, res.full_b.len(), res.full_b.clone());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = stripe_names.clone();
        let v_flat: Vec<f64> = res.full_v.iter().flat_map(|r| r.iter().copied()).collect();
        let mut v_mat = StataMatrix::new(res.full_b.len(), res.full_b.len(), v_flat);
        v_mat.row_names = stripe_names.clone();
        v_mat.col_names = stripe_names.clone();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        let mut bc = HashMap::new();
        let mut sc = HashMap::new();
        for (j, nm) in stripe_names.iter().enumerate() {
            bc.insert(nm.clone(), res.full_b[j]);
            sc.insert(nm.clone(), res.full_v[j][j].max(0.0).sqrt());
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);
        self.e_sample = Some(res.sample_mask.clone());
        self.last_meta_mv = Some(res.clone());
        self.last_meta_reg = None;
        self.last_meta_me = None;
        let f_reg = build_meta_fitted_reg(
            res.depvars[0].clone(),
            stripe_names,
            Vec::new(),
            res.full_b.clone(),
            (0..res.full_b.len())
                .map(|j| res.full_v[j][j].max(0.0).sqrt())
                .collect(),
            res.full_v.clone(),
            !res.has_cons,
            res.sample_mask.clone(),
            res.n_obs,
            res.df_m,
            if res.df_r.is_finite() { res.df_r as usize } else { 0 },
            0.0,
            0.0,
            0.0,
            res.q_res,
            if res.f_stat.is_finite() { Some(res.f_stat) } else { None },
            Some(res.chi2),
            res.ll,
            res.full_b.len(),
        );
        self.last_regression = Some(f_reg);
    }

    fn print_meta_mv(&self, res: &MetaMvResult, variance: bool, level: f64, cfmt: &str) {
        println!();
        println!(
            "{:<42} Number of obs     = {:>7}",
            "Multivariate meta-regression", res.n_obs
        );
        println!(
            "Method: {:<34} Number of studies = {:>7}",
            res.method.label(),
            res.n_studies
        );
        if res.df_m > 0 {
            if res.f_stat.is_finite() {
                println!(
                    "F({}, {:.2}) = {:>8.2}   Prob > F = {:>6.4}",
                    res.df_m, res.df_r, res.f_stat, res.p_m
                );
            } else {
                println!(
                    "Wald chi2({}) = {:>8.2}   Prob > chi2 = {:>6.4}",
                    res.df_m, res.chi2, res.p_m
                );
            }
        }
        if let Some(ll) = res.ll {
            println!(
                "{} = {:>10.7}",
                if res.method == MvMethod::Reml {
                    "Log restricted-likelihood"
                } else {
                    "Log likelihood"
                },
                ll
            );
        }
        println!();
        let use_t = res.df_r.is_finite();
        let crit = if use_t {
            t_inv_two_sided(1.0 - level / 100.0, res.df_r)
        } else {
            z_crit(level)
        };
        let sn = if use_t { "t" } else { "z" };
        println!(
            "{:>13} | {:>11}  {:>10}  {:>7}  {:>6}   [{:>2}% conf. interval]",
            "",
            "Coefficient",
            "Std. err.",
            sn,
            format!("P>|{sn}|"),
            fmt_level(level)
        );
        println!("--------------+----------------------------------------------------------------");
        for (eq, dv) in res.depvars.iter().enumerate() {
            println!("{dv}");
            for c in 0..res.p {
                let idx = eq * res.p + c;
                let nm = if c < res.indepvars.len() {
                    res.indepvars[c].as_str()
                } else {
                    "_cons"
                };
                let b = res.beta[idx];
                let se = res.se_beta[idx];
                let stat = if se > 0.0 { b / se } else { f64::NAN };
                let p = if use_t {
                    t_two_sided_p(stat, res.df_r)
                } else if stat.is_finite() {
                    2.0 * (1.0 - normal_cdf(stat.abs()))
                } else {
                    f64::NAN
                };
                println!(
                    "{:>13} | {:>11}  {:>10}  {:>7.2}  {:>6.3}   {:>10} {:>10}",
                    nm,
                    fmt_num(b, cfmt),
                    fmt_num(se, cfmt),
                    stat,
                    p,
                    fmt_num(b - crit * se, cfmt),
                    fmt_num(b + crit * se, cfmt),
                );
            }
        }
        println!("--------------+----------------------------------------------------------------");
        if res.method != MvMethod::Fixed {
            let group_lbl = res.depvars.join(" ");
            if res.cov_kind == MvCovKind::Identity {
                let val = if variance {
                    res.sigma[0][0]
                } else {
                    res.sigma[0][0].max(0.0).sqrt()
                };
                let tag = if variance { "var" } else { "sd" };
                println!(
                    "{:>29} | {:>10}",
                    format!("{tag}({group_lbl})"),
                    fmt_num(val, cfmt)
                );
            } else if res.cov_kind == MvCovKind::Exchangeable {
                let v = res.sigma[0][0];
                let val = if variance { v } else { v.max(0.0).sqrt() };
                let tag = if variance { "var" } else { "sd" };
                println!(
                    "{:>29} | {:>10}",
                    format!("{tag}({group_lbl})"),
                    fmt_num(val, cfmt)
                );
                if res.d > 1 {
                    let c = res.sigma[0][1];
                    let cv = if variance { c } else { c / v.max(1e-18) };
                    let ctag = if variance { "cov" } else { "corr" };
                    println!(
                        "{:>29} | {:>10}",
                        format!("{ctag}({group_lbl})"),
                        fmt_num(cv, cfmt)
                    );
                }
            } else {
                for j in 0..res.d {
                    let val = if variance {
                        res.sigma[j][j]
                    } else {
                        res.sigma[j][j].max(0.0).sqrt()
                    };
                    let tag = if variance { "var" } else { "sd" };
                    println!(
                        "{:>29} | {:>10}",
                        format!("{tag}({})", res.depvars[j]),
                        fmt_num(val, cfmt)
                    );
                }
                if res.cov_kind == MvCovKind::Unstructured || res.cov_kind == MvCovKind::FixedMat {
                    for j in 0..res.d {
                        for k in (j + 1)..res.d {
                            let c = res.sigma[j][k];
                            let denom = (res.sigma[j][j] * res.sigma[k][k]).max(1e-18).sqrt();
                            let val = if variance { c } else { c / denom };
                            let tag = if variance { "cov" } else { "corr" };
                            println!(
                                "{:>29} | {:>10}",
                                format!("{tag}({},{})", res.depvars[j], res.depvars[k]),
                                fmt_num(val, cfmt)
                            );
                        }
                    }
                }
            }
        }
        println!(
            "Test of residual homogeneity: Q_M = chi2({}) = {:>6.2}  Prob > Q_M = {:>6.4}",
            res.df_res, res.q_res, res.p_q_res
        );
    }

    // =========================================================================
    // Meta estat subcommands
    // =========================================================================

    pub(super) fn exec_estat_meta_group(&mut self, quiet: bool) -> Result<(), String> {
        let cmd = match self.e_results.get("cmd") {
            Some(Cell::String(s)) => s.clone(),
            _ => {
                return Err(rc_err(
                    301,
                    "estat group requires prior meta meregress or meta multilevel",
                ))
            }
        };
        if !matches!(cmd.as_str(), "meta meregress" | "meta multilevel") {
            return Err(rc_err(321, format!("estat group is not valid after {cmd}")));
        }
        let res = self
            .last_meta_me
            .clone()
            .ok_or_else(|| rc_err(301, "estat group requires prior meta meregress or meta multilevel"))?;
        if !quiet {
            println!();
            println!("                |   No. of       Observations per group");
            println!(" Group variable |   groups    Minimum    Average    Maximum");
            println!("----------------+---------------------------------------------");
            for lvl in &res.levels {
                let (mn, avg, mx) = group_counts_summary(&lvl.group_idx, lvl.n_groups);
                println!(
                    "{:>15} | {:>8}  {:>9}  {:>9.1}  {:>9}",
                    lvl.var_name, lvl.n_groups, mn, avg, mx
                );
            }
        }
        let mut gm = StataMatrix::new(res.levels.len(), 4, Vec::new());
        gm.row_names = res.levels.iter().map(|l| l.var_name.clone()).collect();
        gm.col_names = vec!["N_g".into(), "g_min".into(), "g_avg".into(), "g_max".into()];
        let mut data = Vec::new();
        for lvl in &res.levels {
            let (mn, avg, mx) = group_counts_summary(&lvl.group_idx, lvl.n_groups);
            data.extend_from_slice(&[lvl.n_groups as f64, mn as f64, avg, mx as f64]);
        }
        gm.data = data;
        self.r_matrices.insert("N_g".to_string(), gm);
        Ok(())
    }

    pub(super) fn exec_estat_meta_heterogeneity(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmd = match self.e_results.get("cmd") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "estat heterogeneity requires prior meta meregress/multilevel/mvregress")),
        };
        let (_, opts_str) = split_comma(rest);
        let opts = split_option_tokens(opts_str);
        if cmd == "meta mvregress" {
            reject_unknown_opts(&opts, &[("white", 2), ("all", 3), ("jwriley", 3)], &[("jwriley", 3)])?;
            let res = self
                .last_meta_mv
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let white = opts.iter().any(|o| opt_flag(o, "white", 2));
            let all = opts.iter().any(|o| opt_flag(o, "all", 3));
            let jwr_flag = opts.iter().any(|o| opt_flag(o, "jwriley", 3));
            let jwr_subset: Option<String> = opts
                .iter()
                .find_map(|o| opt_paren(o, "jwriley", 3));
            let mut r_i2_jwr = res.i2_jwr;
            let mut r_r_jwr = res.h2_jwr;
            if let Some(ref sub_raw) = jwr_subset {
                let sub_vars = split_names(sub_raw.trim());
                if sub_vars.is_empty() {
                    return Err(rc_err(198, "jwriley() requires at least one dependent variable"));
                }
                let mut sub_idxs = Vec::with_capacity(sub_vars.len());
                for v in &sub_vars {
                    let pos = res
                        .depvars
                        .iter()
                        .position(|d| d == v)
                        .ok_or_else(|| rc_err(111, format!("variable {v} not found in model")))?;
                    sub_idxs.push(pos);
                }
                let (i2_sub, r_sub) = res.jwr_subset(&sub_idxs);
                r_i2_jwr = i2_sub;
                r_r_jwr = r_sub;
                if !quiet {
                    println!();
                    println!("Method: Jackson-White-Riley");
                    println!("{}:", sub_vars.join(" "));
                    println!("  I2 (%) = {:>6.2}", i2_sub);
                    println!("       R = {:>6.2}", r_sub);
                }
            } else if !quiet {
                println!();
                if jwr_flag {
                    println!("Method: Jackson-White-Riley");
                    for j in 0..res.d {
                        println!("{}:", res.depvars[j]);
                        println!("  I2 (%) = {:>6.2}", res.outcome_jwr[j].0);
                        println!("       R = {:>6.2}", res.outcome_jwr[j].1);
                    }
                    println!("Joint:");
                    println!("  I2 (%) = {:>6.2}", res.i2_jwr);
                    println!("       R = {:>6.2}", res.h2_jwr);
                } else if white {
                    println!("Method: White");
                    for j in 0..res.d {
                        println!("{}:", res.depvars[j]);
                        println!("  I2 (%) = {:>6.2}", res.outcome_white[j].0);
                    }
                } else {
                    println!("Method: Cochran");
                    println!("  I2 (%) = {:>6.2}", res.i2_q);
                    println!("      H2 = {:>6.2}", res.h2_q);
                    println!("Method: Jackson-White-Riley");
                    for j in 0..res.d {
                        println!("{}:", res.depvars[j]);
                        println!("  I2 (%) = {:>6.2}", res.outcome_jwr[j].0);
                        println!("       R = {:>6.2}", res.outcome_jwr[j].1);
                    }
                    println!("Joint:");
                    println!("  I2 (%) = {:>6.2}", res.i2_jwr);
                    println!("       R = {:>6.2}", res.h2_jwr);
                    if all {
                        println!("Method: White");
                        for j in 0..res.d {
                            println!("{}:", res.depvars[j]);
                            println!("  I2 (%) = {:>6.2}", res.outcome_white[j].0);
                        }
                    }
                }
            }
            self.r_results.clear();
            self.r_results.insert("I2_Q".to_string(), Cell::Number(res.i2_q));
            self.r_results.insert("H2_Q".to_string(), Cell::Number(res.h2_q));
            self.r_results.insert("H2".to_string(), Cell::Number(res.h2_q));
            self.r_results.insert("I2_JWR".to_string(), Cell::Number(r_i2_jwr));
            self.r_results.insert("R_JWR".to_string(), Cell::Number(r_r_jwr));
            self.r_results.insert("H2_JWR".to_string(), Cell::Number(r_r_jwr * r_r_jwr));
            self.r_results.insert("I2_W".to_string(), Cell::Number(res.i2_white));
            self.r_results.insert("H2_W".to_string(), Cell::Number(res.h2_white));
            return Ok(());
        }
        // meta meregress / meta multilevel
        if !matches!(cmd.as_str(), "meta meregress" | "meta multilevel") {
            return Err(rc_err(
                321,
                format!("estat heterogeneity is not valid after {cmd}"),
            ));
        }
        reject_unknown_opts(&opts, &[], &[("relevel", 5), ("rl", 2)])?;
        let res = self
            .last_meta_me
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let relevel = opts
            .iter()
            .find_map(|o| opt_paren(o, "relevel", 5).or_else(|| opt_paren(o, "rl", 2)));
        if !quiet {
            println!();
            if let Some(ref rl) = relevel {
                let rlt = rl.trim();
                if !res.levels.iter().any(|l| l.var_name == rlt) {
                    return Err(rc_err(198, format!("level {rlt} not found")));
                }
                if res.has_random_slopes {
                    println!("note: Higgins-Thompson I2 is only available for random-intercepts models.");
                } else {
                    for (li, lvl) in res.levels.iter().enumerate() {
                        if lvl.var_name == rlt {
                            println!("{}:", lvl.var_name);
                            println!("  I2 (%) = {:>6.2}", res.i2_ht_levels[li]);
                        }
                    }
                }
            } else {
                println!("Cochran heterogeneity statistics");
                println!("  Overall:      I2 (%) = {:>6.2}   H2 = {:>6.2}", res.i2_q, res.h2_q);
                if res.has_random_slopes {
                    println!("note: Higgins-Thompson I2 is only available for random-intercepts models.");
                } else {
                    println!("Higgins-Thompson heterogeneity statistics");
                    for (li, lvl) in res.levels.iter().enumerate() {
                        println!("  {:<12}: I2 (%) = {:>6.2}", lvl.var_name, res.i2_ht_levels[li]);
                    }
                    println!("  Total:        I2 (%) = {:>6.2}   H2 = {:>6.2}", res.i2_ht_total, res.h2_ht_total);
                }
            }
        }
        self.r_results.clear();
        self.r_results.insert("I2_Q".to_string(), Cell::Number(res.i2_q));
        self.r_results.insert("H2_Q".to_string(), Cell::Number(res.h2_q));
        if !res.has_random_slopes {
            self.r_results.insert("I2_HT".to_string(), Cell::Number(res.i2_ht_total));
            self.r_results.insert("H2_HT".to_string(), Cell::Number(res.h2_ht_total));
        }
        Ok(())
    }

    pub(super) fn exec_estat_meta_recovariance(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmd = match self.e_results.get("cmd") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "last estimates not found")),
        };
        let (_, opts_str) = split_comma(rest);
        let opts = split_option_tokens(opts_str);
        if cmd == "meta mvregress" {
            reject_unknown_opts(&opts, &[("correlation", 4)], &[])?;
            let show_corr = opts.iter().any(|o| opt_flag(o, "correlation", 4));
            let res = self
                .last_meta_mv
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let mat = if show_corr {
                cov_to_corr(&res.sigma)
            } else {
                res.sigma.clone()
            };
            if !quiet {
                println!();
                println!(
                    "Random-effects {} matrix",
                    if show_corr { "correlation" } else { "covariance" }
                );
                print_labeled_mat(&res.depvars, &mat);
            }
            let flat: Vec<f64> = mat.iter().flat_map(|r| r.iter().copied()).collect();
            let mut sm = StataMatrix::new(res.d, res.d, flat);
            sm.row_names = res.depvars.clone();
            sm.col_names = res.depvars.clone();
            self.r_matrices.insert("cov".to_string(), sm);
            return Ok(());
        }
        if !matches!(cmd.as_str(), "meta meregress" | "meta multilevel") {
            return Err(rc_err(
                321,
                format!("estat recovariance is not valid after {cmd}"),
            ));
        }
        reject_unknown_opts(&opts, &[("correlation", 4)], &[("relevel", 5), ("rl", 2)])?;
        let show_corr = opts.iter().any(|o| opt_flag(o, "correlation", 4));
        let res = self
            .last_meta_me
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let requested_rl = opts
            .iter()
            .find_map(|o| opt_paren(o, "relevel", 5).or_else(|| opt_paren(o, "rl", 2)));
        let show_indices: Vec<usize> = if let Some(ref nm_raw) = requested_rl {
            let nm = nm_raw.trim();
            let idx = res
                .levels
                .iter()
                .position(|l| l.var_name == nm)
                .ok_or_else(|| rc_err(198, format!("level {nm} not found")))?;
            vec![idx]
        } else {
            (0..res.levels.len()).collect()
        };
        for &li in &show_indices {
            let lvl = &res.levels[li];
            let mat = if show_corr {
                cov_to_corr(&res.g_mats[li])
            } else {
                res.g_mats[li].clone()
            };
            if !quiet {
                println!();
                println!(
                    "Random-effects {} matrix for level {}",
                    if show_corr { "correlation" } else { "covariance" },
                    lvl.var_name
                );
                print_labeled_mat(&lvl.col_names, &mat);
            }
            let q = mat.len();
            let flat: Vec<f64> = mat.iter().flat_map(|r| r.iter().copied()).collect();
            let mut sm = StataMatrix::new(q, q, flat);
            sm.row_names = lvl.col_names.clone();
            sm.col_names = lvl.col_names.clone();
            self.r_matrices.insert("cov".to_string(), sm);
        }
        self.r_results.insert("relevels".to_string(), Cell::Number(res.levels.len() as f64));
        Ok(())
    }

    pub(super) fn exec_estat_meta_sd(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmd = match self.e_results.get("cmd") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "last estimates not found")),
        };
        let (_, opts_str) = split_comma(rest);
        let opts = split_option_tokens(opts_str);
        reject_unknown_opts(&opts, &[("variance", 3), ("post", 4)], &[])?;
        let variance = opts.iter().any(|o| opt_flag(o, "variance", 3));
        let post = opts.iter().any(|o| opt_flag(o, "post", 4));
        if cmd == "meta mvregress" {
            let res = self
                .last_meta_mv
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let mut b_vals = Vec::new();
            let mut b_names = Vec::new();
            let tag = if variance { "var" } else { "sd" };
            let ctag = if variance { "cov" } else { "corr" };
            let shared_mv = matches!(res.cov_kind, MvCovKind::Identity | MvCovKind::Exchangeable) && res.d > 1;
            if !quiet {
                println!();
            }
            if shared_mv {
                let v = if variance { res.sigma[0][0] } else { res.sigma[0][0].max(0.0).sqrt() };
                let nm = format!("{tag}({})", res.depvars.join(" "));
                b_vals.push(v);
                b_names.push(nm.clone());
                if !quiet {
                    println!("{:>24} | {:>10.7}", nm, v);
                }
                if res.cov_kind == MvCovKind::Exchangeable {
                    let c = res.sigma[0][1];
                    let cv = if variance { c } else { c / res.sigma[0][0].max(1e-18) };
                    let cnm = format!("{ctag}({})", res.depvars.join(","));
                    b_vals.push(cv);
                    b_names.push(cnm.clone());
                    if !quiet {
                        println!("{:>24} | {:>10.7}", cnm, cv);
                    }
                }
            } else {
                for j in 0..res.d {
                    let v = if variance {
                        res.sigma[j][j]
                    } else {
                        res.sigma[j][j].max(0.0).sqrt()
                    };
                    let nm = format!("{tag}({})", res.depvars[j]);
                    b_vals.push(v);
                    b_names.push(nm.clone());
                    if !quiet {
                        println!("{:>24} | {:>10.7}", nm, v);
                    }
                }
                if matches!(res.cov_kind, MvCovKind::Unstructured | MvCovKind::FixedMat) {
                    for j in 0..res.d {
                        for k in (j + 1)..res.d {
                            let c = res.sigma[j][k];
                            let denom = (res.sigma[j][j] * res.sigma[k][k]).max(1e-18).sqrt();
                            let v = if variance { c } else { c / denom };
                            let nm = format!("{ctag}({},{})", res.depvars[j], res.depvars[k]);
                            b_vals.push(v);
                            b_names.push(nm.clone());
                            if !quiet {
                                println!("{:>24} | {:>10.7}", nm, v);
                            }
                        }
                    }
                }
            }
            if post {
                let d_len = b_vals.len();
                let v_sd = delta_method_vcov(
                    |th| {
                        let mut out = Vec::with_capacity(d_len);
                        if th.is_empty() { return vec![0.0; d_len]; }
                        match res.cov_kind {
                            MvCovKind::Identity => {
                                let sd = th[0].clamp(-18.0, 18.0).exp();
                                out.push(if variance { sd * sd } else { sd });
                            }
                            MvCovKind::Independent => {
                                for j in 0..res.d {
                                    let sd = th[j].clamp(-18.0, 18.0).exp();
                                    out.push(if variance { sd * sd } else { sd });
                                }
                            }
                            MvCovKind::Exchangeable => {
                                let sd = th[0].clamp(-18.0, 18.0).exp();
                                out.push(if variance { sd * sd } else { sd });
                                if res.d > 1 && th.len() > 1 {
                                    let r = th[1].clamp(-12.0, 12.0).tanh();
                                    out.push(if variance { r * sd * sd } else { r });
                                }
                            }
                            MvCovKind::Unstructured => {
                                let sds: Vec<f64> = (0..res.d).map(|j| th[j].clamp(-18.0, 18.0).exp()).collect();
                                for &sd in &sds {
                                    out.push(if variance { sd * sd } else { sd });
                                }
                                let mut idx = res.d;
                                for j in 0..res.d {
                                    for k in (j + 1)..res.d {
                                        let r = th[idx].clamp(-12.0, 12.0).tanh();
                                        idx += 1;
                                        out.push(if variance { r * sds[j] * sds[k] } else { r });
                                    }
                                }
                            }
                            MvCovKind::FixedMat => {
                                out.resize(d_len, 0.0);
                            }
                        }
                        out
                    },
                    &res.theta,
                    &res.v_theta,
                    d_len,
                );
                self.e_results.insert("cmd".to_string(), Cell::String("estat sd".to_string()));
                self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
                let mut bm = StataMatrix::new(1, d_len, b_vals.clone());
                bm.row_names = vec!["y1".to_string()];
                bm.col_names = b_names.clone();
                let mut vm = StataMatrix::new(d_len, d_len, v_sd.iter().flatten().copied().collect());
                vm.row_names = b_names.clone();
                vm.col_names = b_names.clone();
                self.e_matrices.insert("b".to_string(), bm);
                self.e_matrices.insert("V".to_string(), vm);
                let mut bc = HashMap::new();
                let mut sc = HashMap::new();
                let mut se_vec = Vec::with_capacity(d_len);
                for j in 0..d_len {
                    let se_j = v_sd[j][j].max(0.0).sqrt();
                    bc.insert(b_names[j].clone(), b_vals[j]);
                    sc.insert(b_names[j].clone(), se_j);
                    se_vec.push(se_j);
                }
                self.b_coefs = Some(bc);
                self.se_coefs = Some(sc);
                self.last_meta_me = None;
                self.last_meta_mv = None;
                self.last_meta_reg = None;
                self.last_regression = Some(build_meta_fitted_reg(
                    "estat_sd".to_string(),
                    b_names,
                    Vec::new(),
                    b_vals,
                    se_vec,
                    v_sd,
                    true,
                    res.sample_mask.clone(),
                    res.n_obs,
                    0,
                    0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    None,
                    None,
                    None,
                    d_len,
                ));
            }
            return Ok(());
        }
        if !matches!(cmd.as_str(), "meta meregress" | "meta multilevel") {
            return Err(rc_err(321, format!("estat sd is not valid after {cmd}")));
        }
        let res = self
            .last_meta_me
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let mut b_vals = Vec::new();
        let mut b_names = Vec::new();
        if !quiet {
            println!();
        }
        for (li, lvl) in res.levels.iter().enumerate() {
            if !quiet {
                println!("{}: {}", lvl.var_name, lvl.cov_kind.as_str());
            }
            let g = &res.g_mats[li];
            let q = g.len();
            let tag = if variance { "var" } else { "sd" };
            let ctag = if variance { "cov" } else { "corr" };
            if matches!(lvl.cov_kind, ReCovKind::Identity | ReCovKind::Exchangeable) && q > 1 {
                let v = if variance { g[0][0] } else { g[0][0].max(0.0).sqrt() };
                let eq = format!("{}:{tag}({})", lvl.var_name, lvl.col_names.join(" "));
                b_vals.push(v);
                b_names.push(eq);
                if !quiet {
                    println!("{:>24} | {:>10.7}", format!("{tag}({})", lvl.col_names.join(" ")), v);
                }
                if lvl.cov_kind == ReCovKind::Exchangeable {
                    let c = g[0][1];
                    let cv = if variance { c } else { c / g[0][0].max(1e-18) };
                    let ceq = format!("{}:{ctag}({})", lvl.var_name, lvl.col_names.join(","));
                    b_vals.push(cv);
                    b_names.push(ceq);
                    if !quiet {
                        println!("{:>24} | {:>10.7}", format!("{ctag}({})", lvl.col_names.join(",")), cv);
                    }
                }
            } else {
                let mut seen_diag_free = std::collections::HashSet::new();
                for j in 0..q {
                    let v = if variance { g[j][j] } else { g[j][j].max(0.0).sqrt() };
                    let lbl = if lvl.cov_kind == ReCovKind::Custom {
                        if let crate::meta::meregress::CustomEntry::Free(a) = lvl.custom_entries[j][j] {
                            if !seen_diag_free.insert(a) {
                                continue;
                            }
                            let shared: Vec<&str> = (0..q)
                                .filter(|&k| matches!(lvl.custom_entries[k][k], crate::meta::meregress::CustomEntry::Free(b) if b == a))
                                .map(|k| lvl.col_names[k].as_str())
                                .collect();
                            format!("{tag}({})", shared.join(" "))
                        } else {
                            format!("{tag}({})", lvl.col_names[j])
                        }
                    } else {
                        format!("{tag}({})", lvl.col_names[j])
                    };
                    b_vals.push(v);
                    b_names.push(format!("{}:{lbl}", lvl.var_name));
                    if !quiet {
                        println!("{:>24} | {:>10.7}", lbl, v);
                    }
                }
                if matches!(lvl.cov_kind, ReCovKind::Unstructured | ReCovKind::Custom) {
                    let mut seen_off_free = std::collections::HashSet::new();
                    for j in 0..q {
                        for k in (j + 1)..q {
                            if lvl.cov_kind == ReCovKind::Custom {
                                if let crate::meta::meregress::CustomEntry::Free(a) = lvl.custom_entries[j][k] {
                                    if !seen_off_free.insert(a) {
                                        continue;
                                    }
                                }
                            }
                            let c = g[j][k];
                            let denom = (g[j][j] * g[k][k]).max(1e-18).sqrt();
                            let v = if variance { c } else { c / denom };
                            let lbl = format!("{ctag}({},{})", lvl.col_names[j], lvl.col_names[k]);
                            b_vals.push(v);
                            b_names.push(format!("{}:{lbl}", lvl.var_name));
                            if !quiet {
                                println!("{:>24} | {:>10.7}", lbl, v);
                            }
                        }
                    }
                }
            }
        }
        if post {
            let d_len = b_vals.len();
            let v_sd = delta_method_vcov(
                |th| {
                    let mut out = Vec::with_capacity(d_len);
                    let mut off = 0usize;
                    for lvl in &res.levels {
                        let np = lvl.n_params();
                        let g = lvl.build_cov_from_stata_theta(&th[off..off + np]).unwrap_or_default();
                        off += np;
                        let q = g.len();
                        if matches!(lvl.cov_kind, ReCovKind::Identity | ReCovKind::Exchangeable) && q > 1 {
                            out.push(if variance { g[0][0] } else { g[0][0].max(0.0).sqrt() });
                            if lvl.cov_kind == ReCovKind::Exchangeable {
                                let cv = if variance { g[0][1] } else { g[0][1] / g[0][0].max(1e-18) };
                                out.push(cv);
                            }
                        } else {
                            let mut seen_diag_free = std::collections::HashSet::new();
                            for j in 0..q {
                                if lvl.cov_kind == ReCovKind::Custom {
                                    if let crate::meta::meregress::CustomEntry::Free(a) = lvl.custom_entries[j][j] {
                                        if !seen_diag_free.insert(a) {
                                            continue;
                                        }
                                    }
                                }
                                out.push(if variance { g[j][j] } else { g[j][j].max(0.0).sqrt() });
                            }
                            if matches!(lvl.cov_kind, ReCovKind::Unstructured | ReCovKind::Custom) {
                                let mut seen_off_free = std::collections::HashSet::new();
                                for j in 0..q {
                                    for k in (j + 1)..q {
                                        if lvl.cov_kind == ReCovKind::Custom {
                                            if let crate::meta::meregress::CustomEntry::Free(a) = lvl.custom_entries[j][k] {
                                                if !seen_off_free.insert(a) {
                                                    continue;
                                                }
                                            }
                                        }
                                        let denom = (g[j][j] * g[k][k]).max(1e-18).sqrt();
                                        out.push(if variance { g[j][k] } else { g[j][k] / denom });
                                    }
                                }
                            }
                        }
                    }
                    out
                },
                &res.theta,
                &res.v_theta,
                d_len,
            );
            self.e_results.insert("cmd".to_string(), Cell::String("estat sd".to_string()));
            self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
            let mut bm = StataMatrix::new(1, d_len, b_vals.clone());
            bm.row_names = vec!["y1".to_string()];
            bm.col_names = b_names.clone();
            let mut vm = StataMatrix::new(d_len, d_len, v_sd.iter().flatten().copied().collect());
            vm.row_names = b_names.clone();
            vm.col_names = b_names.clone();
            self.e_matrices.insert("b".to_string(), bm);
            self.e_matrices.insert("V".to_string(), vm);
            let mut bc = HashMap::new();
            let mut sc = HashMap::new();
            let mut se_vec = Vec::with_capacity(d_len);
            for j in 0..d_len {
                let se_j = v_sd[j][j].max(0.0).sqrt();
                bc.insert(b_names[j].clone(), b_vals[j]);
                sc.insert(b_names[j].clone(), se_j);
                se_vec.push(se_j);
            }
            self.b_coefs = Some(bc);
            self.se_coefs = Some(sc);
            self.last_meta_me = None;
            self.last_meta_mv = None;
            self.last_meta_reg = None;
            self.last_regression = Some(build_meta_fitted_reg(
                "estat_sd".to_string(),
                b_names,
                Vec::new(),
                b_vals,
                se_vec,
                v_sd,
                true,
                res.sample_mask.clone(),
                res.n_obs,
                0,
                0,
                0.0,
                0.0,
                0.0,
                0.0,
                None,
                None,
                None,
                d_len,
            ));
        }
        Ok(())
    }

    // =========================================================================
    // predict dispatch for meta models
    // =========================================================================

    pub(super) fn exec_predict_meta(&mut self, cmd: &str, rest: &str) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (main_clean, qualifiers) = split_qualifiers(main)?;
        let opts = split_option_tokens(opts_str);
        let mut varlist = split_names(main_clean.trim());
        // Strip optional Stata storage type prefix (double, float, byte, int, long)
        if varlist.len() >= 2
            && matches!(
                varlist[0].to_ascii_lowercase().as_str(),
                "double" | "float" | "byte" | "int" | "long"
            )
        {
            varlist.remove(0);
        }
        if varlist.is_empty() {
            return Err(rc_err(198, "predict requires a new variable name"));
        }
        let (n_all, mask) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(119, "no dataset loaded"))?;
            (ds.row_count(), self.selected_mask(ds, &qualifiers)?)
        };

        if cmd == "meta regress" {
            reject_unknown_opts(
                &opts,
                &[
                    ("xb", 2), ("stdp", 4), ("fitted", 3), ("residuals", 3),
                    ("rstandard", 6), ("hat", 3), ("leverage", 3), ("reffects", 4),
                    ("reses", 5), ("fixedonly", 5),
                ],
                &[("se", 2), ("reses", 5)],
            )?;
            let reg = self
                .last_meta_reg
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let fixedonly = opts.iter().any(|o| opt_flag(o, "fixedonly", 5));
            let reses_opt = opts.iter().find_map(|o| opt_paren(o, "reses", 5));
            let se_opt = opts.iter().find_map(|o| opt_paren(o, "se", 2));
            let has_reffects = opts.iter().any(|o| opt_flag(o, "reffects", 4));
            let stat = if has_reffects {
                "reffects"
            } else if opts.iter().any(|o| opt_flag(o, "reses", 5)) || reses_opt.is_some() {
                "reses"
            } else if opts.iter().any(|o| opt_flag(o, "stdp", 4)) {
                "stdp"
            } else if opts.iter().any(|o| opt_flag(o, "fitted", 3)) {
                "fitted"
            } else if opts.iter().any(|o| opt_flag(o, "rstandard", 6)) {
                "rstandard"
            } else if opts.iter().any(|o| opt_flag(o, "residuals", 3)) {
                "residuals"
            } else if opts.iter().any(|o| opt_flag(o, "hat", 3) || opt_flag(o, "leverage", 3)) {
                "hat"
            } else {
                "xb"
            };
            let (se_var_opt, se_marginal) = if let Some(ref so) = se_opt {
                let (sv, ssub) = split_comma(so);
                let nm = sv.trim();
                (
                    (!nm.is_empty()).then_some(nm.to_string()),
                    ssub.to_ascii_lowercase().contains("marg"),
                )
            } else {
                (None, false)
            };
            // Stata 19: se(newvar) with reffects is synonym for reses(newvar, diagnostic);
            // reses(newvar) defaults to comparative.
            let (reses_var_opt, reses_diag) = if let Some(ref ro) = reses_opt {
                let (rv, rsub) = split_comma(ro);
                let nm = rv.trim();
                (
                    (!nm.is_empty()).then_some(nm.to_string()),
                    rsub.to_ascii_lowercase().contains("diag"),
                )
            } else if stat == "reffects" && se_var_opt.is_some() {
                (se_var_opt.clone(), true)
            } else {
                (None, false)
            };
            let v_unadj = if reg.vcov_unadj.is_empty() {
                &reg.vcov
            } else {
                &reg.vcov_unadj
            };
            let mut vals = vec![f64::NAN; n_all];
            let mut se_vals = vec![f64::NAN; n_all];
            for (li, &ri) in reg.sample_rows.iter().enumerate() {
                if !mask[ri] {
                    continue;
                }
                let mut xb = 0.0;
                for j in 0..reg.p {
                    xb += reg.x[li][j] * reg.b[j];
                }
                let vi = reg.se_obs[li] * reg.se_obs[li];
                let v_star = vi + reg.tau2;
                let wi = 1.0 / v_star;
                let mut q_i = 0.0;
                let mut xvx_scaled = 0.0;
                for a in 0..reg.p {
                    for b in 0..reg.p {
                        q_i += reg.x[li][a] * v_unadj[a][b] * reg.x[li][b];
                        xvx_scaled += reg.x[li][a] * reg.vcov[a][b] * reg.x[li][b];
                    }
                }
                let h = (wi * q_i).clamp(0.0, 1.0);
                let lambda = if fixedonly || reg.model != MetaModel::Random {
                    0.0
                } else {
                    reg.tau2 * wi
                };
                let lambda_se = if se_marginal { 0.0 } else { lambda };
                let v_star_se = if se_marginal { vi + reg.tau2 } else { v_star };
                let u_hat = lambda * (reg.y[li] - xb);
                let resid_scale = if reg.model != MetaModel::Random && reg.multiplicative {
                    reg.phi
                } else {
                    1.0
                };
                let se_u_diag = lambda * (v_star - q_i).max(0.0).sqrt();
                let se_u_comp = (reg.tau2 - lambda * lambda * (v_star - q_i)).max(0.0).sqrt();
                let se_u_out = if reses_diag { se_u_diag } else { se_u_comp };
                let se_fit = ((lambda_se * lambda_se * v_star_se)
                    + (1.0 - lambda_se * lambda_se) * q_i)
                    .max(0.0)
                    .sqrt();
                let se_res = ((1.0 - lambda_se)
                    * (1.0 - lambda_se)
                    * (resid_scale * (v_star_se - q_i)).max(0.0))
                .sqrt();
                vals[ri] = match stat {
                    "xb" => xb,
                    "stdp" => xvx_scaled.max(0.0).sqrt(),
                    "fitted" => xb + u_hat,
                    "residuals" => reg.y[li] - (xb + u_hat),
                    "hat" => h,
                    "rstandard" => {
                        let denom = (resid_scale * v_star * (1.0 - h).max(1e-12)).sqrt();
                        (reg.y[li] - xb) / denom
                    }
                    "reffects" => u_hat,
                    "reses" => se_u_out,
                    _ => xb,
                };
                se_vals[ri] = match stat {
                    "fitted" => se_fit,
                    "residuals" => se_res,
                    _ => se_u_out,
                };
            }
            let ds = self.dataset.as_mut().unwrap();
            set_or_replace_num_var(ds, &varlist[0], VariableType::Double, stat, vals)?;
            if stat == "reffects" {
                if let Some(sev) = reses_var_opt {
                    set_or_replace_num_var(ds, &sev, VariableType::Double, "reses", se_vals)?;
                }
            } else if matches!(stat, "fitted" | "residuals") {
                if let Some(sev) = se_var_opt {
                    set_or_replace_num_var(ds, &sev, VariableType::Double, "se", se_vals)?;
                }
            }
            self.data_changed = true;
            return Ok(());
        }

        if cmd == "meta meregress" || cmd == "meta multilevel" {
            reject_unknown_opts(
                &opts,
                &[
                    ("xb", 2), ("stdp", 4), ("fitted", 3), ("residuals", 3),
                    ("rstandard", 6), ("reffects", 4), ("reses", 5), ("fixedonly", 5),
                ],
                &[("reses", 5), ("relevel", 5), ("rl", 2)],
            )?;
            let res = self
                .last_meta_me
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let fixedonly = opts.iter().any(|o| opt_flag(o, "fixedonly", 5));
            let has_reffects = opts.iter().any(|o| opt_flag(o, "reffects", 4));
            let reses_opt = opts.iter().find_map(|o| opt_paren(o, "reses", 5));
            let reses_flag = opts.iter().any(|o| opt_flag(o, "reses", 5));
            let stat = if has_reffects {
                "reffects"
            } else if reses_flag || reses_opt.is_some() {
                "reses"
            } else if opts.iter().any(|o| opt_flag(o, "stdp", 4)) {
                "stdp"
            } else if opts.iter().any(|o| opt_flag(o, "fitted", 3)) {
                "fitted"
            } else if opts.iter().any(|o| opt_flag(o, "rstandard", 6)) {
                "rstandard"
            } else if opts.iter().any(|o| opt_flag(o, "residuals", 3)) {
                "residuals"
            } else {
                "xb"
            };
            let (reses_vars_opt, diagnostic) = if let Some(ref ro) = reses_opt {
                let (rv_s, rsub) = split_comma(ro);
                let diag = rsub.to_ascii_lowercase().contains("diag");
                let rvs = split_names(rv_s.trim());
                let rvs_opt = if rvs.is_empty()
                    || (rvs.len() == 1
                        && matches!(rvs[0].to_ascii_lowercase().as_str(), "diagnostic" | "comparative"))
                {
                    None
                } else {
                    Some(rvs)
                };
                (rvs_opt, diag || rv_s.to_ascii_lowercase().contains("diag"))
            } else {
                (None, false)
            };
            let relevel_idx = if let Some(nm) = opts
                .iter()
                .find_map(|o| opt_paren(o, "relevel", 5).or_else(|| opt_paren(o, "rl", 2)))
            {
                let nt = nm.trim();
                Some(
                    res.levels
                        .iter()
                        .position(|l| l.var_name == nt)
                        .ok_or_else(|| rc_err(198, format!("level {nt} not found")))?,
                )
            } else {
                None
            };

            if stat == "reffects" || stat == "reses" {
                // Build flat list of (level_idx, col_idx) slots matching Stata ordering
                let slots: Vec<(usize, usize)> = if let Some(tl) = relevel_idx {
                    (0..res.levels[tl].dim()).map(|j| (tl, j)).collect()
                } else {
                    let mut v = Vec::new();
                    for (l, lvl) in res.levels.iter().enumerate() {
                        for j in 0..lvl.dim() {
                            v.push((l, j));
                        }
                    }
                    v
                };
                let targets = expand_stub_vars(&varlist, slots.len());
                let se_targets = reses_vars_opt.map(|rv| expand_stub_vars(&rv, slots.len()));
                let ds = self.dataset.as_mut().unwrap();
                for (si, &(l, j)) in slots.iter().enumerate() {
                    let lvl = &res.levels[l];
                    if si < targets.len() {
                        let mut vals = vec![f64::NAN; n_all];
                        for (li, &ri) in res.obs_indices.iter().enumerate() {
                            if !mask[ri] { continue; }
                            let g = lvl.group_idx[li];
                            vals[ri] = if stat == "reffects" {
                                res.reffects[l][g][j]
                            } else if diagnostic {
                                res.reses_diag[l][g][j]
                            } else {
                                res.reses_comp[l][g][j]
                            };
                        }
                        set_or_replace_num_var(ds, &targets[si], VariableType::Double, stat, vals)?;
                    }
                    if let Some(ref st) = se_targets {
                        if si < st.len() {
                            let mut svals = vec![f64::NAN; n_all];
                            for (li, &ri) in res.obs_indices.iter().enumerate() {
                                if !mask[ri] { continue; }
                                let g = lvl.group_idx[li];
                                svals[ri] = if diagnostic {
                                    res.reses_diag[l][g][j]
                                } else {
                                    res.reses_comp[l][g][j]
                                };
                            }
                            set_or_replace_num_var(ds, &st[si], VariableType::Double, "reses", svals)?;
                        }
                    }
                }
                self.data_changed = true;
                return Ok(());
            }

            let mut vals = vec![f64::NAN; n_all];
            for (li, &ri) in res.obs_indices.iter().enumerate() {
                if !mask[ri] { continue; }
                let mut xb = 0.0;
                for j in 0..res.p {
                    xb += res.x[li][j] * res.beta[j];
                }
                let mut u_sum = 0.0;
                if !fixedonly {
                    for (l, lvl) in res.levels.iter().enumerate() {
                        let g = lvl.group_idx[li];
                        for j in 0..lvl.dim() {
                            u_sum += lvl.z_cols[j][li] * res.reffects[l][g][j];
                        }
                    }
                }
                let mut xvx = 0.0;
                for a in 0..res.p {
                    for b in 0..res.p {
                        xvx += res.x[li][a] * res.v_beta[a][b] * res.x[li][b];
                    }
                }
                vals[ri] = match stat {
                    "xb" => xb,
                    "stdp" => xvx.max(0.0).sqrt(),
                    "fitted" => xb + u_sum,
                    "residuals" => res.y[li] - (xb + u_sum),
                    "rstandard" => (res.y[li] - (xb + u_sum)) / res.v[li].max(1e-12).sqrt(),
                    _ => xb,
                };
            }
            let ds = self.dataset.as_mut().unwrap();
            set_or_replace_num_var(ds, &varlist[0], VariableType::Double, stat, vals)?;
            self.data_changed = true;
            return Ok(());
        }

        if cmd == "meta mvregress" {
            reject_unknown_opts(
                &opts,
                &[
                    ("xb", 2), ("stdp", 4), ("fitted", 3), ("residuals", 3),
                    ("rstandard", 6), ("reffects", 4), ("reses", 5), ("fixedonly", 5),
                ],
                &[("reses", 5), ("equation", 2), ("depvar", 3)],
            )?;
            let res = self
                .last_meta_mv
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let fixedonly = opts.iter().any(|o| opt_flag(o, "fixedonly", 5));
            let has_reffects = opts.iter().any(|o| opt_flag(o, "reffects", 4));
            let reses_opt = opts.iter().find_map(|o| opt_paren(o, "reses", 5));
            let reses_flag = opts.iter().any(|o| opt_flag(o, "reses", 5));
            let stat = if has_reffects {
                "reffects"
            } else if reses_flag || reses_opt.is_some() {
                "reses"
            } else if opts.iter().any(|o| opt_flag(o, "stdp", 4)) {
                "stdp"
            } else if opts.iter().any(|o| opt_flag(o, "fitted", 3)) {
                "fitted"
            } else if opts.iter().any(|o| opt_flag(o, "rstandard", 6)) {
                "rstandard"
            } else if opts.iter().any(|o| opt_flag(o, "residuals", 3)) {
                "residuals"
            } else {
                "xb"
            };
            let (reses_vars_opt, mv_diag) = if let Some(ref ro) = reses_opt {
                let (rv_s, rsub) = split_comma(ro);
                let diag = rsub.to_ascii_lowercase().contains("diag")
                    || rv_s.to_ascii_lowercase().contains("diag");
                let rvs = split_names(rv_s.trim());
                let rvs_opt = if rvs.is_empty()
                    || (rvs.len() == 1
                        && matches!(rvs[0].to_ascii_lowercase().as_str(), "diagnostic" | "comparative"))
                {
                    None
                } else {
                    Some(rvs)
                };
                (rvs_opt, diag)
            } else {
                (None, false)
            };
            let dv_idx = if let Some(v) = opts
                .iter()
                .find_map(|o| opt_paren(o, "equation", 2).or_else(|| opt_paren(o, "depvar", 3)))
            {
                let vt = v.trim();
                if let Some(num_s) = vt.strip_prefix('#') {
                    let n: usize = num_s
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid equation({vt})")))?;
                    if n == 0 || n > res.d {
                        return Err(rc_err(
                            198,
                            format!("equation {vt} out of range (1..={})", res.d),
                        ));
                    }
                    Some(n - 1)
                } else if let Ok(n) = vt.parse::<usize>() {
                    if n == 0 || n > res.d {
                        return Err(rc_err(
                            198,
                            format!("equation {vt} out of range (1..={})", res.d),
                        ));
                    }
                    Some(n - 1)
                } else {
                    Some(
                        res.depvars
                            .iter()
                            .position(|nm| nm == vt)
                            .ok_or_else(|| rc_err(111, format!("equation {vt} not found")))?,
                    )
                }
            } else {
                None
            };

            if stat == "reffects" || stat == "reses" {
                let (re_pairs, se_pairs): (Vec<(usize, String)>, Vec<(usize, String)>) =
                    if let Some(eq) = dv_idx {
                        let se_p = reses_vars_opt
                            .and_then(|rv| rv.into_iter().next().map(|nm| vec![(eq, nm)]))
                            .unwrap_or_default();
                        (vec![(eq, varlist[0].clone())], se_p)
                    } else {
                        let re_p = expand_stub_vars(&varlist, res.d)
                            .into_iter()
                            .take(res.d)
                            .enumerate()
                            .collect();
                        let se_p = reses_vars_opt
                            .map(|rv| {
                                expand_stub_vars(&rv, res.d)
                                    .into_iter()
                                    .take(res.d)
                                    .enumerate()
                                    .collect()
                            })
                            .unwrap_or_default();
                        (re_p, se_p)
                    };
                let ds = self.dataset.as_mut().unwrap();
                for (j, target_name) in re_pairs {
                    let mut vals = vec![f64::NAN; n_all];
                    for (si, st) in res.studies.iter().enumerate() {
                        if !mask[st.orig_idx] {
                            continue;
                        }
                        vals[st.orig_idx] = if stat == "reffects" {
                            res.blups[si][j]
                        } else if mv_diag {
                            res.blup_ses_diag[si][j]
                        } else {
                            res.blup_ses[si][j]
                        };
                    }
                    set_or_replace_num_var(ds, &target_name, VariableType::Double, stat, vals)?;
                }
                for (j, se_name) in se_pairs {
                    let mut svals = vec![f64::NAN; n_all];
                    for (si, st) in res.studies.iter().enumerate() {
                        if !mask[st.orig_idx] {
                            continue;
                        }
                        svals[st.orig_idx] = if mv_diag {
                            res.blup_ses_diag[si][j]
                        } else {
                            res.blup_ses[si][j]
                        };
                    }
                    set_or_replace_num_var(ds, &se_name, VariableType::Double, "reses", svals)?;
                }
                self.data_changed = true;
                return Ok(());
            }

            let eq_targets: Vec<(usize, String)> = if let Some(eq) = dv_idx {
                vec![(eq.min(res.d - 1), varlist[0].clone())]
            } else if varlist.len() > 1 || (varlist.len() == 1 && varlist[0].ends_with('*')) {
                let expanded = expand_stub_vars(&varlist, res.d);
                expanded.into_iter().take(res.d).enumerate().collect()
            } else {
                vec![(0, varlist[0].clone())]
            };
            let ds = self.dataset.as_mut().unwrap();
            for (eq, tname) in eq_targets {
                let mut vals = vec![f64::NAN; n_all];
                for (si, st) in res.studies.iter().enumerate() {
                    if !mask[st.orig_idx] { continue; }
                    let off = eq * res.p;
                    let mut xb = 0.0;
                    for c in 0..res.p {
                        xb += st.x[c] * res.beta[off + c];
                    }
                    let u = if fixedonly { 0.0 } else { res.blups[si][eq] };
                    let mut xvx = 0.0;
                    for a in 0..res.p {
                        for b in 0..res.p {
                            xvx += st.x[a] * res.v_beta[off + a][off + b] * st.x[b];
                        }
                    }
                    vals[st.orig_idx] = match stat {
                        "xb" => xb,
                        "stdp" => xvx.max(0.0).sqrt(),
                        "fitted" => xb + u,
                        "residuals" => {
                            if let Some(pos) = st.obs.iter().position(|&o| o == eq) {
                                st.y[pos] - (xb + u)
                            } else {
                                f64::NAN
                            }
                        }
                        "rstandard" => {
                            if let Some(pos) = st.obs.iter().position(|&o| o == eq) {
                                (st.y[pos] - (xb + u)) / st.s[pos][pos].max(1e-12).sqrt()
                            } else {
                                f64::NAN
                            }
                        }
                        _ => xb,
                    };
                }
                set_or_replace_num_var(ds, &tname, VariableType::Double, stat, vals)?;
            }
            self.data_changed = true;
            return Ok(());
        }
        Err(rc_err(301, format!("predict not supported after {cmd}")))
    }
}

fn expand_stub_vars(varlist: &[String], count: usize) -> Vec<String> {
    if varlist.len() == 1 && varlist[0].ends_with('*') {
        let prefix = varlist[0].trim_end_matches('*');
        (1..=count).map(|i| format!("{prefix}{i}")).collect()
    } else {
        varlist.to_vec()
    }
}

fn assign_nested_group_ids(levels: &mut [ReLevelSpec], n: usize) {
    let mut parent_keys: Vec<String> = vec![String::new(); n];
    for lvl in levels.iter_mut() {
        let mut map: HashMap<String, usize> = HashMap::new();
        let mut gidx = Vec::with_capacity(n);
        let mut glabels = Vec::new();
        let mut new_keys = Vec::with_capacity(n);
        for i in 0..n {
            let key = if parent_keys[i].is_empty() {
                lvl.raw_ids[i].clone()
            } else {
                format!("{}\x1f{}", parent_keys[i], lvl.raw_ids[i])
            };
            let id = *map.entry(key.clone()).or_insert_with(|| {
                let id = glabels.len();
                glabels.push(lvl.raw_ids[i].clone());
                id
            });
            gidx.push(id);
            new_keys.push(key);
        }
        lvl.n_groups = glabels.len();
        lvl.group_idx = gidx;
        lvl.group_labels = glabels;
        parent_keys = new_keys;
    }
}

fn group_counts_summary(group_idx: &[usize], n_groups: usize) -> (usize, f64, usize) {
    if n_groups == 0 {
        return (0, 0.0, 0);
    }
    let mut counts = vec![0usize; n_groups];
    for &g in group_idx {
        if g < n_groups {
            counts[g] += 1;
        }
    }
    let mn = *counts.iter().min().unwrap_or(&0);
    let mx = *counts.iter().max().unwrap_or(&0);
    let sum: usize = counts.iter().sum();
    (mn, (sum as f64) / (n_groups as f64), mx)
}

fn cov_to_corr(mat: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let q = mat.len();
    let mut out = vec![vec![0.0_f64; q]; q];
    for i in 0..q {
        for j in 0..q {
            if i == j {
                out[i][j] = 1.0;
            } else {
                let d = (mat[i][i] * mat[j][j]).max(1e-18).sqrt();
                out[i][j] = mat[i][j] / d;
            }
        }
    }
    out
}

fn print_labeled_mat(names: &[String], mat: &[Vec<f64>]) {
    let q = names.len();
    print!("{:>13} |", "");
    for nm in names {
        print!("  {:>10}", nm);
    }
    println!();
    print!("--------------+");
    for _ in 0..q {
        print!("------------");
    }
    println!();
    for i in 0..q {
        print!("{:>13} |", names[i]);
        for j in 0..=i {
            print!("  {:>10.7}", mat[i][j]);
        }
        println!();
    }
}
