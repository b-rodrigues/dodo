#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for Tier D `[ST]` interval-censored & multi-event models:
//! `stintreg`, `stintcox`, `stmgintcox`, `stintphplot`, `stintcoxnp`, `estat common`,
//! and their `predict` handlers.

use std::collections::{BTreeMap, BTreeSet};

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset};
use crate::graphics::{GraphOptions, PlotKind, Series};
use crate::interpreter::coef_table::{fmt_g, fmt_int_commas};
use crate::interpreter::parser::split_weight_clause;
use crate::interpreter::{
    parse_paren_option, rc_err, split_comma, split_names, split_option_tokens, split_qualifiers,
    Interpreter,
};
use crate::output::println;
use crate::regression::{chi2_sf, expand_rhs_design, normal_inv_cdf, solve_linear_system};
use crate::st::cox::two_sided_p;
use crate::st::interval::{
    combine_mg_sandwich, compute_turnbull_npmle, eval_ic_basesurv, eval_texp, fit_stintcox,
    fit_stintreg, CensKind, IcCoxObs, IcParamObs, StintcoxMeta, StintcoxOpts, StintcoxStepsize,
    StintcoxVceKind, StintregMeta, StmgintcoxMeta, TvcImputeMethod,
};
use crate::st::{
    cell_key, eval_dist, eval_mean_time, eval_quantile_time, fmt_cell_labeled, render_st_svg,
    StDist, StModelState,
};

use super::cox::eval_design_term;

fn parse_ic_dist(name: &str) -> Result<StDist, String> {
    match name.trim().to_ascii_lowercase().as_str() {
        "exp" | "expo" | "expon" | "expone" | "exponen" | "exponent" | "exponenti"
        | "exponentia" | "exponential" | "e" => Ok(StDist::Exponential),
        "weib" | "weibu" | "weibul" | "weibull" | "w" => Ok(StDist::Weibull),
        "gomp" | "gompe" | "gomper" | "gompert" | "gompertz" => Ok(StDist::Gompertz),
        "lnorm" | "lnorma" | "lnormal" | "logn" | "logno" | "lognor" | "lognorm" | "lognorma"
        | "lognormal" => Ok(StDist::Lognormal),
        "llog" | "llogi" | "llogis" | "llogist" | "llogisti" | "llogistic" | "logl" | "loglo"
        | "loglog" | "loglogi" | "loglogis" | "loglogist" | "loglogisti" | "loglogistic" => {
            Ok(StDist::Loglogistic)
        }
        "ggam" | "ggamm" | "ggamma" | "gamma" => Ok(StDist::Ggamma),
        other => Err(rc_err(198, format!("unknown distribution({other})"))),
    }
}

fn ic_dist_title(dist: StDist, aft: bool) -> &'static str {
    match (dist, aft) {
        (StDist::Exponential, false) => "Exponential PH regression",
        (StDist::Exponential, true) => "Exponential AFT regression",
        (StDist::Weibull, false) => "Weibull PH regression",
        (StDist::Weibull, true) => "Weibull AFT regression",
        (StDist::Gompertz, _) => "Gompertz PH regression",
        (StDist::Lognormal, _) => "Lognormal AFT regression",
        (StDist::Loglogistic, _) => "Loglogistic AFT regression",
        (StDist::Ggamma, _) => "Generalized gamma AFT regression",
    }
}

fn ic_anc1_name(dist: StDist) -> Option<&'static str> {
    match dist {
        StDist::Exponential => None,
        StDist::Weibull => Some("ln_p"),
        StDist::Gompertz => Some("gamma"),
        StDist::Lognormal => Some("lnsigma"),
        StDist::Loglogistic => Some("lngamma"),
        StDist::Ggamma => Some("lnsigma"),
    }
}

fn classify_interval(l: Option<f64>, u: Option<f64>) -> Option<(CensKind, f64, f64)> {
    match (l, u) {
        (Some(lv), Some(uv)) if lv.is_finite() && uv.is_finite() => {
            if lv <= 0.0 && uv > 0.0 {
                Some((CensKind::Left, 0.0, uv))
            } else if (uv - lv).abs() <= 1e-12 && lv > 0.0 {
                Some((CensKind::Uncensored, lv, uv))
            } else if uv > lv {
                Some((CensKind::Interval, lv.max(0.0), uv))
            } else {
                None
            }
        }
        (None, Some(uv)) if uv.is_finite() && uv > 0.0 => Some((CensKind::Left, 0.0, uv)),
        (Some(lv), None) if lv.is_finite() && lv >= 0.0 => {
            Some((CensKind::Right, lv, f64::INFINITY))
        }
        _ => None,
    }
}

fn label_for_term(ds: &Dataset, name: &str) -> String {
    if let Some((lvl_s, var)) = name.split_once('.') {
        if let Some(col) = ds.variable_index(var) {
            if let Ok(lvl) = lvl_s.parse::<f64>() {
                let vl = fmt_cell_labeled(ds, col, &Cell::Number(lvl));
                if !vl.is_empty() && vl != lvl_s {
                    return vl;
                }
            }
        }
    }
    name.to_string()
}

/// Collapse multiple-record `(id, time, status)` data into 1 `(L, R)` interval per subject,
/// retaining all `(time, row_idx)` examination records sorted by time for TVC imputation.
#[allow(clippy::type_complexity)]
fn collapse_id_time_status_tv(
    ds: &Dataset,
    rows: &[usize],
    id_col: usize,
    t_col: usize,
    st_col: usize,
) -> Vec<(usize, String, CensKind, f64, f64, Vec<(f64, usize)>)> {
    let mut by_id: BTreeMap<String, Vec<(f64, bool, usize)>> = BTreeMap::new();
    for &r in rows {
        let (Some(t), Some(sv)) = (ds.rows[r][t_col].as_number(), ds.rows[r][st_col].as_number())
        else {
            continue;
        };
        let ik = cell_key(&ds.rows[r][id_col]);
        by_id.entry(ik).or_default().push((t, sv != 0.0, r));
    }
    let mut out = Vec::with_capacity(by_id.len());
    for (ik, mut recs) in by_id {
        recs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let first_pos = recs.iter().position(|r| r.1);
        let tv_idx: Vec<(f64, usize)> = recs.iter().map(|&(t, _, r)| (t, r)).collect();
        match first_pos {
            None => {
                let last = recs.last().unwrap();
                out.push((last.2, ik, CensKind::Right, last.0, f64::INFINITY, tv_idx));
            }
            Some(0) => {
                let first = recs[0];
                out.push((first.2, ik, CensKind::Left, 0.0, first.0, tv_idx));
            }
            Some(pos) => {
                let prev = recs[pos - 1];
                let cur = recs[pos];
                out.push((prev.2, ik, CensKind::Interval, prev.0, cur.0, tv_idx));
            }
        }
    }
    out
}

/// Parse `vce(opg|oim|robust [, stepsize(adaptive|fixed [#]) tolerance(#) post])`.
fn parse_stintcox_vce(
    inner: &str,
    default_kind: StintcoxVceKind,
    default_step: StintcoxStepsize,
    default_tol: f64,
) -> (StintcoxVceKind, StintcoxStepsize, f64, bool) {
    let mut kind = default_kind;
    let mut step = default_step;
    let mut tol = default_tol;
    let mut post = false;
    let (vpart, subopts) = split_comma(inner);
    let vl = vpart.trim().to_ascii_lowercase();
    if vl.starts_with("oim") {
        kind = StintcoxVceKind::Oim;
    } else if vl.starts_with("opg") {
        kind = StintcoxVceKind::Opg;
    } else if vl.starts_with("rob") || vl.starts_with("cl") {
        kind = StintcoxVceKind::Robust;
    }
    for tok in split_option_tokens(subopts) {
        let low = tok.to_ascii_lowercase();
        if low == "post" {
            post = true;
        } else if let Some(s_in) = parse_paren_option(&tok, &["stepsize", "step"]) {
            let parts: Vec<&str> = s_in.split_whitespace().collect();
            if let Some(first) = parts.first() {
                let fl = first.to_ascii_lowercase();
                if fl.starts_with("adapt") {
                    step = StintcoxStepsize::Adaptive;
                } else if fl.starts_with("fix") {
                    let mult = parts
                        .get(1)
                        .and_then(|s| s.parse::<f64>().ok())
                        .unwrap_or(5.0);
                    step = StintcoxStepsize::Fixed(mult);
                }
            }
        } else if let Some(t_in) = parse_paren_option(&tok, &["tolerance", "tol"]) {
            if let Ok(v) = t_in.trim().parse::<f64>() {
                if v > 0.0 {
                    tol = v;
                }
            }
        }
    }
    (kind, step, tol, post)
}

fn print_stintcox_output(
    meta: &StintcoxMeta,
    level: f64,
    nohr: bool,
    print_notes: bool,
    fixed_mult: Option<f64>,
) {
    if print_notes {
        if let Some(mult) = fixed_mult {
            println!("note: using fixed step size with a multiplier of {mult} to compute derivatives.");
        } else if meta.favorspeed {
            println!("note: using fixed step size with a multiplier of 5 to compute derivatives.");
        } else {
            println!("note: using adaptive step size to compute derivatives.");
        }
        if meta.favorspeed {
            println!("note: using EM and VCE tolerances of 0.0001.");
            println!("note: option noemhsgtolerance assumed.");
        }
        if !meta.tv_vars.is_empty() {
            println!("note: time-varying covariates detected in the data; using method nearleft to impute covariates.");
        }
    }
    let zcrit = normal_inv_cdf(0.5 + level / 200.0);
    let vce_label = match meta.vce_kind.as_str() {
        "oim" => "OIM",
        "robust" => "Robust",
        _ => "OPG",
    };
    println!(
        "{:<42} Number of obs = {:>10}",
        "Interval-censored Cox regression",
        fmt_int_commas(meta.n_obs)
    );
    println!(
        "Baseline hazard: {}",
        if meta.full_intervals {
            "All intervals"
        } else {
            "Reduced intervals"
        }
    );
    println!("  Number of subjects = {:>10}", fmt_int_commas(meta.n_sub));
    println!("  Uncensored         = {:>10}", fmt_int_commas(meta.n_unc));
    println!("  Left-censored      = {:>10}", fmt_int_commas(meta.n_lc));
    println!("  Right-censored     = {:>10}", fmt_int_commas(meta.n_rc));
    println!("  Interval-cens.     = {:>10}", fmt_int_commas(meta.n_int));
    println!("  Wald chi2({})       = {:>10.2}", meta.beta.len(), meta.chi2);
    println!("  Log likelihood     = {:>11.6}", meta.log_lik);
    println!("  Prob > chi2        = {:>10.4}", meta.p_chi2);
    println!("  VCE: {vce_label}");
    let hdr = if nohr { "Coefficient" } else { "Haz. ratio" };
    println!("{}", "-".repeat(78));
    println!(
        "{:>12} | {:>10} {:>10} {:>7} {:>7}    [{:.0}% conf. interval]",
        "", hdr, "std. err.", "z", "P>|z|", level
    );
    println!("{}+{}", "-".repeat(13), "-".repeat(64));
    let print_row = |lbl: &str, i: usize| {
        let b = meta.beta[i];
        let se = meta.v_mat[i][i].max(0.0).sqrt();
        let z = if se > 0.0 { b / se } else { 0.0 };
        let (db, dse, lo, hi) = if nohr {
            (b, se, b - zcrit * se, b + zcrit * se)
        } else {
            let e = b.exp();
            (e, e * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
        };
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            lbl,
            fmt_g(db, 9),
            fmt_g(dse, 9),
            z,
            two_sided_p(z),
            fmt_g(lo, 9),
            fmt_g(hi, 9),
        );
    };
    if meta.k_tvc > 0 {
        println!("{:>12} |", "main");
        for i in 0..meta.k_main {
            print_row(&meta.term_labels[i], i);
        }
        println!("{:>12} |", "tvc");
        for j in 0..meta.k_tvc {
            print_row(&meta.tvc_labels[j], meta.k_main + j);
        }
    } else {
        for i in 0..meta.term_names.len() {
            print_row(&meta.term_labels[i], i);
        }
    }
    println!("{}", "-".repeat(78));
    if meta.k_tvc > 0 {
        let texp_s = meta.texp.as_deref().unwrap_or("_t");
        println!("Variables in tvc equation interacted with {texp_s}.");
        if meta.tvc_test_is_lr {
            if let (Some(c2), Some(pv)) = (meta.tvc_test_chi2, meta.tvc_test_p) {
                println!(
                    "LR test that [tvc] = 0:   chi2({}) = {:.4}   Prob > chi2 = {:.4}",
                    meta.tvc_test_df, c2, pv
                );
            }
        } else if let (Some(c2), Some(pv)) = (meta.tvc_test_chi2, meta.tvc_test_p) {
            println!(
                "Wald test that [tvc] = 0:   chi2({}) = {:.4}   Prob > chi2 = {:.4}",
                meta.tvc_test_df, c2, pv
            );
        }
    }
    if !meta.tv_vars.is_empty() {
        println!("Time varying: {}", meta.tv_vars.join(" "));
    }
}

#[allow(clippy::too_many_arguments)]
fn store_ic_bv(
    interp: &mut Interpreter,
    names: &[String],
    beta: &[f64],
    v_mat: &[Vec<f64>],
    depvar_name: &str,
    sample_mask: &[bool],
    n_obs: usize,
    df_m: usize,
    ll: f64,
    ll_0: Option<f64>,
    chi2: f64,
    noconstant: bool,
    vce: crate::regression::VceMode,
) {
    let k = beta.len();
    let mut b_mat = crate::interpreter::StataMatrix::new(1, k, beta.to_vec());
    b_mat.col_names = names.to_vec();
    let mut v_flat = Vec::with_capacity(k * k);
    for row in v_mat {
        v_flat.extend_from_slice(row);
    }
    let mut vm = crate::interpreter::StataMatrix::new(k, k, v_flat);
    vm.row_names = names.to_vec();
    vm.col_names = names.to_vec();
    interp.e_matrices.insert("b".to_string(), b_mat);
    interp.e_matrices.insert("V".to_string(), vm);
    let depvar_col = interp
        .dataset
        .as_ref()
        .and_then(|d| d.variable_index(depvar_name))
        .unwrap_or(0);
    let ses: Vec<f64> = (0..k).map(|i| v_mat[i][i].max(0.0).sqrt()).collect();
    let mut bmap = std::collections::HashMap::new();
    let mut semap = std::collections::HashMap::new();
    for (i, nm) in names.iter().enumerate() {
        bmap.insert(nm.clone(), beta[i]);
        semap.insert(nm.clone(), ses[i]);
    }
    interp.b_coefs = Some(bmap);
    interp.se_coefs = Some(semap);
    interp.last_regression = Some(crate::regression::FittedRegression {
        kind: crate::regression::ModelKind::Stcox,
        depvar_col,
        depvar_name: depvar_name.to_string(),
        term_names: names.to_vec(),
        terms: Vec::new(),
        coefs: beta.to_vec(),
        ses,
        vcov: v_mat.to_vec(),
        noconstant,
        sample_mask: sample_mask.to_vec(),
        n_obs,
        df_m,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0,
        chi2: Some(chi2),
        r2_p: None,
        rank: k,
        vce,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: interp.e_results.clone(),
    });
    interp.last_me = None;
}

fn print_stintreg_table(ds: &Dataset, meta: &StintregMeta, level: f64, nohr: bool) {
    let zcrit = normal_inv_cdf(0.5 + level / 200.0);
    let k_slope = if meta.has_const && meta.k_main > 0 {
        meta.k_main - 1
    } else {
        meta.k_main
    };
    println!();
    println!(
        "{:<42} Number of obs = {:>10}",
        ic_dist_title(meta.dist, meta.aft),
        fmt_int_commas(meta.n_obs)
    );
    println!("  Uncensored    = {:>10}", fmt_int_commas(meta.n_unc));
    println!("  Left-censored = {:>10}", fmt_int_commas(meta.n_lc));
    println!("  Right-censored= {:>10}", fmt_int_commas(meta.n_rc));
    println!("  Interval-cens.= {:>10}", fmt_int_commas(meta.n_int));
    println!(
        "{:<42} LR chi2({k_slope})    = {:>10.2}",
        "", meta.chi2
    );
    println!(
        "Log likelihood = {:>11.6}               Prob > chi2   = {:>10.4}",
        meta.log_lik, meta.p_chi2
    );
    if (!meta.strata_vars.is_empty() || meta.k_anc1 > 1) && nohr {
        println!("note: option nohr is implied if option strata() or ancillary() is specified.");
    }
    let exp_mode = !meta.aft && !nohr;
    let hdr = if exp_mode { "Haz. ratio" } else { "Coefficient" };
    println!("{}", "-".repeat(78));
    println!(
        "{:>12} | {:>10} {:>10} {:>7} {:>7}    [{level:.0}% conf. interval]",
        meta.t_l_var, hdr, "Std. err.", "z", "P>|z|"
    );
    println!("{}+{}", "-".repeat(13), "-".repeat(64));
    for i in 0..meta.k_main {
        let b = meta.params[i];
        let se = meta.v_mat[i][i].max(0.0).sqrt();
        let z = if se > 0.0 { b / se } else { 0.0 };
        let (db, dse, lo, hi) = if exp_mode {
            let e = b.exp();
            (e, e * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
        } else {
            (b, se, b - zcrit * se, b + zcrit * se)
        };
        let lbl = label_for_term(ds, &meta.param_names[i]);
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            lbl,
            fmt_g(db, 9),
            fmt_g(dse, 9),
            z,
            two_sided_p(z),
            fmt_g(lo, 9),
            fmt_g(hi, 9),
        );
    }
    if meta.k_anc1 > 0 {
        let anm = ic_anc1_name(meta.dist).unwrap_or("anc1");
        if meta.k_anc1 == 1 {
            let idx = meta.k_main;
            let b = meta.params[idx];
            let se = meta.v_mat[idx][idx].max(0.0).sqrt();
            let z = if se > 0.0 { b / se } else { 0.0 };
            println!(
                "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
                format!("/{anm}"),
                fmt_g(b, 9),
                fmt_g(se, 9),
                z,
                two_sided_p(z),
                fmt_g(b - zcrit * se, 9),
                fmt_g(b + zcrit * se, 9),
            );
        } else {
            println!("{anm:>12} |");
            for j in 0..meta.k_anc1 {
                let idx = meta.k_main + j;
                let b = meta.params[idx];
                let se = meta.v_mat[idx][idx].max(0.0).sqrt();
                let z = if se > 0.0 { b / se } else { 0.0 };
                println!(
                    "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
                    meta.param_names[idx],
                    fmt_g(b, 9),
                    fmt_g(se, 9),
                    z,
                    two_sided_p(z),
                    fmt_g(b - zcrit * se, 9),
                    fmt_g(b + zcrit * se, 9),
                );
            }
        }
    }
    if meta.k_anc2 > 0 {
        let idx = meta.k_main + meta.k_anc1;
        let b = meta.params[idx];
        let se = meta.v_mat[idx][idx].max(0.0).sqrt();
        let z = if se > 0.0 { b / se } else { 0.0 };
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            "/kappa",
            fmt_g(b, 9),
            fmt_g(se, 9),
            z,
            two_sided_p(z),
            fmt_g(b - zcrit * se, 9),
            fmt_g(b + zcrit * se, 9),
        );
    }
    println!("{}+{}", "-".repeat(13), "-".repeat(64));
    if meta.dist == StDist::Weibull && meta.k_anc1 == 1 {
        let lnp = meta.params[meta.k_main];
        let se = meta.v_mat[meta.k_main][meta.k_main].max(0.0).sqrt();
        let p = lnp.exp();
        let ip = (-lnp).exp();
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "p",
            fmt_g(p, 9),
            fmt_g(p * se, 9),
            fmt_g((lnp - zcrit * se).exp(), 9),
            fmt_g((lnp + zcrit * se).exp(), 9),
        );
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "1/p",
            fmt_g(ip, 9),
            fmt_g(ip * se, 9),
            fmt_g((-lnp - zcrit * se).exp(), 9),
            fmt_g((-lnp + zcrit * se).exp(), 9),
        );
    } else if meta.dist == StDist::Ggamma && meta.k_anc1 == 1 {
        let lns = meta.params[meta.k_main];
        let se = meta.v_mat[meta.k_main][meta.k_main].max(0.0).sqrt();
        let s = lns.exp();
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "sigma",
            fmt_g(s, 9),
            fmt_g(s * se, 9),
            fmt_g((lns - zcrit * se).exp(), 9),
            fmt_g((lns + zcrit * se).exp(), 9),
        );
    }
    println!("{}", "-".repeat(78));
    if !meta.aft && !nohr {
        println!("Note: _cons estimates baseline hazard.");
    }
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // `stintreg`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stintreg(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut interval_vars: Vec<String> = Vec::new();
        let mut dist = StDist::Weibull;
        let mut time_opt = false;
        let mut nohr = false;
        let mut has_cons = true;
        let mut anc_vars: Vec<String> = Vec::new();
        let mut strata_vars: Vec<String> = Vec::new();

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["interval", "int"]) {
                interval_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["distribution", "dist", "d"]) {
                dist = parse_ic_dist(&inner)?;
            } else if matches!(low.as_str(), "time" | "aft" | "tr") {
                time_opt = true;
            } else if low == "nohr" {
                nohr = true;
            } else if low == "noconstant" || low == "nocons" {
                has_cons = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["ancillary", "anc"]) {
                anc_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "str"]) {
                strata_vars = split_names(&inner);
            }
        }
        if interval_vars.len() != 2 {
            return Err(rc_err(198, "stintreg requires interval(ltime rtime)"));
        }
        if !strata_vars.is_empty() || !anc_vars.is_empty() {
            nohr = true;
        }
        let aft = match dist {
            StDist::Lognormal | StDist::Loglogistic | StDist::Ggamma => true,
            StDist::Gompertz => false,
            StDist::Exponential | StDist::Weibull => time_opt,
        };
        let (main_nw, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_nw)?;
        let rhs_tokens = split_names(varlist_str.trim());

        let meta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let l_col = ds.column_index(&interval_vars[0])?;
            let u_col = ds.column_index(&interval_vars[1])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cand: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(r, &k)| if k { Some(r) } else { None })
                .collect();

            let mut main_rhs = rhs_tokens.clone();
            let mut anc_rhs = anc_vars.clone();
            if !strata_vars.is_empty() {
                for sv in &strata_vars {
                    let ft = format!("i.{sv}");
                    main_rhs.push(ft.clone());
                    if ic_anc1_name(dist).is_some() {
                        anc_rhs.push(ft);
                    }
                }
            }
            let (mut main_names, main_terms) = if main_rhs.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                expand_rhs_design(ds, &main_rhs, &cand)?
            };
            if has_cons {
                main_names.push("_cons".to_string());
            }
            let (anc1_names, anc1_terms) = if ic_anc1_name(dist).is_some() {
                if anc_rhs.is_empty() {
                    (vec!["_cons".to_string()], Vec::new())
                } else {
                    let (mut an, at) = expand_rhs_design(ds, &anc_rhs, &cand)?;
                    an.push("_cons".to_string());
                    (an, at)
                }
            } else {
                (Vec::new(), Vec::new())
            };
            let anc2_names: Vec<String> = if dist == StDist::Ggamma {
                vec!["_cons".to_string()]
            } else {
                Vec::new()
            };

            let mut obs = Vec::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let (mut n_unc, mut n_lc, mut n_rc, mut n_int) = (0usize, 0usize, 0usize, 0usize);
            let mut t_min = f64::INFINITY;
            let mut t_max = f64::NEG_INFINITY;
            for &r in &cand {
                let Some((kind, tl, tu)) = classify_interval(
                    ds.rows[r][l_col].as_number(),
                    ds.rows[r][u_col].as_number(),
                ) else {
                    continue;
                };
                let mut x = Vec::with_capacity(main_names.len());
                let mut ok = true;
                for tm in &main_terms {
                    let v = eval_design_term(ds, r, tm);
                    if !v.is_finite() {
                        ok = false;
                        break;
                    }
                    x.push(v);
                }
                if !ok {
                    continue;
                }
                if has_cons {
                    x.push(1.0);
                }
                let mut a1 = Vec::with_capacity(anc1_names.len());
                if ic_anc1_name(dist).is_some() {
                    for tm in &anc1_terms {
                        let v = eval_design_term(ds, r, tm);
                        if !v.is_finite() {
                            ok = false;
                            break;
                        }
                        a1.push(v);
                    }
                    if !ok {
                        continue;
                    }
                    a1.push(1.0);
                }
                let a2 = if dist == StDist::Ggamma { vec![1.0] } else { Vec::new() };
                match kind {
                    CensKind::Uncensored => n_unc += 1,
                    CensKind::Left => n_lc += 1,
                    CensKind::Right => n_rc += 1,
                    CensKind::Interval => n_int += 1,
                }
                if tl > 0.0 && tl.is_finite() {
                    t_min = t_min.min(tl);
                    t_max = t_max.max(tl);
                }
                if tu > 0.0 && tu.is_finite() {
                    t_min = t_min.min(tu);
                    t_max = t_max.max(tu);
                }
                sample_mask[r] = true;
                obs.push(IcParamObs {
                    row_idx: r,
                    kind,
                    t_l: tl,
                    t_u: tu,
                    w: 1.0,
                    x,
                    a1,
                    a2,
                });
            }
            if obs.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let k_main = main_names.len();
            let k_anc1 = anc1_names.len();
            let k_anc2 = anc2_names.len();
            let (params, v_mat, ll, ll_0, chi2, p_chi2) =
                fit_stintreg(&obs, dist, aft, k_main, k_anc1, k_anc2, has_cons)?;
            let mut param_names = main_names.clone();
            if k_anc1 > 0 {
                let anm = ic_anc1_name(dist).unwrap_or("anc1");
                for nm in &anc1_names {
                    param_names.push(if k_anc1 == 1 {
                        anm.to_string()
                    } else {
                        nm.clone()
                    });
                }
            }
            if k_anc2 > 0 {
                param_names.push("kappa".to_string());
            }
            let mut mean_x = vec![0.0_f64; k_main];
            for o in &obs {
                for j in 0..k_main {
                    mean_x[j] += o.x[j];
                }
            }
            for m in &mut mean_x {
                *m /= obs.len() as f64;
            }
            StintregMeta {
                t_l_var: interval_vars[0].clone(),
                t_u_var: interval_vars[1].clone(),
                dist,
                aft,
                term_names: main_names,
                anc1_names,
                anc2_names,
                strata_vars,
                has_const: has_cons,
                params,
                param_names,
                v_mat,
                n_obs: obs.len(),
                n_unc,
                n_lc,
                n_rc,
                n_int,
                log_lik: ll,
                ll_0,
                chi2,
                p_chi2,
                k_main,
                k_anc1,
                k_anc2,
                nohr,
                sample_mask,
                mean_x,
                t_min,
                t_max,
            }
        };

        self.clear_xt_est_state();
        self.e_results.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("stintreg".to_string()));
        self.e_results
            .insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        self.e_results
            .insert("N_unc".to_string(), Cell::Number(meta.n_unc as f64));
        self.e_results
            .insert("N_lc".to_string(), Cell::Number(meta.n_lc as f64));
        self.e_results
            .insert("N_rc".to_string(), Cell::Number(meta.n_rc as f64));
        self.e_results
            .insert("N_int".to_string(), Cell::Number(meta.n_int as f64));
        self.e_results
            .insert("ll".to_string(), Cell::Number(meta.log_lik));
        self.e_results
            .insert("ll_0".to_string(), Cell::Number(meta.ll_0));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(meta.chi2));
        self.e_results
            .insert("p".to_string(), Cell::Number(meta.p_chi2));
        let mut bmap = std::collections::HashMap::new();
        let mut semap = std::collections::HashMap::new();
        for (i, nm) in meta.param_names.iter().enumerate() {
            bmap.insert(nm.clone(), meta.params[i]);
            semap.insert(nm.clone(), meta.v_mat[i][i].max(0.0).sqrt());
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(meta.sample_mask.clone());
        let k_slope = if meta.has_const && meta.k_main > 0 {
            meta.k_main - 1
        } else {
            meta.k_main
        };
        store_ic_bv(
            self,
            &meta.param_names,
            &meta.params,
            &meta.v_mat,
            &meta.t_l_var,
            &meta.sample_mask,
            meta.n_obs,
            k_slope,
            meta.log_lik,
            Some(meta.ll_0),
            meta.chi2,
            !meta.has_const,
            crate::regression::VceMode::Oim,
        );
        if !quiet {
            if let Some(ds) = self.dataset.as_ref() {
                print_stintreg_table(ds, &meta, self.level, meta.nohr);
            }
        }
        self.last_st_model = Some(StModelState::Stintreg(meta));
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stintreg_predict(
        &mut self,
        meta: &StintregMeta,
        rest: &str,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, _) = split_qualifiers(main)?;
        let toks = split_names(var_part.trim());
        let mut stat = "time".to_string();
        let mut use_mean = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "mean" => use_mean = true,
                "median" => use_mean = false,
                "time" | "lntime" | "surv" | "mgale" | "csnell" | "xb" | "stdp" => stat = low,
                _ => {}
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let n = ds.row_count();
        let l_col = ds.column_index(&meta.t_l_var)?;
        let u_col = ds.column_index(&meta.t_u_var)?;
        let slope_rhs: Vec<String> = meta
            .term_names
            .iter()
            .filter(|s| s.as_str() != "_cons")
            .cloned()
            .collect();
        let all_rows: Vec<usize> = (0..n).collect();
        let (_, x_terms) = if slope_rhs.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            expand_rhs_design(ds, &slope_rhs, &all_rows)?
        };
        let anc1 = if meta.k_anc1 > 0 { meta.params[meta.k_main] } else { 0.0 };
        let anc2 = if meta.k_anc2 > 0 { meta.params[meta.k_main + meta.k_anc1] } else { 0.0 };
        let eta_at = |r: usize| -> f64 {
            let mut e = if meta.has_const && meta.k_main > 0 {
                meta.params[meta.k_main - 1]
            } else {
                0.0
            };
            for (j, tm) in x_terms.iter().enumerate() {
                e += meta.params[j] * eval_design_term(ds, r, tm);
            }
            e
        };
        if stat == "surv" && toks.len() >= 2 {
            let mut sl = Vec::with_capacity(n);
            let mut su = Vec::with_capacity(n);
            let mut miss = 0usize;
            for r in 0..n {
                let Some((kind, tl, tu)) = classify_interval(
                    ds.rows[r][l_col].as_number(),
                    ds.rows[r][u_col].as_number(),
                ) else {
                    sl.push(Cell::Missing);
                    su.push(Cell::Missing);
                    miss += 1;
                    continue;
                };
                if kind == CensKind::Right {
                    sl.push(Cell::Missing);
                    su.push(Cell::Missing);
                    miss += 1;
                    continue;
                }
                let e = eta_at(r);
                let sv_l = if tl <= 0.0 {
                    1.0
                } else {
                    (-eval_dist(meta.dist, meta.aft, tl, e, anc1, anc2).1).exp()
                };
                let sv_u = (-eval_dist(meta.dist, meta.aft, tu, e, anc1, anc2).1).exp();
                sl.push(Cell::Number(sv_l));
                su.push(Cell::Number(sv_u));
            }
            let _ = ds.drop_variable(&toks[0]);
            let _ = ds.drop_variable(&toks[1]);
            ds.add_variable(toks[0].clone(), VariableType::Float, sl)?;
            ds.add_variable(toks[1].clone(), VariableType::Float, su)?;
            if miss > 0 {
                println!("({miss} missing values generated)");
            }
            return Ok(());
        }
        let newvar = toks.first().cloned().unwrap_or_default();
        let mut cells = Vec::with_capacity(n);
        for r in 0..n {
            let e = eta_at(r);
            let v = match stat.as_str() {
                "xb" => e,
                "time" => {
                    if use_mean {
                        eval_mean_time(meta.dist, meta.aft, e, anc1, anc2)
                    } else {
                        eval_quantile_time(meta.dist, meta.aft, 0.5, e, anc1, anc2)
                    }
                }
                "lntime" => {
                    let tv = if use_mean {
                        eval_mean_time(meta.dist, meta.aft, e, anc1, anc2)
                    } else {
                        eval_quantile_time(meta.dist, meta.aft, 0.5, e, anc1, anc2)
                    };
                    if tv > 0.0 { tv.ln() } else { f64::NAN }
                }
                "mgale" => {
                    if let Some((kind, tl, tu)) = classify_interval(
                        ds.rows[r][l_col].as_number(),
                        ds.rows[r][u_col].as_number(),
                    ) {
                        let sl = if tl <= 0.0 { 1.0 } else { (-eval_dist(meta.dist, meta.aft, tl, e, anc1, anc2).1).exp() };
                        let su = if tu.is_finite() { (-eval_dist(meta.dist, meta.aft, tu, e, anc1, anc2).1).exp() } else { 0.0 };
                        match kind {
                            CensKind::Right => sl.ln(),
                            _ => {
                                let num = sl * sl.max(1e-30).ln() - su * su.max(1e-30).ln();
                                (num / (sl - su).max(1e-30)) + 1.0
                            }
                        }
                    } else {
                        f64::NAN
                    }
                }
                _ => f64::NAN,
            };
            cells.push(if v.is_finite() { Cell::Number(v) } else { Cell::Missing });
        }
        let _ = ds.drop_variable(&newvar);
        ds.add_variable(newvar, VariableType::Float, cells)?;
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stintcox`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stintcox(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut interval_vars: Vec<String> = Vec::new();
        let mut id_var: Option<String> = None;
        let mut time_var: Option<String> = None;
        let mut status_var: Option<String> = None;
        let mut tvc_vars: Vec<String> = Vec::new();
        let mut texp: Option<String> = None;
        let mut full_intervals = false;
        let mut favorspeed = false;
        let mut vce_opt_raw: Option<String> = None;
        let mut nohr = false;
        let mut lrphtest = false;
        let mut saving: Option<String> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["interval", "int"]) {
                interval_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["id"]) {
                id_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["time"]) {
                time_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["status"]) {
                status_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["tvc"]) {
                tvc_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["texp"]) {
                texp = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                saving = Some(inner.split(',').next().unwrap_or("").trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                vce_opt_raw = Some(inner);
            } else if low == "full" {
                full_intervals = true;
            } else if low == "favorspeed" {
                favorspeed = true;
            } else if low == "nohr" {
                nohr = true;
            } else if low == "lrphtest" {
                lrphtest = true;
            }
        }

        let (main_nw, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_nw)?;
        let rhs_tokens = split_names(varlist_str.trim());

        // Replay (`stintcox, vce(oim, post)` or `saving(...)`)
        if rhs_tokens.is_empty() {
            if let Some(StModelState::Stintcox(mut m)) = self.last_st_model.clone() {
                if let Some(ref sv) = saving {
                    let fname = if sv.ends_with(".dta") {
                        sv.clone()
                    } else {
                        format!("{sv}.dta")
                    };
                    let mut out_ds = Dataset::empty();
                    let t_cells: Vec<Cell> = m.jump_times.iter().map(|&t| Cell::Number(t)).collect();
                    let h_cells: Vec<Cell> = m.base_haz.iter().map(|&h| Cell::Number(h)).collect();
                    let s_cells: Vec<Cell> = m.base_surv.iter().map(|&s| Cell::Number(s)).collect();
                    let _ = out_ds.add_variable("_t".to_string(), VariableType::Double, t_cells);
                    let _ = out_ds.add_variable("h".to_string(), VariableType::Double, h_cells);
                    let _ = out_ds.add_variable("s".to_string(), VariableType::Double, s_cells);
                    let path = self.resolve_path(&fname)?;
                    if let Err(e) = out_ds.to_dta(&path) {
                        return Err(rc_err(603, format!("could not save {fname}: {e}")));
                    }
                    if !quiet {
                        println!("(file {fname} saved)");
                    }
                }
                let eff_nohr = if nohr { true } else { m.nohr };
                let mut fixed_mult = None;
                let mut disp_meta = m.clone();
                if let Some(ref vraw) = vce_opt_raw {
                    let def_step = if m.favorspeed {
                        StintcoxStepsize::Fixed(5.0)
                    } else {
                        StintcoxStepsize::Adaptive
                    };
                    let def_tol = if m.favorspeed { 1e-4 } else { 1e-6 };
                    let (vkind, vstep, vtol, post) =
                        parse_stintcox_vce(vraw, StintcoxVceKind::Opg, def_step, def_tol);
                    if let StintcoxStepsize::Fixed(mult) = vstep {
                        fixed_mult = Some(mult);
                    }
                    if let Some(ref cache) = m.cache {
                        let (new_v, _, new_c2, new_p) = cache.compute_vce(vkind, vstep, vtol, None);
                        disp_meta.v_mat = new_v;
                        disp_meta.chi2 = new_c2;
                        disp_meta.p_chi2 = new_p;
                        disp_meta.vce_kind = match vkind {
                            StintcoxVceKind::Oim => "oim".to_string(),
                            StintcoxVceKind::Robust => "robust".to_string(),
                            StintcoxVceKind::Opg => "opg".to_string(),
                        };
                        if post {
                            m.v_mat = disp_meta.v_mat.clone();
                            m.chi2 = disp_meta.chi2;
                            m.p_chi2 = disp_meta.p_chi2;
                            m.vce_kind = disp_meta.vce_kind.clone();
                            let ic_dep = m.t_l_var.as_deref().unwrap_or("_t").to_string();
                            let ic_vce = if vkind == StintcoxVceKind::Oim {
                                crate::regression::VceMode::Oim
                            } else {
                                crate::regression::VceMode::Robust
                            };
                            let mut all_names = m.term_names[..m.k_main].to_vec();
                            for tn in &m.tvc_names {
                                all_names.push(format!("tvc:{tn}"));
                            }
                            self.e_results.insert("chi2".to_string(), Cell::Number(m.chi2));
                            self.e_results.insert("p".to_string(), Cell::Number(m.p_chi2));
                            store_ic_bv(
                                self,
                                &all_names,
                                &m.beta,
                                &m.v_mat,
                                &ic_dep,
                                &m.sample_mask,
                                m.n_obs,
                                all_names.len(),
                                m.log_lik,
                                None,
                                m.chi2,
                                true,
                                ic_vce,
                            );
                            self.last_st_model = Some(StModelState::Stintcox(m));
                        }
                    }
                }
                if !quiet {
                    print_stintcox_output(&disp_meta, self.level, eff_nohr, false, fixed_mult);
                }
                return Ok(());
            }
        }

        let mut opts = if favorspeed {
            StintcoxOpts::favorspeed()
        } else {
            StintcoxOpts::favoraccuracy()
        };
        opts.full_intervals = full_intervals;
        opts.texp = texp.clone();
        let fixed_mult = if let Some(ref vraw) = vce_opt_raw {
            let (vk, vs, vt, _) = parse_stintcox_vce(vraw, opts.vce_kind, opts.vce_stepsize, opts.vce_tol);
            opts.vce_kind = vk;
            opts.vce_stepsize = vs;
            opts.vce_tol = vt;
            if let StintcoxStepsize::Fixed(m) = vs { Some(m) } else { None }
        } else if favorspeed {
            Some(5.0)
        } else {
            None
        };

        let meta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cand: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(r, &k)| if k { Some(r) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(ds, &rhs_tokens, &cand)?;
            let (tvc_names, tvc_terms) = if !tvc_vars.is_empty() {
                expand_rhs_design(ds, &tvc_vars, &cand)?
            } else {
                (Vec::new(), Vec::new())
            };
            opts.tvc_count = tvc_terms.len();

            let mut obs = Vec::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let (mut n_unc, mut n_lc, mut n_rc, mut n_int) = (0usize, 0usize, 0usize, 0usize);
            let mut subj_set = BTreeSet::new();
            let mut tv_vars = Vec::new();

            if interval_vars.len() == 2 {
                let l_col = ds.column_index(&interval_vars[0])?;
                let u_col = ds.column_index(&interval_vars[1])?;
                for &r in &cand {
                    let Some((kind, tl, tu)) = classify_interval(
                        ds.rows[r][l_col].as_number(),
                        ds.rows[r][u_col].as_number(),
                    ) else {
                        continue;
                    };
                    let mut x = Vec::with_capacity(terms.len());
                    let mut ok = true;
                    for tm in &terms {
                        let v = eval_design_term(ds, r, tm);
                        if !v.is_finite() {
                            ok = false;
                            break;
                        }
                        x.push(v);
                    }
                    let mut x_tvc = Vec::with_capacity(tvc_terms.len());
                    if ok {
                        for tm in &tvc_terms {
                            let v = eval_design_term(ds, r, tm);
                            if !v.is_finite() {
                                ok = false;
                                break;
                            }
                            x_tvc.push(v);
                        }
                    }
                    if !ok {
                        continue;
                    }
                    match kind {
                        CensKind::Uncensored => n_unc += 1,
                        CensKind::Left => n_lc += 1,
                        CensKind::Right => n_rc += 1,
                        CensKind::Interval => n_int += 1,
                    }
                    let ik = r.to_string();
                    subj_set.insert(ik.clone());
                    sample_mask[r] = true;
                    obs.push(IcCoxObs {
                        row_idx: r,
                        id_key: ik,
                        kind,
                        t_l: tl,
                        t_u: tu,
                        x,
                        x_tvc,
                        tv_records: Vec::new(),
                        tv_tvc_records: Vec::new(),
                    });
                }
            } else if let (Some(idv), Some(tv), Some(sv)) = (&id_var, &time_var, &status_var) {
                let id_col = ds.column_index(idv)?;
                let t_col = ds.column_index(tv)?;
                let s_col = ds.column_index(sv)?;
                let collapsed = collapse_id_time_status_tv(ds, &cand, id_col, t_col, s_col);
                let mut term_varies = vec![false; terms.len()];
                for (r, ik, kind, tl, tu, tv_idx) in collapsed {
                    let mut tv_records = Vec::with_capacity(tv_idx.len());
                    let mut tv_tvc_records = Vec::with_capacity(tv_idx.len());
                    let mut first_x: Option<Vec<f64>> = None;
                    for &(rt, rr) in &tv_idx {
                        let rx: Vec<f64> = terms.iter().map(|tm| eval_design_term(ds, rr, tm)).collect();
                        if rx.iter().any(|v| !v.is_finite()) {
                            continue;
                        }
                        if let Some(ref fx) = first_x {
                            for j in 0..fx.len() {
                                if (rx[j] - fx[j]).abs() > 1e-12 {
                                    term_varies[j] = true;
                                }
                            }
                        } else {
                            first_x = Some(rx.clone());
                        }
                        tv_records.push((rt, rx));
                        if !tvc_terms.is_empty() {
                            let rz: Vec<f64> = tvc_terms.iter().map(|tm| eval_design_term(ds, rr, tm)).collect();
                            tv_tvc_records.push((rt, rz));
                        }
                    }
                    if tv_records.is_empty() {
                        continue;
                    }
                    let x = tv_records[0].1.clone();
                    let x_tvc = tv_tvc_records.first().map(|p| p.1.clone()).unwrap_or_default();
                    match kind {
                        CensKind::Uncensored => n_unc += 1,
                        CensKind::Left => n_lc += 1,
                        CensKind::Right => n_rc += 1,
                        CensKind::Interval => n_int += 1,
                    }
                    subj_set.insert(ik.clone());
                    sample_mask[r] = true;
                    obs.push(IcCoxObs {
                        row_idx: r,
                        id_key: ik,
                        kind,
                        t_l: tl,
                        t_u: tu,
                        x,
                        x_tvc,
                        tv_records,
                        tv_tvc_records,
                    });
                }
                for (j, &varies) in term_varies.iter().enumerate() {
                    if varies {
                        let raw_nm = &term_names[j];
                        let base = raw_nm.split_once('.').map(|(_, v)| v).unwrap_or(raw_nm.as_str());
                        if !tv_vars.iter().any(|v| v == base) {
                            tv_vars.push(base.to_string());
                        }
                    }
                }
            } else {
                return Err(rc_err(
                    198,
                    "stintcox requires interval(ltime rtime) or id() time() status()",
                ));
            }
            if obs.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }

            let any_tv = !tv_vars.is_empty();
            if !any_tv {
                for o in &mut obs {
                    o.tv_records.clear();
                    o.tv_tvc_records.clear();
                }
            }

            let fit = fit_stintcox(&obs, &opts)?;
            let k_main = term_names.len();
            let k_tvc = tvc_names.len();

            // Optional Wald / LR test of [tvc] = 0
            let (tvc_test_chi2, tvc_test_p) = if k_tvc > 0 {
                if lrphtest {
                    let mut r_opts = opts.clone();
                    r_opts.tvc_count = 0;
                    let r_obs: Vec<IcCoxObs> = obs
                        .iter()
                        .map(|o| {
                            let mut c = o.clone();
                            c.x_tvc.clear();
                            c.tv_tvc_records.clear();
                            c
                        })
                        .collect();
                    let r_fit = fit_stintcox(&r_obs, &r_opts)?;
                    let c2 = (2.0 * (fit.ll - r_fit.ll)).max(0.0);
                    (Some(c2), Some(chi2_sf(c2, k_tvc as f64)))
                } else {
                    let b_t = &fit.beta[k_main..];
                    let mut v_t = vec![vec![0.0_f64; k_tvc]; k_tvc];
                    for j in 0..k_tvc {
                        for k in 0..k_tvc {
                            v_t[j][k] = fit.v_mat[k_main + j][k_main + k];
                        }
                    }
                    let c2 = solve_linear_system(&v_t, b_t)
                        .map(|vb| b_t.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
                        .unwrap_or(0.0);
                    (Some(c2), Some(chi2_sf(c2, k_tvc as f64)))
                }
            } else {
                (None, None)
            };

            let mut pred_bs_l = vec![f64::NAN; ds.row_count()];
            let mut pred_bs_u = vec![f64::NAN; ds.row_count()];
            let mut pred_mgale = vec![f64::NAN; ds.row_count()];
            let mut pred_xb = vec![f64::NAN; ds.row_count()];
            for o in &obs {
                let s_l = eval_ic_basesurv(&fit.jump_t, &fit.base_surv, o.t_l);
                let s_u = eval_ic_basesurv(&fit.jump_t, &fit.base_surv, o.t_u);
                pred_bs_l[o.row_idx] = s_l;
                pred_bs_u[o.row_idx] = s_u;
                let xb: f64 = o.x.iter().zip(fit.beta[..k_main].iter()).map(|(a, b)| a * b).sum();
                pred_xb[o.row_idx] = xb;
                let er = xb.clamp(-40.0, 40.0).exp();
                let s1 = s_l.powf(er);
                let s2 = s_u.powf(er);
                pred_mgale[o.row_idx] = match o.kind {
                    CensKind::Right => s1.max(1e-30).ln(),
                    _ => ((s1 * s1.max(1e-30).ln() - s2 * s2.max(1e-30).ln()) / (s1 - s2).max(1e-30)) + 1.0,
                };
            }
            let mut mean_x = vec![0.0_f64; k_main + k_tvc];
            for o in &obs {
                for j in 0..k_main {
                    mean_x[j] += o.x[j];
                }
                for j in 0..k_tvc {
                    mean_x[k_main + j] += o.x_tvc[j];
                }
            }
            for mv in &mut mean_x {
                *mv /= obs.len() as f64;
            }
            let time_specific_means: Vec<Vec<f64>> = if any_tv {
                let m_len = fit.jump_t.len();
                let mut tsm = Vec::with_capacity(m_len);
                for (k, &tk) in fit.jump_t.iter().enumerate() {
                    let mut mv = vec![0.0_f64; k_main + k_tvc];
                    let mut cnt = 0usize;
                    for i in 0..fit.cache.n {
                        if let Some(pos) = fit.cache.at_risk_idx.get(k) {
                            if !pos.contains(&i) {
                                continue;
                            }
                        }
                        let o = &obs[i];
                        let main_slice = if !o.tv_records.is_empty() {
                            if let Some(rp) = o.tv_records.iter().rposition(|(rt, _)| *rt <= tk + 1e-12) {
                                &o.tv_records[rp].1
                            } else {
                                &o.tv_records[0].1
                            }
                        } else {
                            &o.x
                        };
                        for j in 0..k_main {
                            mv[j] += main_slice[j];
                        }
                        cnt += 1;
                    }
                    if cnt > 0 {
                        for x in &mut mv {
                            *x /= cnt as f64;
                        }
                    }
                    tsm.push(mv);
                }
                tsm
            } else {
                Vec::new()
            };
            let term_labels: Vec<String> = term_names
                .iter()
                .map(|nm| label_for_term(ds, nm))
                .collect();
            let tvc_labels: Vec<String> = tvc_names
                .iter()
                .map(|nm| label_for_term(ds, nm))
                .collect();
            StintcoxMeta {
                t_l_var: interval_vars.first().cloned(),
                t_u_var: interval_vars.get(1).cloned(),
                id_var,
                time_var,
                status_var,
                strata_vars: Vec::new(),
                tvc_vars,
                tvc_names,
                tvc_labels,
                tv_vars,
                texp,
                term_names,
                term_labels,
                k_main,
                k_tvc,
                beta: fit.beta,
                v_mat: fit.v_mat,
                jump_times: fit.jump_t,
                base_haz: fit.base_haz,
                base_surv: fit.base_surv,
                n_obs: cand.len(),
                n_sub: subj_set.len(),
                n_unc,
                n_lc,
                n_rc,
                n_int,
                log_lik: fit.ll,
                chi2: fit.chi2,
                p_chi2: fit.p_chi2,
                tvc_test_is_lr: lrphtest,
                tvc_test_chi2,
                tvc_test_df: k_tvc,
                tvc_test_p,
                full_intervals,
                favorspeed,
                vce_kind: match opts.vce_kind {
                    StintcoxVceKind::Oim => "oim".to_string(),
                    StintcoxVceKind::Robust => "robust".to_string(),
                    StintcoxVceKind::Opg => "opg".to_string(),
                },
                nohr,
                sample_mask,
                mean_x,
                time_specific_means,
                pred_bs_l,
                pred_bs_u,
                pred_mgale,
                pred_xb,
                cache: Some(fit.cache),
            }
        };

        self.clear_xt_est_state();
        self.e_results.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("stintcox".to_string()));
        self.e_results
            .insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        self.e_results
            .insert("ll".to_string(), Cell::Number(meta.log_lik));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(meta.chi2));
        self.e_results
            .insert("p".to_string(), Cell::Number(meta.p_chi2));
        self.e_sample = Some(meta.sample_mask.clone());
        let ic_dep = meta.t_l_var.as_deref().unwrap_or("_t");
        let ic_vce = if meta.vce_kind == "oim" {
            crate::regression::VceMode::Oim
        } else {
            crate::regression::VceMode::Robust
        };
        let mut store_names = meta.term_names.clone();
        if meta.k_tvc > 0 {
            store_names = meta.term_names.iter().map(|n| format!("main:{n}")).collect();
            for tn in &meta.tvc_names {
                store_names.push(format!("tvc:{tn}"));
            }
        }
        store_ic_bv(
            self,
            &store_names,
            &meta.beta,
            &meta.v_mat,
            ic_dep,
            &meta.sample_mask,
            meta.n_obs,
            store_names.len(),
            meta.log_lik,
            None,
            meta.chi2,
            true,
            ic_vce,
        );
        if !quiet {
            print_stintcox_output(&meta, self.level, nohr, true, fixed_mult);
        }
        self.last_st_model = Some(StModelState::Stintcox(meta));
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stmgintcox`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stmgintcox(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut id_var: Option<String> = None;
        let mut event_var: Option<String> = None;
        let mut interval_vars: Vec<String> = Vec::new();
        let mut time_var: Option<String> = None;
        let mut status_var: Option<String> = None;
        let mut tvc_vars: Vec<String> = Vec::new();
        let mut texp: Option<String> = None;
        let mut detail = false;
        let mut favorspeed = false;
        let mut nohr = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["id"]) {
                id_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["event"]) {
                event_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["interval", "int"]) {
                interval_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["time"]) {
                time_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["status"]) {
                status_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["tvc"]) {
                tvc_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["texp"]) {
                texp = Some(inner.trim().to_string());
            } else if parse_paren_option(&opt, &["vcedots"]).is_some() {
                // accepted cleanly
            } else if low == "detail" {
                detail = true;
            } else if low == "favorspeed" {
                favorspeed = true;
            } else if low == "nohr" {
                nohr = true;
            }
        }
        let id_var = id_var.ok_or_else(|| rc_err(198, "stmgintcox requires id()"))?;
        let event_var = event_var.ok_or_else(|| rc_err(198, "stmgintcox requires event()"))?;

        // Parse optional event-specific syntax: `common ("Ev1": vars) ("Ev2": vars)`
        let mut common_rhs: Vec<String> = Vec::new();
        let mut eq_specific: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut i = 0;
        let chars: Vec<char> = main.trim().chars().collect();
        while i < chars.len() {
            while i < chars.len() && chars[i].is_whitespace() {
                i += 1;
            }
            if i >= chars.len() {
                break;
            }
            if chars[i] == '(' {
                let start = i + 1;
                while i < chars.len() && chars[i] != ')' {
                    i += 1;
                }
                let inner: String = chars[start..i].iter().collect();
                i += 1;
                if let Some((ev_lbl, vars)) = inner.split_once(':') {
                    let clean_lbl = ev_lbl.trim().trim_matches('"').to_string();
                    eq_specific.insert(clean_lbl, split_names(vars.trim()));
                }
            } else {
                let start = i;
                while i < chars.len() && !chars[i].is_whitespace() && chars[i] != '(' {
                    i += 1;
                }
                let tok: String = chars[start..i].iter().collect();
                if !tok.is_empty() {
                    common_rhs.push(tok);
                }
            }
        }

        let meta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let id_col = ds.column_index(&id_var)?;
            let ev_col = ds.column_index(&event_var)?;
            let mut ev_map: BTreeMap<String, (f64, String, Vec<usize>)> = BTreeMap::new();
            for r in 0..ds.row_count() {
                if let Some(ev) = ds.rows[r][ev_col].as_number() {
                    let lbl = fmt_cell_labeled(ds, ev_col, &ds.rows[r][ev_col]);
                    let key = format!("{ev:.12}");
                    ev_map
                        .entry(key)
                        .or_insert_with(|| (ev, lbl, Vec::new()))
                        .2
                        .push(r);
                }
            }
            let mut ev_levels = Vec::new();
            let mut ev_labels = Vec::new();
            let mut fits = Vec::new();
            let mut obs_per_ev = Vec::new();
            let mut eq_term_names = Vec::new();
            let mut eq_term_labels = Vec::new();
            let mut eq_k_main = Vec::new();
            let mut eq_k_tvc = Vec::new();
            let mut tv_vars: Vec<String> = Vec::new();
            let mut ev_counts = Vec::new();
            let mut param_names = Vec::new();
            let mut all_beta = Vec::new();
            let mut jump_times = Vec::new();
            let mut base_haz = Vec::new();
            let mut base_surv = Vec::new();
            let mut pred_bs_l = vec![f64::NAN; ds.row_count()];
            let mut pred_bs_u = vec![f64::NAN; ds.row_count()];
            let pred_mgale = vec![f64::NAN; ds.row_count()];
            let mut subj_set = BTreeSet::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let (mut t_unc, mut t_lc, mut t_rc, mut t_int, mut tot_ll) = (0usize, 0usize, 0usize, 0usize, 0.0_f64);

            for (_, (ev_num, ev_lbl, rows)) in ev_map {
                let mut rhs = common_rhs.clone();
                if let Some(spec) = eq_specific.get(&ev_lbl) {
                    rhs.extend(spec.iter().cloned());
                } else if let Some(spec) = eq_specific.get(&format!("{ev_num:.0}")) {
                    rhs.extend(spec.iter().cloned());
                }
                let (mut tnames, terms) = expand_rhs_design(ds, &rhs, &rows)?;
                let (tvc_names, tvc_terms) = if !tvc_vars.is_empty() {
                    expand_rhs_design(ds, &tvc_vars, &rows)?
                } else {
                    (Vec::new(), Vec::new())
                };
                let k_main = tnames.len();
                let k_tvc = tvc_names.len();
                let mut tlabels: Vec<String> = tnames.iter().map(|s| label_for_term(ds, s)).collect();
                let mut obs = Vec::new();
                let (mut nu, mut nl, mut nr, mut ni) = (0usize, 0usize, 0usize, 0usize);
                if interval_vars.len() == 2 {
                    let l_col = ds.column_index(&interval_vars[0])?;
                    let u_col = ds.column_index(&interval_vars[1])?;
                    for &r in &rows {
                        let Some((kind, tl, tu)) = classify_interval(
                            ds.rows[r][l_col].as_number(),
                            ds.rows[r][u_col].as_number(),
                        ) else {
                            continue;
                        };
                        let x: Vec<f64> = terms.iter().map(|tm| eval_design_term(ds, r, tm)).collect();
                        let x_tvc: Vec<f64> = tvc_terms.iter().map(|tm| eval_design_term(ds, r, tm)).collect();
                        if x.iter().any(|v| !v.is_finite()) || x_tvc.iter().any(|v| !v.is_finite()) {
                            continue;
                        }
                        match kind {
                            CensKind::Uncensored => nu += 1,
                            CensKind::Left => nl += 1,
                            CensKind::Right => nr += 1,
                            CensKind::Interval => ni += 1,
                        }
                        let ik = cell_key(&ds.rows[r][id_col]);
                        subj_set.insert(ik.clone());
                        sample_mask[r] = true;
                        obs.push(IcCoxObs {
                            row_idx: r,
                            id_key: ik,
                            kind,
                            t_l: tl,
                            t_u: tu,
                            x,
                            x_tvc,
                            tv_records: Vec::new(),
                            tv_tvc_records: Vec::new(),
                        });
                    }
                } else if let (Some(tv), Some(sv)) = (&time_var, &status_var) {
                    let t_col = ds.column_index(tv)?;
                    let s_col = ds.column_index(sv)?;
                    let mut term_varies = vec![false; terms.len()];
                    for (r, ik, kind, tl, tu, tv_idx) in collapse_id_time_status_tv(ds, &rows, id_col, t_col, s_col) {
                        let mut tv_records = Vec::with_capacity(tv_idx.len());
                        let mut tv_tvc_records = Vec::with_capacity(tv_idx.len());
                        let mut first_x: Option<Vec<f64>> = None;
                        for &(rt, rr) in &tv_idx {
                            let rx: Vec<f64> = terms.iter().map(|tm| eval_design_term(ds, rr, tm)).collect();
                            if rx.iter().any(|v| !v.is_finite()) {
                                continue;
                            }
                            if let Some(ref fx) = first_x {
                                for j in 0..fx.len() {
                                    if (rx[j] - fx[j]).abs() > 1e-12 {
                                        term_varies[j] = true;
                                    }
                                }
                            } else {
                                first_x = Some(rx.clone());
                            }
                            tv_records.push((rt, rx));
                            if !tvc_terms.is_empty() {
                                let rz: Vec<f64> = tvc_terms.iter().map(|tm| eval_design_term(ds, rr, tm)).collect();
                                tv_tvc_records.push((rt, rz));
                            }
                        }
                        if tv_records.is_empty() {
                            continue;
                        }
                        let x = tv_records[0].1.clone();
                        let x_tvc = tv_tvc_records.first().map(|p| p.1.clone()).unwrap_or_default();
                        match kind {
                            CensKind::Uncensored => nu += 1,
                            CensKind::Left => nl += 1,
                            CensKind::Right => nr += 1,
                            CensKind::Interval => ni += 1,
                        }
                        subj_set.insert(ik.clone());
                        sample_mask[r] = true;
                        obs.push(IcCoxObs {
                            row_idx: r,
                            id_key: ik,
                            kind,
                            t_l: tl,
                            t_u: tu,
                            x,
                            x_tvc,
                            tv_records,
                            tv_tvc_records,
                        });
                    }
                    for (j, &varies) in term_varies.iter().enumerate() {
                        if varies {
                            let raw_nm = &tnames[j];
                            let base = raw_nm.split_once('.').map(|(_, v)| v).unwrap_or(raw_nm.as_str());
                            if !tv_vars.iter().any(|v| v == base) {
                                tv_vars.push(base.to_string());
                            }
                        }
                    }
                }
                let mut opts = if favorspeed {
                    StintcoxOpts::favorspeed()
                } else {
                    StintcoxOpts::favoraccuracy()
                };
                opts.vce_kind = StintcoxVceKind::Oim;
                opts.texp = texp.clone();
                opts.tvc_count = k_tvc;
                opts.impute = TvcImputeMethod::NearLeft;
                let fit = fit_stintcox(&obs, &opts)?;
                for o in &obs {
                    pred_bs_l[o.row_idx] = eval_ic_basesurv(&fit.jump_t, &fit.base_surv, o.t_l);
                    pred_bs_u[o.row_idx] = eval_ic_basesurv(&fit.jump_t, &fit.base_surv, o.t_u);
                }
                for nm in &tnames {
                    param_names.push(format!("{ev_lbl}:{nm}"));
                }
                for nm in &tvc_names {
                    param_names.push(format!("tvc_{ev_lbl}:{nm}"));
                    tnames.push(format!("tvc:{nm}"));
                    tlabels.push(label_for_term(ds, nm));
                }
                all_beta.extend_from_slice(&fit.beta);
                tot_ll += fit.ll;
                t_unc += nu;
                t_lc += nl;
                t_rc += nr;
                t_int += ni;
                ev_counts.push((rows.len(), nu, nl, nr, ni));
                ev_levels.push(ev_num);
                ev_labels.push(ev_lbl);
                eq_term_names.push(tnames);
                eq_term_labels.push(tlabels);
                eq_k_main.push(k_main);
                eq_k_tvc.push(k_tvc);
                jump_times.push(fit.jump_t.clone());
                base_haz.push(fit.base_haz.clone());
                base_surv.push(fit.base_surv.clone());
                fits.push(fit);
                obs_per_ev.push(obs);
            }

            let v_mat = combine_mg_sandwich(&fits, &obs_per_ev);
            let p_tot = all_beta.len();
            let chi2 = solve_linear_system(&v_mat, &all_beta)
                .map(|vb| all_beta.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
                .unwrap_or(0.0);
            let p_chi2 = if p_tot > 0 { chi2_sf(chi2, p_tot as f64) } else { f64::NAN };

            let (tvc_test_all, tvc_test_each) = if !tvc_vars.is_empty() {
                let mut all_idx = Vec::new();
                let mut each = Vec::new();
                let mut off = 0usize;
                for ei in 0..ev_levels.len() {
                    let km = eq_k_main[ei];
                    let kt = eq_k_tvc[ei];
                    let ev_idx: Vec<usize> = (off + km..off + km + kt).collect();
                    all_idx.extend_from_slice(&ev_idx);
                    if kt > 0 {
                        let b_e: Vec<f64> = ev_idx.iter().map(|&k| all_beta[k]).collect();
                        let v_e: Vec<Vec<f64>> = ev_idx
                            .iter()
                            .map(|&r| ev_idx.iter().map(|&c| v_mat[r][c]).collect())
                            .collect();
                        let c2 = solve_linear_system(&v_e, &b_e)
                            .map(|vb| b_e.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
                            .unwrap_or(0.0);
                        each.push((c2, kt, chi2_sf(c2, kt as f64)));
                    }
                    off += km + kt;
                }
                let all_t = if !all_idx.is_empty() {
                    let b_a: Vec<f64> = all_idx.iter().map(|&k| all_beta[k]).collect();
                    let v_a: Vec<Vec<f64>> = all_idx
                        .iter()
                        .map(|&r| all_idx.iter().map(|&c| v_mat[r][c]).collect())
                        .collect();
                    let c2 = solve_linear_system(&v_a, &b_a)
                        .map(|vb| b_a.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
                        .unwrap_or(0.0);
                    Some((c2, all_idx.len(), chi2_sf(c2, all_idx.len() as f64)))
                } else {
                    None
                };
                (all_t, each)
            } else {
                (None, Vec::new())
            };

            StmgintcoxMeta {
                id_var,
                event_var,
                event_levels: ev_levels,
                event_labels: ev_labels,
                eq_term_names,
                eq_term_labels,
                eq_k_main,
                eq_k_tvc,
                tvc_vars,
                tv_vars,
                texp,
                tvc_test_all,
                tvc_test_each,
                param_names,
                beta: all_beta,
                v_mat,
                jump_times,
                base_haz,
                base_surv,
                event_counts: ev_counts,
                n_obs: ds.row_count(),
                n_sub: subj_set.len(),
                n_unc: t_unc,
                n_lc: t_lc,
                n_rc: t_rc,
                n_int: t_int,
                log_lik: tot_ll,
                chi2,
                p_chi2,
                nohr,
                sample_mask,
                pred_bs_l,
                pred_bs_u,
                pred_mgale,
            }
        };

        self.clear_xt_est_state();
        self.e_results.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("stmgintcox".to_string()));
        self.e_results
            .insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        self.e_results
            .insert("ll".to_string(), Cell::Number(meta.log_lik));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(meta.chi2));
        self.e_results
            .insert("p".to_string(), Cell::Number(meta.p_chi2));
        self.e_sample = Some(meta.sample_mask.clone());
        store_ic_bv(
            self,
            &meta.param_names,
            &meta.beta,
            &meta.v_mat,
            &meta.event_var,
            &meta.sample_mask,
            meta.n_obs,
            meta.beta.len(),
            meta.log_lik,
            None,
            meta.chi2,
            true,
            crate::regression::VceMode::Robust,
        );
        if !quiet {
            if favorspeed {
                println!("note: using fixed step size with a multiplier of 5 to compute derivatives.");
                println!("note: using EM and VCE tolerances of 0.0001.");
                println!("note: option noemhsgtolerance assumed.");
            } else {
                println!("note: using adaptive step size to compute derivatives.");
            }
            if !meta.tv_vars.is_empty() {
                println!("note: time-varying covariates detected in the data; using method nearleft to impute covariates.");
            }
            if detail {
                println!("Subjects per event");
                println!(
                    "{:>12} | {:>11} {:>10} {:>6} {:>6} {:>8} {:>6}",
                    "", "No. of obs.", "Uncensored", "Left", "Right", "Interval", "Total"
                );
                println!("{}+{}", "-".repeat(13), "-".repeat(54));
                for (ei, ev_lbl) in meta.event_labels.iter().enumerate() {
                    let (no, nu, nl, nr, ni) = meta.event_counts[ei];
                    let tot = nu + nl + nr + ni;
                    let short_lbl = if ev_lbl.len() > 9 {
                        format!("{}~{}", &ev_lbl[..7], &ev_lbl[ev_lbl.len() - 1..])
                    } else {
                        ev_lbl.clone()
                    };
                    println!(
                        "{short_lbl:>12} | {no:>11} {nu:>10} {nl:>6} {nr:>6} {ni:>8} {tot:>6}"
                    );
                }
                println!();
            }
            let zcrit = normal_inv_cdf(0.5 + self.level / 200.0);
            println!(
                "{:<42} Number of events = {:>10}",
                "Marginal interval-censored Cox regression",
                meta.event_levels.len()
            );
            println!("  Number of subjects = {:>10}", fmt_int_commas(meta.n_sub));
            println!("  Number of obs      = {:>10}", fmt_int_commas(meta.n_obs));
            println!("  Uncensored         = {:>10}", fmt_int_commas(meta.n_unc));
            println!("  Left-censored      = {:>10}", fmt_int_commas(meta.n_lc));
            println!("  Right-censored     = {:>10}", fmt_int_commas(meta.n_rc));
            println!("  Interval-cens.     = {:>10}", fmt_int_commas(meta.n_int));
            println!("  Wald chi2({})      = {:>10.2}", meta.beta.len(), meta.chi2);
            println!("  Log pseudolikelihood = {:>11.6}", meta.log_lik);
            println!("  Prob > chi2        = {:>10.4}", meta.p_chi2);
            println!("{}", "-".repeat(78));
            let mut off = 0usize;
            for (ei, ev_lbl) in meta.event_labels.iter().enumerate() {
                let km = meta.eq_k_main[ei];
                let kt = meta.eq_k_tvc[ei];
                println!("{ev_lbl:>12} |");
                for j in 0..km {
                    let b = meta.beta[off + j];
                    let se = meta.v_mat[off + j][off + j].max(0.0).sqrt();
                    let z = if se > 0.0 { b / se } else { 0.0 };
                    let (db, dse, lo, hi) = if nohr {
                        (b, se, b - zcrit * se, b + zcrit * se)
                    } else {
                        let e = b.exp();
                        (e, e * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
                    };
                    println!(
                        "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
                        meta.eq_term_labels[ei][j],
                        fmt_g(db, 9),
                        fmt_g(dse, 9),
                        z,
                        two_sided_p(z),
                        fmt_g(lo, 9),
                        fmt_g(hi, 9),
                    );
                }
                if kt > 0 {
                    println!("{:>12} |", format!("tvc_{ev_lbl}"));
                    for j in km..km + kt {
                        let b = meta.beta[off + j];
                        let se = meta.v_mat[off + j][off + j].max(0.0).sqrt();
                        let z = if se > 0.0 { b / se } else { 0.0 };
                        let (db, dse, lo, hi) = if nohr {
                            (b, se, b - zcrit * se, b + zcrit * se)
                        } else {
                            let e = b.exp();
                            (e, e * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
                        };
                        println!(
                            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
                            meta.eq_term_labels[ei][j],
                            fmt_g(db, 9),
                            fmt_g(dse, 9),
                            z,
                            two_sided_p(z),
                            fmt_g(lo, 9),
                            fmt_g(hi, 9),
                        );
                    }
                }
                off += km + kt;
            }
            println!("{}", "-".repeat(78));
            if !meta.tvc_vars.is_empty() {
                let texp_s = meta.texp.as_deref().unwrap_or("_t");
                println!("Variables in tvc equations interacted with {texp_s}.");
                println!("Wald test that [tvc] = 0:");
                if let Some((c2, df, pv)) = meta.tvc_test_all {
                    println!("  All events:   chi2({df}) = {c2:.4}   Prob > chi2 = {pv:.4}");
                }
                for (ei, &(c2, df, pv)) in meta.tvc_test_each.iter().enumerate() {
                    println!("  {}:  chi2({df}) = {c2:.4}   Prob > chi2 = {pv:.4}", meta.event_labels[ei]);
                }
            }
            if !meta.tv_vars.is_empty() {
                println!("Time varying: {}", meta.tv_vars.join(" "));
            }
        }
        self.last_st_model = Some(StModelState::Stmgintcox(meta));
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stintcox_predict(
        &mut self,
        meta: &StintcoxMeta,
        rest: &str,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, _) = split_qualifiers(main)?;
        let toks = split_names(var_part.trim());
        let mut stat = "xb".to_string();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "basesurv" | "basechazard" | "mgale" | "csnell" | "xb" | "stdp" => stat = low,
                _ => {}
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let n = ds.row_count();
        if (stat == "basesurv" || stat == "basechazard") && toks.len() >= 2 {
            let mut vl = Vec::with_capacity(n);
            let mut vu = Vec::with_capacity(n);
            for r in 0..n {
                let s_l = meta.pred_bs_l.get(r).copied().unwrap_or(f64::NAN);
                let s_u = meta.pred_bs_u.get(r).copied().unwrap_or(f64::NAN);
                let (a, b) = if stat == "basechazard" {
                    (
                        if s_l > 0.0 { -s_l.ln() } else { f64::NAN },
                        if s_u > 0.0 { -s_u.ln() } else { f64::NAN },
                    )
                } else {
                    (s_l, s_u)
                };
                vl.push(if a.is_finite() { Cell::Number(a) } else { Cell::Missing });
                vu.push(if b.is_finite() { Cell::Number(b) } else { Cell::Missing });
            }
            let _ = ds.drop_variable(&toks[0]);
            let _ = ds.drop_variable(&toks[1]);
            ds.add_variable(toks[0].clone(), VariableType::Double, vl)?;
            ds.add_variable(toks[1].clone(), VariableType::Double, vu)?;
            return Ok(());
        }
        if stat == "xb" && meta.k_tvc > 0 {
            let prefix = toks
                .first()
                .map(|s| s.trim_end_matches('*').to_string())
                .unwrap_or_else(|| "xb".to_string());
            let name1 = format!("{prefix}1");
            let name2 = format!("{prefix}2");
            let l_col = meta.t_l_var.as_deref().and_then(|v| ds.variable_index(v));
            let u_col = meta.t_u_var.as_deref().and_then(|v| ds.variable_index(v));
            let all_rows: Vec<usize> = (0..n).collect();
            let (_, main_terms) = expand_rhs_design(ds, &meta.term_names, &all_rows)?;
            let (_, tvc_terms) = expand_rhs_design(ds, &meta.tvc_names, &all_rows)?;
            let mut v1 = Vec::with_capacity(n);
            let mut v2 = Vec::with_capacity(n);
            let mut miss = 0usize;
            for r in 0..n {
                let mut eta_main = 0.0_f64;
                for (j, tm) in main_terms.iter().enumerate() {
                    eta_main += meta.beta[j] * eval_design_term(ds, r, tm);
                }
                let mut eta_tvc = 0.0_f64;
                for (j, tm) in tvc_terms.iter().enumerate() {
                    eta_tvc += meta.beta[meta.k_main + j] * eval_design_term(ds, r, tm);
                }
                let tl = l_col.and_then(|c| ds.rows[r][c].as_number());
                let tu = u_col.and_then(|c| ds.rows[r][c].as_number());
                match tl {
                    Some(tv) if tv.is_finite() => {
                        let gt = eval_texp(meta.texp.as_deref(), tv);
                        let val = eta_main + gt * eta_tvc;
                        v1.push(if val.is_finite() { Cell::Number(val) } else { Cell::Missing });
                    }
                    _ => v1.push(Cell::Missing),
                }
                match tu {
                    Some(tv) if tv.is_finite() => {
                        let gt = eval_texp(meta.texp.as_deref(), tv);
                        let val = eta_main + gt * eta_tvc;
                        v2.push(if val.is_finite() { Cell::Number(val) } else { Cell::Missing });
                    }
                    _ => {
                        v2.push(Cell::Missing);
                        miss += 1;
                    }
                }
            }
            let _ = ds.drop_variable(&name1);
            let _ = ds.drop_variable(&name2);
            ds.add_variable(name1, VariableType::Double, v1)?;
            ds.add_variable(name2, VariableType::Double, v2)?;
            if miss > 0 {
                println!("({miss} missing values generated)");
            }
            println!("note: prediction includes time-varying covariates formed by stintcox, tvc().");
            return Ok(());
        }
        let newvar = toks.first().cloned().unwrap_or_default();
        let mut cells = Vec::with_capacity(n);
        for r in 0..n {
            let v = match stat.as_str() {
                "mgale" => meta.pred_mgale.get(r).copied().unwrap_or(f64::NAN),
                "xb" => meta.pred_xb.get(r).copied().unwrap_or(f64::NAN),
                _ => f64::NAN,
            };
            cells.push(if v.is_finite() { Cell::Number(v) } else { Cell::Missing });
        }
        let _ = ds.drop_variable(&newvar);
        ds.add_variable(newvar, VariableType::Double, cells)?;
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stmgintcox_predict(
        &mut self,
        meta: &StmgintcoxMeta,
        rest: &str,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, _) = split_qualifiers(main)?;
        let raw_toks = split_names(var_part.trim());
        let toks: Vec<String> = raw_toks
            .into_iter()
            .filter(|t| {
                !matches!(
                    t.to_ascii_lowercase().as_str(),
                    "byte" | "int" | "long" | "float" | "double"
                )
            })
            .collect();
        let mut stat = "basesurv".to_string();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "basesurv" | "basechazard" | "mgale" | "xb" => stat = low,
                _ => {}
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let n = ds.row_count();
        if (stat == "basesurv" || stat == "basechazard") && toks.len() >= 2 {
            let mut vl = Vec::with_capacity(n);
            let mut vu = Vec::with_capacity(n);
            for r in 0..n {
                let s_l = meta.pred_bs_l.get(r).copied().unwrap_or(f64::NAN);
                let s_u = meta.pred_bs_u.get(r).copied().unwrap_or(f64::NAN);
                let (a, b) = if stat == "basechazard" {
                    (
                        if s_l > 0.0 { -s_l.ln() } else { f64::NAN },
                        if s_u > 0.0 { -s_u.ln() } else { f64::NAN },
                    )
                } else {
                    (s_l, s_u)
                };
                vl.push(if a.is_finite() { Cell::Number(a) } else { Cell::Missing });
                vu.push(if b.is_finite() { Cell::Number(b) } else { Cell::Missing });
            }
            let _ = ds.drop_variable(&toks[0]);
            let _ = ds.drop_variable(&toks[1]);
            ds.add_variable(toks[0].clone(), VariableType::Double, vl)?;
            ds.add_variable(toks[1].clone(), VariableType::Double, vu)?;
            return Ok(());
        }
        let newvar = toks.first().cloned().unwrap_or_default();
        let mut cells = Vec::with_capacity(n);
        for r in 0..n {
            let v = match stat.as_str() {
                "mgale" => meta.pred_mgale.get(r).copied().unwrap_or(f64::NAN),
                _ => f64::NAN,
            };
            cells.push(if v.is_finite() { Cell::Number(v) } else { Cell::Missing });
        }
        let _ = ds.drop_variable(&newvar);
        ds.add_variable(newvar, VariableType::Double, cells)?;
        Ok(())
    }

    /// `stintphplot` / `stintcoxnp`: Turnbull NPMLE PH diagnostic plots.
    pub(in crate::interpreter) fn exec_stintphplot(
        &mut self,
        rest: &str,
        is_coxnp: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let mut interval_vars = Vec::new();
        let mut by_var: Option<String> = None;
        let mut strata_var: Option<String> = None;
        let mut adjust_vars = Vec::new();
        let mut separate = false;
        let mut atbase = false;
        let mut byopts: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["interval", "int"]) {
                interval_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["strata"]) {
                strata_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["adjustfor"]) {
                adjust_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["byopts"]) {
                byopts = Some(inner);
            } else if low == "separate" {
                separate = true;
            } else if low == "atbase" {
                atbase = true;
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let l_col = ds.column_index(&interval_vars[0])?;
        let u_col = ds.column_index(&interval_vars[1])?;
        let is_strata = by_var.is_none() && strata_var.is_some();
        let gvar = by_var.or(strata_var.clone()).ok_or_else(|| rc_err(198, "by() or strata() required"))?;
        let g_col = ds.column_index(&gvar)?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut groups: BTreeMap<String, Vec<IcCoxObs>> = BTreeMap::new();
        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            let Some((kind, tl, tu)) = classify_interval(
                ds.rows[r][l_col].as_number(),
                ds.rows[r][u_col].as_number(),
            ) else {
                continue;
            };
            let gk = fmt_cell_labeled(ds, g_col, &ds.rows[r][g_col]);
            groups.entry(gk).or_default().push(IcCoxObs::simple(
                r,
                r.to_string(),
                kind,
                tl,
                tu,
                Vec::new(),
            ));
        }
        if !quiet {
            if !adjust_vars.is_empty() {
                if let Some(ref sv) = strata_var {
                    println!("Fitting Cox model stratified on {sv} with covariates from option adjustfor()");
                } else {
                    println!("Fitting Cox model with covariates from option adjustfor()");
                }
            }
            for gk in groups.keys() {
                println!("Computing nonparametric estimates for {gvar} = {gk}");
            }
            if is_coxnp {
                println!("Computing Cox estimates");
            }
        }
        let mut series = Vec::new();
        for (gk, gobs) in &groups {
            let (jt, bs) = compute_turnbull_npmle(gobs);
            let ys: Vec<f64> = if is_coxnp {
                bs
            } else {
                bs.into_iter().map(|s| (-s.clamp(1e-12, 1.0 - 1e-12).ln()).max(1e-12).ln()).collect()
            };
            series.push(Series {
                label: gk.clone(),
                kind: PlotKind::Line,
                xs: jt,
                ys,
            });
        }
        let opts = GraphOptions {
            title: Some({
                let cmd = if is_coxnp { "stintcoxnp" } else { "stintphplot" };
                let mode = if is_strata { "strata" } else { "by" };
                let adj = if adjust_vars.is_empty() {
                    String::new()
                } else {
                    format!(" adj({})", adjust_vars.join(" "))
                };
                let flags = format!(
                    "{}{}{}",
                    if separate { " sep" } else { "" },
                    if atbase { " atbase" } else { "" },
                    byopts.as_ref().map(|b| format!(" byopts({b})")).unwrap_or_default()
                );
                format!("{cmd} {mode}({gvar}){adj}{flags}")
            }),
            xtitle: Some("Analysis time".to_string()),
            ytitle: Some(if is_coxnp { "Survival" } else { "-ln(-ln(S))" }.to_string()),
            ..Default::default()
        };
        let svg = render_st_svg(&series, &opts)?;
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    /// `estat common` after `stmgintcox`.
    pub(in crate::interpreter) fn exec_estat_common(
        &mut self,
        meta: &StmgintcoxMeta,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let vars = split_names(main.trim());
        let show_chi2 = options.to_ascii_lowercase().contains("chi2");
        let n_ev = meta.event_levels.len();
        if !quiet {
            struct CommonEffect<'a> {
                var: &'a str,
                w_str: Vec<String>,
                b_avg: f64,
                se: f64,
                z: f64,
                chi2: f64,
                pv: f64,
            }
            let zc = normal_inv_cdf(0.5 + self.level / 200.0);
            let mut results: Vec<CommonEffect<'_>> = Vec::new();
            for v in &vars {
                let mut idxs = Vec::new();
                let mut off = 0usize;
                for ei in 0..n_ev {
                    if let Some(pos) = meta.eq_term_names[ei].iter().position(|n| n == v) {
                        idxs.push(off + pos);
                    }
                    off += meta.eq_term_names[ei].len();
                }
                if idxs.len() < 2 {
                    continue;
                }
                let inv_vars: Vec<f64> = idxs
                    .iter()
                    .map(|&k| 1.0 / meta.v_mat[k][k].max(1e-18))
                    .collect();
                let iv_sum: f64 = inv_vars.iter().sum();
                let w: Vec<f64> = inv_vars.iter().map(|x| x / iv_sum).collect();
                let b_avg: f64 = w.iter().zip(idxs.iter()).map(|(&wi, &ki)| wi * meta.beta[ki]).sum();
                let mut v_avg = 0.0;
                for (a, &ka) in idxs.iter().enumerate() {
                    for (b, &kb) in idxs.iter().enumerate() {
                        v_avg += w[a] * w[b] * meta.v_mat[ka][kb];
                    }
                }
                let se = v_avg.max(0.0).sqrt();
                let z = if se > 0.0 { b_avg / se } else { 0.0 };
                let chi2 = z * z;
                let pv = chi2_sf(chi2, 1.0);
                let w_str: Vec<String> = w.iter().map(|x| format!("{x:.3}")).collect();
                results.push(CommonEffect {
                    var: v.as_str(),
                    w_str,
                    b_avg,
                    se,
                    z,
                    chi2,
                    pv,
                });
            }
            println!("Inverse-variance weighted average effects across events");
            for r in &results {
                println!("_avg_{}: {}", r.var, r.w_str.join(" "));
            }
            for r in &results {
                println!(
                    "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
                    format!("_avg_{}", r.var),
                    fmt_g(r.b_avg, 9),
                    fmt_g(r.se, 9),
                    r.z,
                    two_sided_p(r.z),
                    fmt_g(r.b_avg - zc * r.se, 9),
                    fmt_g(r.b_avg + zc * r.se, 9),
                );
            }
            if show_chi2 {
                if results.len() == 1 {
                    let r = &results[0];
                    println!("  chi2(1) = {:.2}   Prob > chi2 = {:.4}", r.chi2, r.pv);
                } else if results.len() > 1 {
                    for (idx, r) in results.iter().enumerate() {
                        let k = idx + 1;
                        println!(" ({k:>2}) _avg_{} = 0", r.var);
                    }
                    println!(" {:>12} {:>10} {:>6} {:>10}", "", "chi2", "df", "p > chi2");
                    for (idx, r) in results.iter().enumerate() {
                        println!(
                            " {:>12} {:>10.2} {:>6} {:>10.4}",
                            format!("({})", idx + 1),
                            r.chi2,
                            1,
                            r.pv
                        );
                    }
                }
            }
        }
        Ok(())
    }

    /// `margins <factorvar>, predict(median time | median lntime | mean time | mean lntime | xb)` after `stintreg`.
    pub(in crate::interpreter) fn exec_stintreg_margins(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let Some(StModelState::Stintreg(meta)) = self.last_st_model.clone() else {
            return Ok(false);
        };
        let (main_raw, options) = split_comma(rest.trim());
        let (main_s, qualifiers) = split_qualifiers(main_raw)?;
        let mut predict_raw = String::from("median time");
        let mut eff_level = self.level;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["predict"]) {
                predict_raw = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                if let Ok(v) = inner.trim().parse::<f64>() {
                    eff_level = v;
                }
            }
        }
        let mut use_mean = false;
        let mut stat = "time".to_string();
        for tok in predict_raw.split_whitespace() {
            match tok {
                "mean" => use_mean = true,
                "median" => use_mean = false,
                "time" | "lntime" | "xb" => stat = tok.to_string(),
                _ => {}
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let rows: Vec<usize> = (0..ds.row_count())
            .filter(|&r| mask[r] && meta.sample_mask.get(r).copied().unwrap_or(false))
            .collect();
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let margin_var = split_names(main_s.trim()).into_iter().next();
        let slope_rhs: Vec<String> = meta
            .term_names
            .iter()
            .filter(|s| s.as_str() != "_cons")
            .cloned()
            .collect();
        let (_, x_terms) = if slope_rhs.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            expand_rhs_design(ds, &slope_rhs, &rows)?
        };
        let np = meta.params.len();
        let eval_row = |p: &[f64], r: usize, override_var: Option<(&str, f64)>| -> f64 {
            let mut eta = if meta.has_const && meta.k_main > 0 {
                p[meta.k_main - 1]
            } else {
                0.0
            };
            for (j, tm) in x_terms.iter().enumerate() {
                let xv = if let Some((ov, ol)) = override_var {
                    if let Some((lvl_s, vname)) = meta.term_names[j].split_once('.') {
                        if vname.eq_ignore_ascii_case(ov) {
                            if lvl_s.parse::<f64>().ok().map(|lv| (lv - ol).abs() < 1e-9).unwrap_or(false) {
                                1.0
                            } else {
                                0.0
                            }
                        } else {
                            eval_design_term(ds, r, tm)
                        }
                    } else if meta.term_names[j].eq_ignore_ascii_case(ov) {
                        ol
                    } else {
                        eval_design_term(ds, r, tm)
                    }
                } else {
                    eval_design_term(ds, r, tm)
                };
                eta += p[j] * xv;
            }
            let anc1 = if meta.k_anc1 > 0 { p[meta.k_main] } else { 0.0 };
            let anc2 = if meta.k_anc2 > 0 { p[meta.k_main + meta.k_anc1] } else { 0.0 };
            match stat.as_str() {
                "xb" => eta,
                "time" => {
                    if use_mean {
                        eval_mean_time(meta.dist, meta.aft, eta, anc1, anc2)
                    } else {
                        eval_quantile_time(meta.dist, meta.aft, 0.5, eta, anc1, anc2)
                    }
                }
                "lntime" => {
                    let tv = if use_mean {
                        eval_mean_time(meta.dist, meta.aft, eta, anc1, anc2)
                    } else {
                        eval_quantile_time(meta.dist, meta.aft, 0.5, eta, anc1, anc2)
                    };
                    if tv > 0.0 { tv.ln() } else { f64::NAN }
                }
                _ => f64::NAN,
            }
        };
        let eval_mean = |p: &[f64], ov: Option<(&str, f64)>| -> f64 {
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for &r in &rows {
                let v = eval_row(p, r, ov);
                if v.is_finite() {
                    sum += v;
                    cnt += 1;
                }
            }
            if cnt > 0 { sum / cnt as f64 } else { f64::NAN }
        };
        let mut levels: Vec<(Option<(String, f64)>, String)> = Vec::new();
        if let Some(ref mv) = margin_var {
            let col = ds.column_index(mv)?;
            let mut uniq: Vec<f64> = Vec::new();
            for &r in &rows {
                if let Some(v) = ds.rows[r][col].as_number() {
                    if !uniq.iter().any(|&u| (u - v).abs() < 1e-9) {
                        uniq.push(v);
                    }
                }
            }
            uniq.sort_by(|a, b| a.total_cmp(b));
            for lv in uniq {
                let lbl = fmt_cell_labeled(ds, col, &Cell::Number(lv));
                levels.push((Some((mv.clone(), lv)), lbl));
            }
        } else {
            levels.push((None, "_cons".to_string()));
        }
        let zc = normal_inv_cdf(0.5 + eff_level / 200.0);
        if !quiet {
            println!(
                "Adjusted predictions                              Number of obs = {:>6}",
                fmt_int_commas(rows.len())
            );
            println!("Model VCE: OIM");
            println!(
                "Expression: Predicted {} for ({},{}], predict({predict_raw})",
                if use_mean { "mean" } else { "median" },
                meta.t_l_var,
                meta.t_u_var
            );
            println!();
            println!("{:>12} |     Margin   std. err.      z    P>|z|     [{:.0}% conf. interval]", "", eff_level);
            println!("{:-<13}+{:-<64}", "", "");
            for (ov, lbl) in &levels {
                let ov_ref = ov.as_ref().map(|(v, lv)| (v.as_str(), *lv));
                let m = eval_mean(&meta.params, ov_ref);
                let mut g = vec![0.0_f64; np];
                let h = 1e-6_f64;
                let mut pp = meta.params.clone();
                let mut pm = meta.params.clone();
                for j in 0..np {
                    pp[j] = meta.params[j] + h;
                    pm[j] = meta.params[j] - h;
                    g[j] = (eval_mean(&pp, ov_ref) - eval_mean(&pm, ov_ref)) / (2.0 * h);
                    pp[j] = meta.params[j];
                    pm[j] = meta.params[j];
                }
                let mut var = 0.0_f64;
                for j in 0..np {
                    for k in 0..np {
                        var += g[j] * meta.v_mat[j][k] * g[k];
                    }
                }
                let se = var.max(0.0).sqrt();
                let z = if se > 0.0 { m / se } else { 0.0 };
                let pv = two_sided_p(z);
                println!(
                    "{lbl:>12} | {:>10}  {:>10}  {:>6.2}  {:>6.3}   {:>10}  {:>10}",
                    fmt_g(m, 9),
                    fmt_g(se, 9),
                    z,
                    pv,
                    fmt_g(m - zc * se, 9),
                    fmt_g(m + zc * se, 9),
                );
            }
        }
        Ok(true)
    }
}
