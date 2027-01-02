//! Stata 19 Survey Data (`[SVY]`) interpreter commands:
//! - `svyset` (single & multistage, replication weights, poststratification,
//!   calibration `rake()`/`regress()`, `clear`/`noclear`/`clear(opnames)`,
//!   `_svy_*` and `jk_*` characteristic persistence)
//! - `svydescribe` (`stage()`, `single`, `finalstage`, `generate()`)
//! - `svymarkout`
//! - `svy` prefix & replay (linearized, BRR, jackknife, bootstrap, SDR)
//! - standalone `brr` and `sdr` prefix commands
//! - `svy: mean`, `total`, `proportion`, `ratio`, `tabulate` (1-way & 2-way)
//! - `svy: regress`, `logit`, `logistic`, `probit`, `cloglog`, `poisson`,
//!   `ologit`, `oprobit`, `mlogit`, `nbreg`, `gnbreg`, `glm`, `tobit`,
//!   `intreg`, `truncreg`, `ivregress`, `stcox`, `streg`
//! - `estat svyset|effects|lceffects|size|sd|strata|cv|gof`
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::{BTreeMap, HashMap, HashSet};

use dta::stata::dta::characteristic::CharacteristicTarget;
use dta::stata::dta::variable_type::VariableType;

use super::*;
use crate::dataset::{Cell, Dataset};
use crate::errors::rc_err;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::regression::{
    cell_key_string, expand_rhs_design, expand_rhs_design_with_cons, invert_matrix,
    normal_cdf, normal_inv_cdf, t_inv_two_sided, t_two_sided_p, FittedRegression,
    ModelKind, VceMode,
};
use crate::svy::calibrate::{
    apply_calibration, apply_poststratification, prepare_stdize, residualize_calibration_scores,
    residualize_poststrat_scores, CalibrationResult, PoststratResult,
};
use crate::svy::estat::{
    compute_estat_cv, compute_estat_effects, compute_estat_gof, compute_estat_lceffects,
    compute_estat_sd, compute_estat_size, compute_estat_strata, compute_estat_svyset, row_mat,
    split_eq_name, svyset_returns,
};
use crate::svy::replication::{
    compute_jackknife_vcov, compute_simple_rep_vcov, resolve_jkr_meta, validate_hadamard,
    JkRepInfo, RepMethod,
};
use crate::svy::tabulate::{
    compute_svy_tabulate, format_svy_tabulate, SvyTabDisplayOpts,
};
use crate::svy::variance::{
    compute_msp_cov, compute_msp_mean_cov, compute_multistage_cov, compute_srs_cov,
    effective_stages, fpc_rate, symmetrize_flat, wald_f_stat, StageColumns,
};
use crate::svy::{SvyCalibrationSpec, SvyDesign, SvyEstState, SvyGofInfo, SvyStage};

fn emit_svy_line(s: &str) {
    println!("{s}");
}

/// Expand Stata varlist tokens (`*`, `?`, `v1-v10`, exact names) against `ds`.
pub(super) fn expand_svy_varlist(ds: &Dataset, raw: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in raw.split_whitespace() {
        if tok.is_empty() {
            continue;
        }
        if tok.contains('*') || tok.contains('?') {
            let mut matched = false;
            for v in &ds.variables {
                if wildcard_match(&v.name, tok) {
                    out.push(v.name.clone());
                    matched = true;
                }
            }
            if !matched {
                return Err(rc_err(111, format!("variable {tok} not found")));
            }
        } else if let Some((a, b)) = tok.split_once('-') {
            if !a.is_empty() && !b.is_empty() {
                let ia = ds.column_index(a)?;
                let ib = ds.column_index(b)?;
                if ia <= ib {
                    for i in ia..=ib {
                        out.push(ds.variables[i].name.clone());
                    }
                } else {
                    for i in (ib..=ia).rev() {
                        out.push(ds.variables[i].name.clone());
                    }
                }
            } else {
                let c = ds.column_index(tok)?;
                out.push(ds.variables[c].name.clone());
            }
        } else {
            let c = ds.column_index(tok)?;
            out.push(ds.variables[c].name.clone());
        }
    }
    Ok(out)
}

fn wildcard_match(text: &str, pat: &str) -> bool {
    let t: Vec<char> = text.chars().collect();
    let p: Vec<char> = pat.chars().collect();
    let (mut ti, mut pi) = (0usize, 0usize);
    let mut star: Option<usize> = None;
    let mut match_ti = 0usize;
    while ti < t.len() {
        if pi < p.len() && (p[pi] == '?' || p[pi] == t[ti]) {
            ti += 1;
            pi += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star = Some(pi);
            match_ti = ti;
            pi += 1;
        } else if let Some(sp) = star {
            pi = sp + 1;
            match_ti += 1;
            ti = match_ti;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == '*' {
        pi += 1;
    }
    pi == p.len()
}

/// Remove all `_svy_*` / `_svy_svy_*` dataset characteristics and `jk_*` variable characteristics.
fn clear_svy_characteristics(ds: &mut Dataset) {
    ds.characteristics.retain(|c| match c.target() {
        CharacteristicTarget::Dataset => {
            let n = c.name();
            !(n.starts_with("_svy_") || n.starts_with("svy_"))
        }
        CharacteristicTarget::Variable(_) => {
            let n = c.name();
            !(n == "jk_stratum"
                || n == "jk_fpc"
                || n == "jk_multiplier"
                || n == "_svy_jk_stratum"
                || n == "_svy_jk_fpc"
                || n == "_svy_jk_multiplier")
        }
    });
}

/// Persist `SvyDesign` into `ds.characteristics` so `save`/`use` preserves everything.
fn persist_svy_characteristics(ds: &mut Dataset, d: &SvyDesign) {
    clear_svy_characteristics(ds);
    let set_ds = |ds: &mut Dataset, k: &str, v: &str| {
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, k, v);
    };
    set_ds(ds, "_svy_version", "2");
    let n_st = d.n_stages();
    set_ds(ds, "_svy_stages", &n_st.to_string());
    if d.stages.is_empty() {
        if let Some(ref s) = d.psu {
            set_ds(ds, "_svy_su1", s);
        } else {
            set_ds(ds, "_svy_su1", "_n");
        }
        if let Some(ref s) = d.strata {
            set_ds(ds, "_svy_strata1", s);
        }
        if let Some(ref f) = d.fpc {
            set_ds(ds, "_svy_fpc1", f);
        }
    } else {
        for (i, st) in d.stages.iter().enumerate() {
            let idx = i + 1;
            let su = if st.su.is_empty() { "_n" } else { st.su.as_str() };
            set_ds(ds, &format!("_svy_su{idx}"), su);
            if let Some(ref s) = st.strata {
                set_ds(ds, &format!("_svy_strata{idx}"), s);
            }
            if let Some(ref f) = st.fpc {
                set_ds(ds, &format!("_svy_fpc{idx}"), f);
            }
            if d.stages.len() > 1 {
                if let Some(ref w) = st.weight {
                    if !(i == 0 && d.pweight_is_overall) {
                        set_ds(ds, &format!("_svy_weight{idx}"), w);
                    }
                }
            }
        }
    }
    if let Some(ref w) = d.pweight {
        set_ds(ds, "_svy_wvar", w);
        set_ds(
            ds,
            "_svy_wtype",
            d.wtype.as_deref().unwrap_or("pweight"),
        );
    }
    set_ds(ds, "_svy_vce", &d.effective_vce());
    set_ds(ds, "_svy_singleunit", &d.effective_singleunit());
    if d.mse {
        set_ds(ds, "_svy_mse", "mse");
    }
    if let Some(dof) = d.dof {
        set_ds(ds, "_svy_dof", &format!("{dof}"));
    }
    if d.dofsubpop {
        set_ds(ds, "_svy_dofsubpop", "dofsubpop");
    }
    if !d.brrweight.is_empty() {
        set_ds(ds, "_svy_brrweight", &d.brrweight.join(" "));
    }
    if let Some(fay) = d.fay {
        set_ds(ds, "_svy_fay", &format!("{fay}"));
    }
    if !d.bsrweight.is_empty() {
        set_ds(ds, "_svy_bsrweight", &d.bsrweight.join(" "));
    }
    if let Some(bsn) = d.bsn {
        set_ds(ds, "_svy_bsn", &format!("{bsn}"));
    }
    if !d.jkrweight.is_empty() {
        set_ds(ds, "_svy_jkrweight", &d.jkrweight.join(" "));
        for v in &d.jkrweight {
            if let Some(meta) = d.jkr_meta.get(v) {
                if let Some(s) = meta.stratum {
                    let _ = ds.set_characteristic(
                        CharacteristicTarget::Variable(v.clone()),
                        "jk_stratum",
                        &format!("{s}"),
                    );
                }
                if let Some(f) = meta.fpc {
                    let _ = ds.set_characteristic(
                        CharacteristicTarget::Variable(v.clone()),
                        "jk_fpc",
                        &format!("{f}"),
                    );
                }
                if let Some(m) = meta.multiplier {
                    let _ = ds.set_characteristic(
                        CharacteristicTarget::Variable(v.clone()),
                        "jk_multiplier",
                        &format!("{m}"),
                    );
                }
            }
        }
    }
    if !d.sdrweight.is_empty() {
        set_ds(ds, "_svy_sdrweight", &d.sdrweight.join(" "));
    }
    if let Some(fpc) = d.sdrfpc {
        set_ds(ds, "_svy_sdrfpc", &format!("{fpc}"));
    }
    if let Some(ref ps) = d.poststrata {
        set_ds(ds, "_svy_poststrata", ps);
    }
    if let Some(ref pw) = d.postweight {
        set_ds(ds, "_svy_postweight", pw);
    }
    if let Some(ref cal) = d.calibration {
        set_ds(ds, &format!("_svy_{}", cal.method), &cal.raw_spec);
    }
}

/// Parse a `numlist` supporting spaces, ranges like `1/5`, and repetition like `1(3)` or `3*1`.
fn parse_svy_numlist(raw: &str) -> Result<Vec<f64>, String> {
    let mut out = Vec::new();
    for tok in raw.split_whitespace() {
        if let Some((a, b)) = tok.split_once('/') {
            let start: f64 = a
                .trim()
                .parse()
                .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
            let end: f64 = b
                .trim()
                .parse()
                .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
            let step = if end >= start { 1.0 } else { -1.0 };
            let mut cur = start;
            let mut guard = 0usize;
            while (step > 0.0 && cur <= end + 1e-12) || (step < 0.0 && cur >= end - 1e-12) {
                out.push(cur);
                cur += step;
                guard += 1;
                if guard > 100_000 {
                    return Err(rc_err(121, "numlist too long"));
                }
            }
        } else if let Some((cnt_s, rest)) = tok.split_once('(') {
            if let Some(val_s) = rest.strip_suffix(')') {
                let cnt: usize = cnt_s
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
                let val: f64 = val_s
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
                for _ in 0..cnt {
                    out.push(val);
                }
                continue;
            }
            return Err(rc_err(121, format!("invalid numlist: {tok}")));
        } else {
            let v: f64 = tok
                .parse()
                .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
            out.push(v);
        }
    }
    Ok(out)
}

/// Parse a `rake(...)` or `regress(...)` calibration option specification.
fn parse_calibration_spec(method: &str, raw_spec: &str) -> Result<SvyCalibrationSpec, String> {
    let (varlist_part, opts_part) = split_comma(raw_spec.trim());
    let mut totals_raw = String::new();
    let mut noconstant = false;
    let mut ll = None;
    let mut ul = None;
    let mut iterate = None;
    let mut tolerance = None;
    let mut force = false;
    for opt in split_option_tokens(opts_part) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["totals", "total", "tot"]) {
            totals_raw = inner.trim().to_string();
        } else if matches!(low.as_str(), "noconstant" | "nocons" | "nocon") {
            noconstant = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["ll"]) {
            ll = Some(
                inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid ll({inner})")))?,
            );
        } else if let Some(inner) = parse_paren_option(&opt, &["ul"]) {
            ul = Some(
                inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid ul({inner})")))?,
            );
        } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
            iterate = Some(
                inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid iterate({inner})")))?,
            );
        } else if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol"]) {
            tolerance = Some(
                inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid tolerance({inner})")))?,
            );
        } else if low == "force" {
            force = true;
        } else {
            return Err(rc_err(
                198,
                format!("option {opt} not allowed in {method}()"),
            ));
        }
    }
    if totals_raw.is_empty() {
        return Err(rc_err(198, format!("{method}() requires totals()")));
    }
    if let (Some(l), Some(u)) = (ll, ul) {
        if l >= u {
            return Err(rc_err(198, "ll() must be less than ul()"));
        }
    }
    Ok(SvyCalibrationSpec {
        method: method.to_string(),
        varlist: varlist_part.trim().to_string(),
        totals_raw,
        noconstant,
        ll,
        ul,
        iterate,
        tolerance,
        force,
        raw_spec: raw_spec.trim().to_string(),
    })
}

/// Split string on `||` outside parentheses.
fn split_stages_pipe(raw: &str) -> Vec<String> {
    let mut out = Vec::new();
    let chars: Vec<char> = raw.chars().collect();
    let mut start = 0usize;
    let mut i = 0usize;
    let mut depth = 0usize;
    while i < chars.len() {
        match chars[i] {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            '|' if depth == 0 && i + 1 < chars.len() && chars[i + 1] == '|' => {
                let seg: String = chars[start..i].iter().collect();
                out.push(seg.trim().to_string());
                i += 2;
                start = i;
                continue;
            }
            _ => {}
        }
        i += 1;
    }
    let tail: String = chars[start..].iter().collect();
    out.push(tail.trim().to_string());
    out
}

/// Split a `subpop([varname] [if exp])` expression into `(Option<varname>, Option<if_cond>)`.
fn parse_subpop_spec(expr: &str) -> (Option<String>, Option<String>) {
    let t = expr.trim();
    if let Some(rest_if) = t.strip_prefix("if ") {
        (None, Some(rest_if.trim().to_string()))
    } else if let Some(idx) = t.find(" if ") {
        let vp = t[..idx].trim();
        let ip = t[idx + 4..].trim();
        (
            if vp.is_empty() {
                None
            } else {
                Some(vp.to_string())
            },
            if ip.is_empty() {
                None
            } else {
                Some(ip.to_string())
            },
        )
    } else if t.is_empty() {
        (None, None)
    } else {
        (Some(t.to_string()), None)
    }
}

/// Extract `svy` prefix and post-colon command, respecting parentheses.
fn split_svy_prefix(t: &str) -> (&str, &str) {
    let t = t.trim();
    let (first_tok, _) = split_word(t);
    let fl = first_tok.to_ascii_lowercase();
    if matches!(
        fl.as_str(),
        "fmm"
            | "fmm:"
            | "fmm,"
            | "meglm"
            | "melogit"
            | "meqrlogit"
            | "meprobit"
            | "mecloglog"
            | "meologit"
            | "meoprobit"
            | "mepoisson"
            | "meqrpoisson"
            | "menbreg"
            | "metobit"
            | "meintreg"
            | "mestreg"
            | "mixed"
            | "xtmixed"
            | "menl"
            | "ratio"
    ) {
        return ("", t);
    }
    let mut depth = 0usize;
    let mut in_quote = false;
    for (i, ch) in t.char_indices() {
        match ch {
            '"' => in_quote = !in_quote,
            '(' if !in_quote => depth += 1,
            ')' if !in_quote => depth = depth.saturating_sub(1),
            ':' if !in_quote && depth == 0 => {
                return (t[..i].trim(), t[i + 1..].trim());
            }
            _ => {}
        }
    }
    ("", t)
}

/// Compute `base_mask` and `subpop_mask` for a survey command, checking all active
/// design variables (weights, stages, poststrata, postweight, calibration vars).
#[allow(clippy::type_complexity)]
fn build_svy_sample_masks(
    interp: &Interpreter,
    ds: &Dataset,
    design: &SvyDesign,
    qualifiers: &Qualifiers,
    subpop_expr: Option<&str>,
    check_rep_weights: Option<&[String]>,
) -> Result<(Vec<bool>, Option<Vec<bool>>, Vec<f64>), String> {
    let n_all = ds.row_count();
    let mut base_mask = interp.selected_mask(ds, qualifiers)?;

    // Gather stage weights or overall pweight
    let stage_weights: Vec<String> = {
        let sw: Vec<String> = design
            .stages
            .iter()
            .filter_map(|st| st.weight.clone())
            .collect();
        if !sw.is_empty() {
            sw
        } else if let Some(ref pw) = design.pweight {
            vec![pw.clone()]
        } else {
            Vec::new()
        }
    };
    let mut pw_cols = Vec::with_capacity(stage_weights.len());
    for wn in &stage_weights {
        pw_cols.push(ds.column_index(wn)?);
    }

    let eff_stages = effective_stages(design);
    let mut stage_cols_idx = Vec::with_capacity(eff_stages.len());
    for st in &eff_stages {
        let su_c = if st.su.is_empty() || st.su == "_n" {
            None
        } else {
            Some(ds.column_index(&st.su)?)
        };
        let st_c = match st.strata.as_deref() {
            Some(s) if !s.is_empty() && s != "_n" => Some(ds.column_index(s)?),
            _ => None,
        };
        let fp_c = match st.fpc.as_deref() {
            Some(f) if !f.is_empty() => Some(ds.column_index(f)?),
            _ => None,
        };
        stage_cols_idx.push((su_c, st_c, fp_c));
    }

    let ps_col = match design.poststrata.as_deref() {
        Some(s) if !s.is_empty() => Some(ds.column_index(s)?),
        _ => None,
    };
    let pw_ps_col = match design.postweight.as_deref() {
        Some(s) if !s.is_empty() => Some(ds.column_index(s)?),
        _ => None,
    };
    let mut rep_cols = Vec::new();
    if let Some(rw) = check_rep_weights {
        for vn in rw {
            rep_cols.push(ds.column_index(vn)?);
        }
    }

    let mut base_w = vec![1.0_f64; n_all];
    for r in 0..n_all {
        if !base_mask[r] {
            continue;
        }
        let mut prod = 1.0_f64;
        let mut bad = false;
        for &wc in &pw_cols {
            match ds.rows[r][wc].as_number() {
                Some(v) if v.is_finite() && v > 0.0 => prod *= v,
                _ => {
                    bad = true;
                    break;
                }
            }
        }
        if bad {
            base_mask[r] = false;
            continue;
        }
        base_w[r] = prod;

        for &(su_c, st_c, fp_c) in &stage_cols_idx {
            if let Some(c) = su_c {
                if ds.rows[r][c].is_missing() {
                    bad = true;
                    break;
                }
            }
            if let Some(c) = st_c {
                if ds.rows[r][c].is_missing() {
                    bad = true;
                    break;
                }
            }
            if let Some(c) = fp_c {
                if ds.rows[r][c].is_missing() {
                    bad = true;
                    break;
                }
            }
        }
        if bad {
            base_mask[r] = false;
            continue;
        }
        if let Some(c) = ps_col {
            if ds.rows[r][c].is_missing() {
                base_mask[r] = false;
                continue;
            }
        }
        if let Some(c) = pw_ps_col {
            if !matches!(ds.rows[r][c].as_number(), Some(v) if v.is_finite() && v > 0.0) {
                base_mask[r] = false;
                continue;
            }
        }
        if !rep_cols.is_empty() {
            for &rc in &rep_cols {
                if !matches!(ds.rows[r][rc].as_number(), Some(v) if v.is_finite() && v >= 0.0) {
                    bad = true;
                    break;
                }
            }
            if bad {
                base_mask[r] = false;
                continue;
            }
        }
    }

    let subpop_mask = if let Some(expr) = subpop_expr {
        let (vp, ip) = parse_subpop_spec(expr);
        let vc = match vp {
            Some(ref v) => Some(ds.column_index(v)?),
            None => None,
        };
        let im = match ip {
            Some(ref cond) => Some(interp.selected_mask(
                ds,
                &Qualifiers {
                    condition: Some(cond.clone()),
                    in_range: None,
                },
            )?),
            None => None,
        };
        let mut sm = vec![false; n_all];
        for r in 0..n_all {
            if !base_mask[r] {
                continue;
            }
            let mut in_s = true;
            if let Some(c) = vc {
                match ds.rows[r][c].as_number() {
                    Some(v) if v != 0.0 => {}
                    Some(_) => in_s = false,
                    None => {
                        base_mask[r] = false;
                        continue;
                    }
                }
            }
            if let Some(ref m) = im {
                if !m[r] {
                    in_s = false;
                }
            }
            sm[r] = in_s;
        }
        Some(sm)
    } else {
        None
    };

    Ok((base_mask, subpop_mask, base_w))
}

/// Apply poststratification or calibration to `base_w` on `sample_rows`.
#[allow(clippy::type_complexity)]
fn apply_design_adjustments(
    ds: &Dataset,
    design: &SvyDesign,
    matrices: &HashMap<String, StataMatrix>,
    sample_rows: &[usize],
    base_w: &[f64],
) -> Result<(Vec<f64>, Option<PoststratResult>, Option<CalibrationResult>), String> {
    if let (Some(ref ps_v), Some(ref pw_v)) = (&design.poststrata, &design.postweight) {
        let ps = apply_poststratification(ds, sample_rows, base_w, ps_v, pw_v)?;
        let eff = ps.weights.clone();
        return Ok((eff, Some(ps), None));
    }
    if let Some(ref cal_spec) = design.calibration {
        let cal = apply_calibration(ds, sample_rows, base_w, cal_spec, matrices)?;
        let eff = cal.weights.clone();
        return Ok((eff, None, Some(cal)));
    }
    Ok((base_w.to_vec(), None, None))
}

/// Residualize a single parameter's raw (unadjusted-weight) linearized score vector
/// for poststratification or calibration, returning `eff_w[i] * z_adj[i]`.
fn adj_weighted_score(
    raw_z: &[f64],
    base_w: &[f64],
    eff_w: &[f64],
    ps: Option<&PoststratResult>,
    cal: Option<&CalibrationResult>,
) -> Vec<f64> {
    if let Some(p) = ps {
        residualize_poststrat_scores(raw_z, base_w, p)
    } else if let Some(c) = cal {
        residualize_calibration_scores(raw_z, c)
    } else {
        raw_z
            .iter()
            .zip(eff_w.iter())
            .map(|(z, w)| z * w)
            .collect()
    }
}

/// Format an integer with thousands commas.
fn fmt_commas_usize(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out.chars().rev().collect()
}

fn fmt_commas_f64(n: f64) -> String {
    if !n.is_finite() {
        return ".".to_string();
    }
    if (n - n.round()).abs() < 0.05 && n.abs() < 1e15 {
        let neg = n < 0.0;
        let s = fmt_commas_usize(n.abs().round() as usize);
        if neg { format!("-{s}") } else { s }
    } else {
        format!("{n:.2}")
    }
}

fn fmt_level_str(level: f64) -> String {
    if (level - level.round()).abs() < 1e-9 {
        format!("{:.0}", level.round())
    } else {
        format!("{level}")
    }
}

/// Print the standard Stata 19 survey estimation header.
fn print_svy_header(
    title: &str,
    n_strata: usize,
    n_psu: usize,
    n_obs: usize,
    n_pop: f64,
    df_r: Option<f64>,
    subpop: Option<(usize, f64)>,
    n_poststrata: Option<usize>,
    n_stdstrata: Option<usize>,
    f_stat: Option<(f64, f64, f64, f64)>, // (df1, df2, F, p)
    n_reps: Option<usize>,
    n_strata_omit: usize,
    has_census: bool,
) {
    println!("{title}");
    if has_census {
        println!(
            "{:<35}{:>22} = {:>11}",
            "Number of strata = 1",
            "Number of obs",
            fmt_commas_usize(n_obs)
        );
    } else {
        let left_s = if let Some(nr) = n_reps {
            format!("Number of replications = {nr:>6}")
        } else {
            format!("Number of strata = {n_strata:>8}")
        };
        println!(
            "{left_s:<38}{:>22} = {:>11}",
            "Number of obs",
            fmt_commas_usize(n_obs)
        );
    }
    let left2 = if let Some(nps) = n_poststrata {
        format!("N. of poststrata = {nps:>8}")
    } else if let Some(nss) = n_stdstrata {
        format!("N. of std strata = {nss:>8}")
    } else if n_reps.is_some() {
        format!("Number of strata = {n_strata:>8}")
    } else {
        format!("Number of PSUs   = {n_psu:>8}")
    };
    println!(
        "{left2:<38}{:>22} = {:>11}",
        "Population size",
        fmt_commas_f64(n_pop)
    );
    if n_strata_omit > 0 {
        println!("Note: {n_strata_omit} strata omitted because they contain no subpopulation members.");
    }
    if has_census {
        println!("Note: 100% sampling rate; standard errors are zero.");
    }
    if let Some((nsub, nsubp)) = subpop {
        println!(
            "{:<38}{:>22} = {:>11}",
            "",
            "Subpop. no. obs",
            fmt_commas_usize(nsub)
        );
        println!(
            "{:<38}{:>22} = {:>11}",
            "",
            "Subpop. size",
            fmt_commas_f64(nsubp)
        );
    }
    if let Some(df) = df_r {
        if df.is_finite() {
            println!("{:<38}{:>22} = {:>11.0}", "", "Design df", df);
        }
    }
    if let Some((df1, df2, fval, pval)) = f_stat {
        let flbl = format!("F({df1:.0}, {df2:.0})");
        println!("{:<38}{flbl:>22} = {:>11.2}", "", fval);
        println!("{:<38}{:>22} = {:>11.4}", "", "Prob > F", pval);
    }
    println!("");
}

/// Build `r(table)` matrix (9 x k) for survey estimation results.
fn build_svy_table_matrix(
    param_names: &[String],
    ests: &[f64],
    ses: &[f64],
    df_r_opt: Option<f64>,
    subpop_df_vec: Option<&[f64]>,
    level: f64,
    eform: bool,
) -> StataMatrix {
    let k = ests.len();
    let alpha = 1.0 - level / 100.0;
    let mut data = vec![f64::NAN; 9 * k];
    let mut col_names = Vec::with_capacity(k);
    let mut col_eqs = Vec::with_capacity(k);
    for j in 0..k {
        let (eq, nm) = split_eq_name(&param_names[j]);
        col_eqs.push(eq);
        col_names.push(nm);
        let b = ests[j];
        let se = ses[j];
        let df_j = subpop_df_vec
            .and_then(|v| v.get(j).copied())
            .filter(|v| v.is_finite() && *v > 0.0)
            .or_else(|| df_r_opt.filter(|v| v.is_finite() && *v > 0.0));
        let (crit, stat, pval) = if let Some(df) = df_j {
            let c = t_inv_two_sided(alpha, df);
            let t = if se > 0.0 && se.is_finite() {
                b / se
            } else {
                f64::NAN
            };
            let p = if t.is_finite() {
                t_two_sided_p(t.abs(), df)
            } else {
                f64::NAN
            };
            (c, t, p)
        } else {
            let c = normal_inv_cdf(1.0 - alpha / 2.0);
            let z = if se > 0.0 && se.is_finite() {
                b / se
            } else {
                f64::NAN
            };
            let p = if z.is_finite() {
                2.0 * (1.0 - normal_cdf(z.abs()))
            } else {
                f64::NAN
            };
            (c, z, p)
        };
        let (b_out, se_out, ll, ul) = if eform {
            let eb = b.exp();
            (eb, eb * se, (b - crit * se).exp(), (b + crit * se).exp())
        } else {
            (b, se, b - crit * se, b + crit * se)
        };
        data[j] = b_out;
        data[k + j] = se_out;
        data[2 * k + j] = stat;
        data[3 * k + j] = pval;
        data[4 * k + j] = ll;
        data[5 * k + j] = ul;
        data[6 * k + j] = df_j.unwrap_or(f64::NAN);
        data[7 * k + j] = crit;
        data[8 * k + j] = if eform { 1.0 } else { 0.0 };
    }
    StataMatrix {
        rows: 9,
        cols: k,
        data,
        row_names: vec![
            "b".into(),
            "se".into(),
            "t".into(),
            "pvalue".into(),
            "ll".into(),
            "ul".into(),
            "df".into(),
            "crit".into(),
            "eform".into(),
        ],
        row_eqs: vec![String::new(); 9],
        col_names,
        col_eqs,
    }
}

/// Helper to make a `FittedRegression` snapshot from `svy:` results so postestimation
/// commands (`lincom`, `nlcom`, `test`, `testnl`) work uniformly.
fn make_synthetic_svy_reg(
    kind: ModelKind,
    depvar: &str,
    param_names: &[String],
    coefs: &[f64],
    vcov_flat: &[f64],
    sample_mask: &[bool],
    n_obs: usize,
    df_r: Option<f64>,
) -> FittedRegression {
    let k = coefs.len();
    let mut vcov = vec![vec![0.0_f64; k]; k];
    let mut ses = vec![f64::NAN; k];
    for a in 0..k {
        for b in 0..k {
            vcov[a][b] = vcov_flat[a * k + b];
        }
        if vcov[a][a] >= 0.0 && vcov[a][a].is_finite() {
            ses[a] = vcov[a][a].sqrt();
        }
    }
    let df_ri = df_r
        .filter(|v| v.is_finite() && *v > 0.0)
        .map(|v| v.round() as usize)
        .unwrap_or(0);
    FittedRegression {
        kind,
        depvar_col: 0,
        depvar_name: depvar.to_string(),
        term_names: param_names.to_vec(),
        terms: Vec::new(),
        coefs: coefs.to_vec(),
        ses,
        vcov,
        noconstant: true,
        sample_mask: sample_mask.to_vec(),
        n_obs,
        df_m: k,
        df_r: df_ri,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: f64::NAN,
        r2_a: f64::NAN,
        rmse: f64::NAN,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: k,
        vce: VceMode::Robust,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    }
}

/// Extract balanced/replicate weight matrix (`R` columns) from dataset.
fn extract_rep_weight_cols(ds: &Dataset, vars: &[String]) -> Result<Vec<usize>, String> {
    let mut cols = Vec::with_capacity(vars.len());
    for v in vars {
        cols.push(ds.column_index(v)?);
    }
    Ok(cols)
}

impl Interpreter {
    // =========================================================================
    // 1. svyset — [SVY] svyset
    // =========================================================================
    pub(super) fn exec_svyset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Query mode
        if trimmed.is_empty() {
            let Some(ref d) = self.svy_design else {
                if !quiet {
                    emit_svy_line("no survey characteristics are set");
                }
                self.r_results.clear();
                self.r_results
                    .insert("settings".to_string(), Cell::String("".to_string()));
                return Ok(());
            };
            if !quiet {
                for line in d.format_query_lines() {
                    emit_svy_line(&line);
                }
            }
            self.r_results = svyset_returns(d);
            return Ok(());
        }

        // Check for standalone clear / clear(opnames) / noclear
        let stage_strs = split_stages_pipe(trimmed);
        let (first_main, first_opts) = split_comma(&stage_strs[0]);
        let first_opts_toks = split_option_tokens(first_opts);

        let mut is_clear = false;
        let mut is_noclear = false;
        let mut clear_ops: Option<Vec<String>> = None;
        for tok in &first_opts_toks {
            let low = tok.to_ascii_lowercase();
            if low == "clear" {
                is_clear = true;
            } else if low == "noclear" {
                is_noclear = true;
            } else if let Some(inner) = parse_paren_option(tok, &["clear"]) {
                clear_ops = Some(
                    inner
                        .split_whitespace()
                        .map(|s| s.to_ascii_lowercase())
                        .collect(),
                );
            }
        }

        if is_clear && first_main.trim().is_empty() && stage_strs.len() == 1 {
            self.svy_design = None;
            if let Some(ds) = self.dataset.as_mut() {
                clear_svy_characteristics(ds);
            }
            self.r_results.clear();
            self.r_results
                .insert("settings".to_string(), Cell::String("_n".to_string()));
            return Ok(());
        }

        if let Some(ref ops) = clear_ops {
            if first_main.trim().is_empty() && stage_strs.len() == 1 {
                let mut d = self.svy_design.clone().unwrap_or_default();
                for op in ops {
                    match op.as_str() {
                        "vce" => d.vce = None,
                        "mse" => d.mse = false,
                        "dof" => d.dof = None,
                        "dofsubpop" => d.dofsubpop = false,
                        "singleunit" => d.singleunit = None,
                        "poststrata" => d.poststrata = None,
                        "postweight" => d.postweight = None,
                        "brrweight" => {
                            d.brrweight.clear();
                            d.brrweight_raw = None;
                        }
                        "fay" => d.fay = None,
                        "bsrweight" => {
                            d.bsrweight.clear();
                            d.bsrweight_raw = None;
                        }
                        "bsn" => d.bsn = None,
                        "jkrweight" => {
                            d.jkrweight.clear();
                            d.jkrweight_raw = None;
                            d.jkr_meta.clear();
                        }
                        "sdrweight" => {
                            d.sdrweight.clear();
                            d.sdrweight_raw = None;
                        }
                        "sdrfpc" => d.sdrfpc = None,
                        "rake" | "regress" | "calibration" => d.calibration = None,
                        "weight" | "pweight" => {
                            d.pweight = None;
                            d.wtype = None;
                        }
                        "strata" | "strata1" => {
                            d.strata = None;
                            if let Some(s0) = d.stages.first_mut() {
                                s0.strata = None;
                            }
                        }
                        "fpc" | "fpc1" => {
                            d.fpc = None;
                            if let Some(s0) = d.stages.first_mut() {
                                s0.fpc = None;
                            }
                        }
                        "su1" | "psu" => {
                            d.psu = None;
                            if let Some(s0) = d.stages.first_mut() {
                                s0.su = "_n".to_string();
                            }
                        }
                        "all" => d = SvyDesign::default(),
                        other => {
                            return Err(rc_err(198, format!("invalid clear({other}) option")));
                        }
                    }
                }
                if let Some(ds) = self.dataset.as_mut() {
                    persist_svy_characteristics(ds, &d);
                }
                self.svy_design = Some(d);
                return self.exec_svyset("", quiet);
            }
        }

        let ds_ref = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;

        let mut d = if is_noclear {
            self.svy_design.clone().unwrap_or_default()
        } else {
            SvyDesign::default()
        };

        let modifying_design = !first_main.trim().is_empty() || stage_strs.len() > 1;
        let mut stages: Vec<SvyStage> = if modifying_design {
            Vec::with_capacity(stage_strs.len())
        } else {
            d.stages.clone()
        };

        let mut saw_poststrata_opt = false;
        let mut saw_postweight_opt = false;
        let mut saw_stage1_no_fpc_multi = false;
        let mut stage0_used_bracket = false;

        for (si, stage_raw) in stage_strs.iter().enumerate() {
            let (s_main, s_opts) = split_comma(stage_raw);
            let mut s_main_str = s_main.trim().to_string();
            let mut st_weight: Option<String> = None;
            // Extract optional weight spec `[pw=var]` / `[iw=var]` on any stage
            if let Some(lb) = s_main_str.find('[') {
                let rb = s_main_str
                    .find(']')
                    .ok_or_else(|| rc_err(198, "unmatched '[' in svyset weight"))?;
                let wspec = s_main_str[lb + 1..rb].trim();
                let (wt_raw, wv_raw) = wspec
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, format!("invalid weight spec [{wspec}]")))?;
                let wt_low = wt_raw.trim().to_ascii_lowercase();
                let wtype = if wt_low.starts_with('p') {
                    "pweight"
                } else if wt_low.starts_with('i') {
                    "iweight"
                } else if wt_low.starts_with('f') {
                    return Err(rc_err(101, "fweights not allowed with svyset"));
                } else if wt_low.starts_with('a') {
                    return Err(rc_err(101, "aweights not allowed with svyset"));
                } else {
                    return Err(rc_err(198, format!("invalid weight type {wt_raw}")));
                };
                let wv = wv_raw.trim();
                let c = ds_ref.column_index(wv)?;
                let wname = ds_ref.variables[c].name.clone();
                if si == 0 {
                    d.pweight = Some(wname.clone());
                    d.wtype = Some(wtype.to_string());
                    stage0_used_bracket = true;
                } else if d.wtype.is_none() {
                    d.wtype = Some(wtype.to_string());
                }
                st_weight = Some(wname);
                s_main_str = format!("{} {}", &s_main_str[..lb], &s_main_str[rb + 1..])
                    .trim()
                    .to_string();
            }
            let su_tok = s_main_str.split_whitespace().next().unwrap_or("").trim();
            let su_name = if su_tok.is_empty() || su_tok == "_n" {
                "_n".to_string()
            } else {
                let c = ds_ref.column_index(su_tok)?;
                ds_ref.variables[c].name.clone()
            };

            let mut st_strata: Option<String> = None;
            let mut st_fpc: Option<String> = None;

            for opt in split_option_tokens(s_opts) {
                let low = opt.to_ascii_lowercase();
                if low == "noclear" || low == "clear" {
                    continue;
                }
                if let Some(inner) = parse_paren_option(&opt, &["clear"]) {
                    for op in inner.split_whitespace() {
                        match op.to_ascii_lowercase().as_str() {
                            "poststrata" => d.poststrata = None,
                            "postweight" => d.postweight = None,
                            "vce" => d.vce = None,
                            "mse" => d.mse = false,
                            "dof" => d.dof = None,
                            "dofsubpop" => d.dofsubpop = false,
                            "singleunit" => d.singleunit = None,
                            "brrweight" => {
                                d.brrweight.clear();
                                d.brrweight_raw = None;
                            }
                            "bsrweight" => {
                                d.bsrweight.clear();
                                d.bsrweight_raw = None;
                            }
                            "jkrweight" => {
                                d.jkrweight.clear();
                                d.jkrweight_raw = None;
                                d.jkr_meta.clear();
                            }
                            "sdrweight" => {
                                d.sdrweight.clear();
                                d.sdrweight_raw = None;
                            }
                            "rake" | "regress" => d.calibration = None,
                            _ => {}
                        }
                    }
                    continue;
                }
                if let Some(inner) = parse_paren_option(&opt, &["strata", "strat", "str"]) {
                    let vn = inner.trim();
                    let c = ds_ref.column_index(vn)?;
                    st_strata = Some(ds_ref.variables[c].name.clone());
                } else if let Some(inner) = parse_paren_option(&opt, &["fpc"]) {
                    let vn = inner.trim();
                    let c = ds_ref.column_index(vn)?;
                    st_fpc = Some(ds_ref.variables[c].name.clone());
                } else if let Some(inner) = parse_paren_option(&opt, &["weight", "wt"]) {
                    let vn = inner.trim();
                    let c = ds_ref.column_index(vn)?;
                    st_weight = Some(ds_ref.variables[c].name.clone());
                    if si == 0 {
                        d.pweight = Some(ds_ref.variables[c].name.clone());
                        d.wtype = Some("pweight".to_string());
                        d.pweight_is_overall = false;
                    }
                } else if si == 0 || si + 1 == stage_strs.len() {
                    if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                        let v = inner.trim().to_ascii_lowercase();
                        let canon = match v.as_str() {
                            "lin" | "line" | "linea" | "linear" | "lineari" | "lineariz"
                            | "linearize" | "linearized" => "linearized",
                            "brr" => "brr",
                            "jk" | "jkn" | "jknif" | "jknife" | "jack" | "jackk" | "jackkn"
                            | "jackkni" | "jackknif" | "jackknife" => "jackknife",
                            "bs" | "boot" | "boots" | "bootst" | "bootstr" | "bootstra"
                            | "bootstrap" => "bootstrap",
                            "sdr" => "sdr",
                            _ => {
                                return Err(rc_err(
                                    198,
                                    format!("vcetype '{inner}' not allowed"),
                                ));
                            }
                        };
                        d.vce = Some(canon.to_string());
                    } else if low == "mse" {
                        d.mse = true;
                    } else if low == "nomse" {
                        d.mse = false;
                    } else if let Some(inner) = parse_paren_option(&opt, &["dof"]) {
                        let df: f64 = inner
                            .trim()
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid dof({inner})")))?;
                        if !df.is_finite() || df <= 0.0 {
                            return Err(rc_err(198, "dof() must be positive"));
                        }
                        d.dof = Some(df);
                    } else if low == "dofsubpop" {
                        d.dofsubpop = true;
                    } else if low == "nodofsubpop" {
                        d.dofsubpop = false;
                    } else if let Some(inner) =
                        parse_paren_option(&opt, &["singleunit", "single", "su"])
                    {
                        let m = inner.trim().to_ascii_lowercase();
                        let canon = match m.as_str() {
                            "missing" | "mis" => "missing",
                            "certainty" | "cer" | "cert" => "certainty",
                            "scaled" | "sca" | "scale" => "scaled",
                            "centered" | "cen" | "cent" => "centered",
                            _ => {
                                return Err(rc_err(
                                    198,
                                    format!("invalid singleunit({inner})"),
                                ));
                            }
                        };
                        d.singleunit = Some(canon.to_string());
                    } else if let Some(inner) =
                        parse_paren_option(&opt, &["poststrata", "poststr", "post"])
                    {
                        let c = ds_ref.column_index(inner.trim())?;
                        d.poststrata = Some(ds_ref.variables[c].name.clone());
                        saw_poststrata_opt = true;
                    } else if let Some(inner) =
                        parse_paren_option(&opt, &["postweight", "postw"])
                    {
                        let c = ds_ref.column_index(inner.trim())?;
                        d.postweight = Some(ds_ref.variables[c].name.clone());
                        saw_postweight_opt = true;
                    } else if let Some(inner) =
                        parse_paren_option(&opt, &["brrweight", "brrw"])
                    {
                        let vars = expand_svy_varlist(ds_ref, &inner)?;
                        d.brrweight = vars;
                        d.brrweight_raw = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["fay"]) {
                        let f: f64 = inner
                            .trim()
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid fay({inner})")))?;
                        if !f.is_finite() || f < 0.0 || f > 2.0 || (f - 1.0).abs() < 1e-12 {
                            return Err(rc_err(
                                198,
                                "fay() must satisfy 0 <= # <= 2 and # != 1",
                            ));
                        }
                        d.fay = Some(f);
                    } else if let Some(inner) =
                        parse_paren_option(&opt, &["bsrweight", "bsrw"])
                    {
                        let vars = expand_svy_varlist(ds_ref, &inner)?;
                        d.bsrweight = vars;
                        d.bsrweight_raw = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["bsn"]) {
                        let n: usize = inner
                            .trim()
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid bsn({inner})")))?;
                        if n == 0 {
                            return Err(rc_err(198, "bsn() must be a positive integer"));
                        }
                        d.bsn = Some(n);
                    } else if let Some(inner) =
                        parse_paren_option(&opt, &["jkrweight", "jkrw"])
                    {
                        let (vpart, jopts) = split_comma(&inner);
                        let vars = expand_svy_varlist(ds_ref, vpart.trim())?;
                        let mut stratum_nl: Option<Vec<f64>> = None;
                        let mut fpc_nl: Option<Vec<f64>> = None;
                        let mut mult_nl: Option<Vec<f64>> = None;
                        let mut reset = false;
                        for jo in split_option_tokens(jopts) {
                            if jo.eq_ignore_ascii_case("reset") {
                                reset = true;
                            } else if let Some(iv) =
                                parse_paren_option(&jo, &["stratum", "strat", "str"])
                            {
                                stratum_nl = Some(parse_svy_numlist(&iv)?);
                            } else if let Some(iv) = parse_paren_option(&jo, &["fpc"]) {
                                fpc_nl = Some(parse_svy_numlist(&iv)?);
                            } else if let Some(iv) =
                                parse_paren_option(&jo, &["multiplier", "mult"])
                            {
                                mult_nl = Some(parse_svy_numlist(&iv)?);
                            } else {
                                return Err(rc_err(
                                    198,
                                    format!("invalid jkrweight() option: {jo}"),
                                ));
                            }
                        }
                        if reset {
                            d.jkr_meta.clear();
                        }
                        for (idx, vn) in vars.iter().enumerate() {
                            let entry = d.jkr_meta.entry(vn.clone()).or_default();
                            if let Some(ref sl) = stratum_nl {
                                let val = if sl.len() == 1 {
                                    sl[0]
                                } else {
                                    *sl.get(idx).ok_or_else(|| {
                                        rc_err(198, "jkrweight stratum() length mismatch")
                                    })?
                                };
                                entry.stratum = Some(val);
                            }
                            if let Some(ref fl) = fpc_nl {
                                let val = if fl.len() == 1 {
                                    fl[0]
                                } else {
                                    *fl.get(idx).ok_or_else(|| {
                                        rc_err(198, "jkrweight fpc() length mismatch")
                                    })?
                                };
                                entry.fpc = Some(val);
                            }
                            if let Some(ref ml) = mult_nl {
                                let val = if ml.len() == 1 {
                                    ml[0]
                                } else {
                                    *ml.get(idx).ok_or_else(|| {
                                        rc_err(198, "jkrweight multiplier() length mismatch")
                                    })?
                                };
                                entry.multiplier = Some(val);
                            }
                        }
                        d.jkrweight = vars;
                        d.jkrweight_raw = Some(inner.trim().to_string());
                    } else if let Some(inner) =
                        parse_paren_option(&opt, &["sdrweight", "sdrw"])
                    {
                        let (vpart, sopts) = split_comma(&inner);
                        let vars = expand_svy_varlist(ds_ref, vpart.trim())?;
                        for so in split_option_tokens(sopts) {
                            if let Some(iv) = parse_paren_option(&so, &["fpc"]) {
                                let f: f64 = iv.trim().parse().map_err(|_| {
                                    rc_err(198, format!("invalid sdrweight fpc({iv})"))
                                })?;
                                if !f.is_finite() || !(0.0..=1.0).contains(&f) {
                                    return Err(rc_err(198, "sdrweight fpc() must be in [0, 1]"));
                                }
                                d.sdrfpc = Some(f);
                            } else {
                                return Err(rc_err(
                                    198,
                                    format!("invalid sdrweight() option: {so}"),
                                ));
                            }
                        }
                        d.sdrweight = vars;
                        d.sdrweight_raw = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["rake"]) {
                        d.calibration = Some(parse_calibration_spec("rake", &inner)?);
                    } else if let Some(inner) = parse_paren_option(&opt, &["regress", "reg"]) {
                        d.calibration = Some(parse_calibration_spec("regress", &inner)?);
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                } else {
                    return Err(rc_err(
                        198,
                        format!("option {opt} not allowed in stage {}", si + 1),
                    ));
                }
            }

            if modifying_design {
                if si == 0 {
                    d.psu = Some(su_name.clone());
                    d.strata = st_strata.clone();
                    d.fpc = st_fpc.clone();
                }
                stages.push(SvyStage {
                    su: su_name,
                    strata: st_strata,
                    fpc: st_fpc,
                    weight: st_weight,
                });
            } else if si == 0 {
                if stages.is_empty() {
                    stages.push(SvyStage {
                        su: d.psu.clone().unwrap_or_else(|| "_n".to_string()),
                        strata: d.strata.clone(),
                        fpc: d.fpc.clone(),
                        weight: d.pweight.clone(),
                    });
                }
                if st_strata.is_some() {
                    d.strata = st_strata.clone();
                    stages[0].strata = st_strata;
                }
                if st_fpc.is_some() {
                    d.fpc = st_fpc.clone();
                    stages[0].fpc = st_fpc;
                }
                if st_weight.is_some() && !d.pweight_is_overall {
                    stages[0].weight = st_weight;
                }
            }
        }

        if saw_poststrata_opt != saw_postweight_opt && (d.poststrata.is_some() != d.postweight.is_some()) {
            return Err(rc_err(
                198,
                "poststrata() and postweight() must be specified together",
            ));
        }

        if modifying_design {
            if stages.len() > 1
                && stages[0]
                    .fpc
                    .as_deref()
                    .map(|s| s.trim().is_empty())
                    .unwrap_or(true)
            {
                saw_stage1_no_fpc_multi = true;
            }
            let any_later_weight = stages.iter().skip(1).any(|s| s.weight.is_some());
            d.pweight_is_overall = stage0_used_bracket && stages.len() >= 2 && !any_later_weight;
            d.stages = stages;
        }

        if let Some(ds_mut) = self.dataset.as_mut() {
            persist_svy_characteristics(ds_mut, &d);
        }
        self.svy_design = Some(d);
        if saw_stage1_no_fpc_multi && !quiet {
            emit_svy_line("note: stage 1 is sampled with replacement; further stages will be ignored for");
            emit_svy_line("      variance estimation.");
        }
        self.exec_svyset("", quiet)
    }

    // =========================================================================
    // 2. svydescribe — [SVY] svydescribe
    // =========================================================================
    pub(super) fn exec_svydescribe(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let design = self
            .svy_design
            .clone()
            .ok_or_else(|| rc_err(119, "data not set up for svy, use svyset"))?;
        let (main, options) = split_comma(rest);
        let mut stage_num: usize = 1;
        let mut only_single = false;
        let mut finalstage = false;
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "single" || low == "sing" || low == "si" {
                only_single = true;
            } else if low == "finalstage" || low == "final" {
                finalstage = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stage", "st"]) {
                stage_num = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid stage({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let n_stages = design.n_stages();
        if stage_num == 0 || stage_num > n_stages {
            return Err(rc_err(
                198,
                format!("stage() must be between 1 and {n_stages}"),
            ));
        }
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_all = ds.row_count();
        let vars: Vec<String> = if varlist_raw.trim().is_empty() {
            Vec::new()
        } else {
            expand_svy_varlist(ds, &varlist_raw)?
        };
        let var_cols: Vec<usize> = vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        let (base_mask, _, _) =
            build_svy_sample_masks(self, ds, &design, &qualifiers, None, None)?;
        let n_in_qual = {
            let qm = self.selected_mask(ds, &qualifiers)?;
            qm.iter().filter(|&&b| b).count()
        };
        let n_omitted = n_in_qual.saturating_sub(base_mask.iter().filter(|&&b| b).count());

        let all_rows: Vec<usize> = (0..n_all).filter(|&r| base_mask[r]).collect();
        let stage_cols = StageColumns::extract(ds, &design, &all_rows, true)?;
        let s_idx = stage_num - 1;
        let sc = &stage_cols.stages[s_idx];

        // Compute stratum -> unit -> (complete_obs, missing_obs, row_indices)
        let mut parent_path: Vec<u64> = vec![0u64; all_rows.len()];
        for si in 0..s_idx {
            let psc = &stage_cols.stages[si];
            let mut map: HashMap<(u64, &str, &str), u64> = HashMap::new();
            let mut next_id = 1u64;
            let mut next_path = vec![0u64; all_rows.len()];
            for i in 0..all_rows.len() {
                let key = (
                    parent_path[i],
                    psc.strata_keys[i].as_str(),
                    psc.su_keys[i].as_str(),
                );
                let id = *map.entry(key).or_insert_with(|| {
                    let v = next_id;
                    next_id += 1;
                    v
                });
                next_path[i] = id;
            }
            parent_path = next_path;
        }

        // Group strata at stage_num
        let mut strata_order: Vec<(u64, String)> = Vec::new();
        let mut strata_map: HashMap<(u64, String), usize> = HashMap::new();
        struct StratumDesc {
            key: String,
            fpc: Option<f64>,
            units: BTreeMap<String, (usize, usize, Vec<usize>)>, // (complete, missing, orig_rows)
        }
        let mut strata_desc: Vec<StratumDesc> = Vec::new();

        for (i, &orig_r) in all_rows.iter().enumerate() {
            let sk = sc.strata_keys[i].clone();
            let pk = (parent_path[i], sk.clone());
            let sid = match strata_map.get(&pk) {
                Some(&id) => id,
                None => {
                    let id = strata_desc.len();
                    strata_map.insert(pk.clone(), id);
                    strata_order.push(pk);
                    strata_desc.push(StratumDesc {
                        key: sk,
                        fpc: sc.fpc_vals[i],
                        units: BTreeMap::new(),
                    });
                    id
                }
            };
            let is_complete = var_cols.iter().all(|&c| !ds.rows[orig_r][c].is_missing());
            let entry = strata_desc[sid]
                .units
                .entry(sc.su_keys[i].clone())
                .or_insert((0, 0, Vec::new()));
            if is_complete {
                entry.0 += 1;
            } else {
                entry.1 += 1;
            }
            entry.2.push(orig_r);
        }

        let mut total_strata = 0usize;
        let mut total_units = 0usize;
        let mut total_units_omitted = 0usize;
        let mut total_single = 0usize;
        let mut total_certain = 0usize;
        let mut total_comp_obs = 0usize;
        let mut total_miss_obs = 0usize;
        let mut all_sizes: Vec<usize> = Vec::new();
        let mut gen_vals = vec![Cell::Missing; n_all];

        let mut lines = Vec::new();
        if !quiet {
            if finalstage {
                emit_svy_line("Survey: Describing final stage sampling units");
            } else {
                emit_svy_line(&format!("Survey: Describing stage {stage_num} sampling units"));
            }
            emit_svy_line("");
            for l in design.format_query_lines() {
                emit_svy_line(&l);
            }
            emit_svy_line("");
            if finalstage {
                emit_svy_line("  Stratum   # units     Obs     # obs");
                emit_svy_line("----------------------------------------");
            } else if vars.is_empty() {
                emit_svy_line("  Stratum   # units     # obs     Min   Mean   Max");
                emit_svy_line("--------------------------------------------------");
            } else {
                emit_svy_line("  Stratum   # units   # omitted  # complete  # missing   Min   Mean   Max");
                emit_svy_line("-------------------------------------------------------------------------");
            }
        }

        for st in &strata_desc {
            // Only count units with >= 1 complete obs when varlist given (Stata behavior)
            type UnitRef<'a> = (&'a String, &'a (usize, usize, Vec<usize>));
            let (active_units, st_omitted): (Vec<UnitRef<'_>>, usize) =
                if vars.is_empty() || finalstage {
                    (st.units.iter().collect(), 0)
                } else {
                    let act: Vec<_> = st.units.iter().filter(|(_, (c, _, _))| *c > 0).collect();
                    let om = st.units.len() - act.len();
                    (act, om)
                };
            let nh = active_units.len();
            if nh == 0 {
                total_units_omitted += st_omitted;
                continue;
            }
            let f_h = fpc_rate(st.fpc, nh);
            let is_cert = f_h >= 1.0 - 1e-12;
            let is_single = nh == 1 && !is_cert;
            total_strata += 1;
            total_units += nh;
            total_units_omitted += st_omitted;
            if is_cert {
                total_certain += 1;
            } else if is_single {
                total_single += 1;
            }

            let mut st_miss_omitted = 0usize;
            if !vars.is_empty() && !finalstage {
                for (c, m, _) in st.units.values() {
                    if *c == 0 {
                        st_miss_omitted += *m;
                    }
                }
            }
            let mut st_comp_obs = 0usize;
            let mut st_miss_obs = st_miss_omitted;
            for (_, (c, m, rows)) in &active_units {
                st_comp_obs += *c;
                st_miss_obs += *m;
                all_sizes.push(*c);
                let flag = if is_single { 1.0 } else { 0.0 };
                for &r in rows {
                    gen_vals[r] = Cell::Number(flag);
                }
            }
            total_comp_obs += st_comp_obs;
            total_miss_obs += st_miss_obs;
            if only_single && !is_single {
                continue;
            }

            let mark = if is_single { "*" } else { " " };
            if finalstage {
                for (uk, (c, m, _)) in &active_units {
                    lines.push(format!(
                        "{:>8} {:>8}{mark} {:>7} {:>9}",
                        st.key,
                        uk,
                        c + m,
                        c
                    ));
                }
            } else {
                let sizes: Vec<usize> = active_units.iter().map(|(_, (c, _, _))| *c).collect();
                let min_s = sizes.iter().copied().min().unwrap_or(0);
                let max_s = sizes.iter().copied().max().unwrap_or(0);
                let mean_s = (st_comp_obs as f64) / (nh as f64);
                if vars.is_empty() {
                    lines.push(format!(
                        "{:>8} {:>8}{mark} {:>9} {:>5} {:>6.1} {:>5}",
                        st.key, nh, st_comp_obs, min_s, mean_s, max_s
                    ));
                } else {
                    lines.push(format!(
                        "{:>8} {:>8}{mark} {:>11} {:>12} {:>10} {:>5} {:>6.1} {:>5}",
                        st.key, nh, st_omitted, st_comp_obs, st_miss_obs, min_s, mean_s, max_s
                    ));
                }
            }
        }
        if !quiet {
            for l in &lines {
                emit_svy_line(l);
            }
            let min_all = all_sizes.iter().copied().min().unwrap_or(0);
            let max_all = all_sizes.iter().copied().max().unwrap_or(0);
            let mean_all = if total_units > 0 {
                (total_comp_obs as f64) / (total_units as f64)
            } else {
                0.0
            };
            if finalstage {
                emit_svy_line(&"-".repeat(40));
                emit_svy_line(&format!(
                    "{total_strata:>8}  {total_units:>8}  {total_comp_obs:>7} {total_miss_obs:>9}"
                ));
            } else {
                emit_svy_line(&"-".repeat(if vars.is_empty() { 50 } else { 73 }));
                if vars.is_empty() {
                    emit_svy_line(&format!(
                        "{total_strata:>8}  {total_units:>8} {:>9} {:>5} {:>6.1} {:>5}",
                        total_comp_obs, min_all, mean_all, max_all
                    ));
                } else {
                    emit_svy_line(&format!(
                        "{total_strata:>8}  {total_units:>8} {:>11} {:>12} {:>10} {:>5} {:>6.1} {:>5}",
                        total_units_omitted, total_comp_obs, total_miss_obs, min_all, mean_all, max_all
                    ));
                }
            }
            if n_omitted > 0 {
                emit_svy_line(&format!(
                    "note: {n_omitted} observations omitted because of missing values in survey design variables."
                ));
            }
        }

        if let Some(gv) = gen_var {
            let ds_mut = self.dataset.as_mut().unwrap();
            if ds_mut.variable_index(&gv).is_some() {
                return Err(rc_err(110, format!("variable {gv} already defined")));
            }
            ds_mut.add_variable(gv, VariableType::Byte, gen_vals)?;
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(all_rows.len() as f64));
        self.r_results
            .insert("N_strata".to_string(), Cell::Number(total_strata as f64));
        self.r_results
            .insert("N_units".to_string(), Cell::Number(total_units as f64));
        self.r_results
            .insert("N_single".to_string(), Cell::Number(total_single as f64));
        self.r_results
            .insert("N_certain".to_string(), Cell::Number(total_certain as f64));
        self.r_results
            .insert("N_complete".to_string(), Cell::Number(total_comp_obs as f64));
        self.r_results
            .insert("N_missing".to_string(), Cell::Number(total_miss_obs as f64));
        self.r_results
            .insert("stage".to_string(), Cell::Number(stage_num as f64));
        Ok(())
    }

    // =========================================================================
    // 3. svymarkout — [SVY] svymarkout
    // =========================================================================
    pub(super) fn exec_svymarkout(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let markvar = rest.trim();
        if markvar.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        let design = self
            .svy_design
            .clone()
            .ok_or_else(|| rc_err(119, "data not set up for svy, use svyset"))?;
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let mcol = ds_mut.column_index(markvar)?;
        let n_all = ds_mut.row_count();

        let mut check_cols: Vec<(usize, bool)> = Vec::new(); // (col, must_be_positive)
        let eff_stages = effective_stages(&design);
        for st in &eff_stages {
            if !st.su.is_empty() && st.su != "_n" {
                check_cols.push((ds_mut.column_index(&st.su)?, false));
            }
            if let Some(ref s) = st.strata {
                check_cols.push((ds_mut.column_index(s)?, false));
            }
            if let Some(ref f) = st.fpc {
                check_cols.push((ds_mut.column_index(f)?, false));
            }
            if let Some(ref w) = st.weight {
                check_cols.push((ds_mut.column_index(w)?, true));
            }
        }
        if let Some(ref w) = design.pweight {
            check_cols.push((ds_mut.column_index(w)?, true));
        }
        if let Some(ref ps) = design.poststrata {
            check_cols.push((ds_mut.column_index(ps)?, false));
        }
        if let Some(ref pw) = design.postweight {
            check_cols.push((ds_mut.column_index(pw)?, true));
        }
        let vce = design.effective_vce();
        let rw_list: &[String] = match vce.as_str() {
            "brr" => &design.brrweight,
            "bootstrap" => &design.bsrweight,
            "jackknife" => &design.jkrweight,
            "sdr" => &design.sdrweight,
            _ => &[],
        };
        for vn in rw_list {
            check_cols.push((ds_mut.column_index(vn)?, false));
        }

        for r in 0..n_all {
            if matches!(ds_mut.rows[r][mcol].as_number(), Some(v) if v == 0.0) {
                continue;
            }
            let mut drop_row = false;
            for &(c, must_pos) in &check_cols {
                let cell = &ds_mut.rows[r][c];
                if cell.is_missing() {
                    drop_row = true;
                    break;
                }
                if must_pos {
                    if let Some(v) = cell.as_number() {
                        if !v.is_finite() || v <= 0.0 {
                            drop_row = true;
                            break;
                        }
                    }
                }
            }
            if drop_row {
                ds_mut.rows[r][mcol] = Cell::Number(0.0);
            }
        }
        self.s_results.clear();
        if let Some(ref w) = design.pweight {
            self.s_results
                .insert("weight".to_string(), Cell::String(w.clone()));
        }
        Ok(())
    }

    // =========================================================================
    // 4. svy / brr / sdr prefix & replay
    // =========================================================================
    pub(super) fn exec_brr(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_svy_rep_standalone(RepMethod::Brr, rest, quiet)
    }

    pub(super) fn exec_sdr(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_svy_rep_standalone(RepMethod::Sdr, rest, quiet)
    }

    fn exec_svy_rep_standalone(
        &mut self,
        method: RepMethod,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (prefix_part, after_colon) = split_svy_prefix(rest);
        if after_colon.is_empty() {
            return Err(rc_err(198, format!("{} requires a command after ':'", method.as_str())));
        }
        let (exp_part, opts_part) = split_comma(prefix_part);
        let design = self.svy_design.clone().unwrap_or_default();
        self.exec_svy_rep(
            method,
            &design,
            exp_part.trim(),
            opts_part,
            after_colon,
            false,
            quiet,
        )
    }

    pub(super) fn exec_svy(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Check if this is a replay: `svy` or `svy, opts` (no `:`)
        let (prefix_part, after_colon) = split_svy_prefix(trimmed);
        if prefix_part.is_empty() && (trimmed.is_empty() || trimmed.starts_with(',')) {
            let opts_raw = trimmed.strip_prefix(',').unwrap_or("").trim();
            return self.exec_svy_replay(opts_raw, quiet);
        }

        let design = self
            .svy_design
            .clone()
            .ok_or_else(|| rc_err(119, "data not set up for svy, use svyset"))?;

        // Parse optional vcetype and exp_list before `,` in prefix_part
        let (p_main, p_opts) = split_comma(prefix_part);
        let (first_p, rest_p) = split_word(p_main.trim());
        let first_p_low = first_p.to_ascii_lowercase();
        let (vce_override, exp_list_str): (Option<RepMethod>, &str) = match first_p_low.as_str() {
            "brr" => (Some(RepMethod::Brr), rest_p.trim()),
            "jackknife" | "jknife" | "jk" => (Some(RepMethod::Jackknife), rest_p.trim()),
            "bootstrap" | "bs" => (Some(RepMethod::Bootstrap), rest_p.trim()),
            "sdr" => (Some(RepMethod::Sdr), rest_p.trim()),
            "linearized" | "lin" => (None, rest_p.trim()),
            _ => (None, p_main.trim()),
        };
        let explicit_linearized = first_p_low == "linearized" || first_p_low == "lin";
        let eff_rep_method = if explicit_linearized {
            None
        } else {
            vce_override.or_else(|| match design.effective_vce().as_str() {
                "brr" => Some(RepMethod::Brr),
                "jackknife" | "jknife" => Some(RepMethod::Jackknife),
                "bootstrap" | "bs" => Some(RepMethod::Bootstrap),
                "sdr" => Some(RepMethod::Sdr),
                _ => None,
            })
        };

        // Check if `svy` options override `vce(...)`
        let mut srs_opt = false;
        let mut rep_override = eff_rep_method;
        for opt in split_option_tokens(p_opts) {
            if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let v = inner.trim().to_ascii_lowercase();
                rep_override = match v.as_str() {
                    "linearized" | "lin" => None,
                    "brr" => Some(RepMethod::Brr),
                    "jackknife" | "jknife" | "jk" => Some(RepMethod::Jackknife),
                    "bootstrap" | "bs" => Some(RepMethod::Bootstrap),
                    "sdr" => Some(RepMethod::Sdr),
                    _ => return Err(rc_err(198, format!("invalid vce({inner})"))),
                };
            } else if opt.eq_ignore_ascii_case("srs") {
                srs_opt = true;
            }
        }

        if let Some(rm) = rep_override {
            if !srs_opt {
                return self.exec_svy_rep(
                    rm,
                    &design,
                    exp_list_str,
                    p_opts,
                    after_colon,
                    true,
                    quiet,
                );
            }
        }

        // Linearized survey execution
        let eff_design = if srs_opt {
            SvyDesign {
                psu: Some("_n".to_string()),
                strata: None,
                fpc: None,
                pweight: design.pweight.clone(),
                wtype: design.wtype.clone(),
                vce: Some("linearized".to_string()),
                singleunit: design.singleunit.clone(),
                dof: design.dof,
                dofsubpop: design.dofsubpop,
                stages: vec![SvyStage {
                    su: "_n".to_string(),
                    strata: None,
                    fpc: None,
                    weight: design.pweight.clone(),
                }],
                ..Default::default()
            }
        } else {
            design.clone()
        };

        // Parse linearized svy prefix options
        let mut subpop_expr: Option<String> = None;
        let mut noadjust = false;
        let mut dof_override: Option<f64> = eff_design.dof;
        let mut dofsubpop = eff_design.dofsubpop;
        let mut prefix_level = self.level;
        let mut prefix_or = false;
        let mut prefix_hr = false;
        let mut prefix_irr = false;
        let mut prefix_rrr = false;
        let mut prefix_eform = false;
        let mut prefix_coef = false;
        let mut noheader = false;
        let mut nolegend = false;
        for opt in split_option_tokens(p_opts) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["subpop", "sub"]) {
                subpop_expr = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["dof"]) {
                dof_override = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid dof({inner})")))?,
                );
            } else if low == "dofsubpop" {
                dofsubpop = true;
            } else if low == "nodofsubpop" {
                dofsubpop = false;
            } else if low == "noadjust" || low == "noadj" {
                noadjust = true;
            } else if low == "or" {
                prefix_or = true;
            } else if low == "hr" {
                prefix_hr = true;
            } else if low == "irr" {
                prefix_irr = true;
            } else if low == "rrr" {
                prefix_rrr = true;
            } else if low == "eform" {
                prefix_eform = true;
            } else if low == "coef" {
                prefix_coef = true;
            } else if low == "noheader" || low == "nohead" {
                noheader = true;
            } else if low == "nolegend" || low == "noleg" {
                nolegend = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                prefix_level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if low == "srs"
                || low == "noisily"
                || low == "quietly"
                || low == "trace"
                || low == "vsquish"
                || low == "noomitted"
                || low == "omitted"
                || low == "baselevels"
                || low == "allbaselevels"
                || low == "coeflegend"
                || parse_paren_option(&opt, &["vce", "cformat", "pformat", "sformat", "over"]).is_some()
            {
                // accepted
            }
        }

        let (subcmd_raw, subrest_raw) = split_word(after_colon);
        let (subcmd, subrest, is_inline_replay) = if let Some(s) = subcmd_raw.strip_suffix(',') {
            (s, subrest_raw, true)
        } else {
            (subcmd_raw, subrest_raw, false)
        };
        let low = subcmd.to_ascii_lowercase();

        // Preserve ME / IRT / FMM delegation
        if low == "menl" {
            return Err(rc_err(119, "menl is not supported by svy"));
        }
        if let Some(me_cmd) = match low.as_str() {
            "mixed" | "xtmixed" => Some(crate::me::MeCommand::Mixed),
            "meglm" => Some(crate::me::MeCommand::Meglm),
            "melogit" | "meqrlogit" => Some(crate::me::MeCommand::Melogit),
            "meprobit" => Some(crate::me::MeCommand::Meprobit),
            "mecloglog" => Some(crate::me::MeCommand::Mecloglog),
            "meologit" => Some(crate::me::MeCommand::Meologit),
            "meoprobit" => Some(crate::me::MeCommand::Meoprobit),
            "mepoisson" | "meqrpoisson" => Some(crate::me::MeCommand::Mepoisson),
            "menbreg" => Some(crate::me::MeCommand::Menbreg),
            "metobit" => Some(crate::me::MeCommand::Metobit),
            "meintreg" => Some(crate::me::MeCommand::Meintreg),
            "mestreg" => Some(crate::me::MeCommand::Mestreg),
            _ => None,
        } {
            let sm = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let q = Qualifiers {
                    condition: None,
                    in_range: None,
                };
                build_svy_sample_masks(self, ds, &eff_design, &q, subpop_expr.as_deref(), None)?.1
            };
            let res = self.exec_me_svy(
                me_cmd,
                subrest,
                eff_design.psu.as_deref(),
                eff_design.strata.as_deref(),
                eff_design.pweight.as_deref(),
                &eff_design.stages,
                eff_design.pweight_is_overall,
                sm.as_deref(),
                quiet,
            );
            self.stamp_svy_weight_e(&eff_design);
            return res;
        }
        if low == "irt" {
            let sm = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let q = Qualifiers {
                    condition: None,
                    in_range: None,
                };
                build_svy_sample_masks(self, ds, &eff_design, &q, subpop_expr.as_deref(), None)?.1
            };
            let res = self.exec_irt_svy(
                subrest,
                eff_design.psu.as_deref(),
                eff_design.strata.as_deref(),
                eff_design.pweight.as_deref(),
                sm.as_deref(),
                quiet,
            );
            self.stamp_svy_weight_e(&eff_design);
            return res;
        }
        if matches!(low.as_str(), "fmm" | "fmm:" | "fmm,") {
            let fmm_rest = if low == "fmm:" {
                format!(": {subrest}")
            } else if low == "fmm," {
                format!(", {subrest}")
            } else {
                subrest.to_string()
            };
            let (subpop_base, sm_opt) = if subpop_expr.is_some() {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let q = Qualifiers {
                    condition: None,
                    in_range: None,
                };
                let (b, s, _) =
                    build_svy_sample_masks(self, ds, &eff_design, &q, subpop_expr.as_deref(), None)?;
                (Some(b), s)
            } else {
                (None, None)
            };
            let res = self.exec_fmm_svy(
                &fmm_rest,
                eff_design.psu.as_deref(),
                eff_design.strata.as_deref(),
                eff_design.pweight.as_deref(),
                subpop_base.as_deref(),
                sm_opt.as_deref(),
                quiet,
            );
            self.stamp_svy_weight_e(&eff_design);
            return res;
        }

        // Core linearized survey commands
        let cmd_res = match low.as_str() {
            "tabulate" | "tab" | "tabu" | "tabul" | "tabula" | "tabulat" => {
                if is_inline_replay {
                    self.exec_svy_replay(subrest, quiet)
                } else {
                    self.exec_svy_tabulate(
                        &eff_design,
                        subrest,
                        subpop_expr.as_deref(),
                        dof_override,
                        dofsubpop,
                        prefix_level,
                        quiet,
                    )
                }
            }
            "mean" | "mea" | "total" | "tot" | "tota" | "proportion" | "prop" | "propo"
            | "propor" | "proport" | "proporti" | "proportio" | "ratio" | "rat" | "rati" => {
                let kind = if low.starts_with("mea") {
                    "mean"
                } else if low.starts_with("tot") {
                    "total"
                } else if low.starts_with("prop") {
                    "proportion"
                } else {
                    "ratio"
                };
                self.exec_svy_descriptive(
                    &eff_design,
                    kind,
                    subrest,
                    subpop_expr.as_deref(),
                    dof_override,
                    dofsubpop,
                    prefix_level,
                    noheader,
                    nolegend,
                    quiet,
                )
            }
            "regress" | "reg" | "regr" | "regre" | "regres" => self.exec_svy_regress(
                &eff_design,
                subrest,
                subpop_expr.as_deref(),
                dof_override,
                noadjust,
                prefix_level,
                noheader,
                quiet,
            ),
            "logit" | "logi" | "logistic" | "logist" | "logisti" | "probit" | "prob" | "probi"
            | "cloglog" | "clogl" | "poisson" | "pois" | "poiss" | "poisso" | "ologit"
            | "ologi" | "oprobit" | "oprob" | "mlogit" | "mlogi" | "nbreg" | "nbre" | "gnbreg"
            | "glm" | "tobit" | "tobi" | "intreg" | "truncreg" | "stcox" | "stco" | "streg"
            | "ivregress" | "ivreg" => {
                let eform_opt = if prefix_coef {
                    None
                } else if prefix_or || low.starts_with("logist") {
                    Some("Odds ratio")
                } else if prefix_hr || low.starts_with("stco") {
                    Some("Haz. ratio")
                } else if prefix_irr {
                    Some("IRR")
                } else if prefix_rrr {
                    Some("RRR")
                } else if prefix_eform {
                    Some("exp(b)")
                } else {
                    None
                };
                self.exec_svy_model(
                    &eff_design,
                    &low,
                    subrest,
                    subpop_expr.as_deref(),
                    dof_override,
                    noadjust,
                    prefix_level,
                    eform_opt,
                    prefix_coef,
                    noheader,
                    quiet,
                )
            }
            _ => Err(rc_err(
                119,
                format!("svy: {subcmd} is not supported by dodo"),
            )),
        };

        self.stamp_svy_weight_e(&eff_design);
        cmd_res
    }

    fn stamp_svy_weight_e(&mut self, design: &SvyDesign) {
        if let Some(ref weight) = design.pweight {
            if !weight.is_empty() {
                let canonical = self
                    .dataset
                    .as_ref()
                    .and_then(|ds| {
                        ds.column_index(weight)
                            .ok()
                            .map(|c| ds.variables[c].name.clone())
                    })
                    .unwrap_or_else(|| weight.clone());
                self.e_results
                    .insert("wvar".to_string(), Cell::String(canonical.clone()));
                let wt = design
                    .wtype
                    .clone()
                    .unwrap_or_else(|| "pweight".to_string());
                self.e_results.insert("wtype".to_string(), Cell::String(wt));
                self.e_results
                    .insert("wexp".to_string(), Cell::String(format!("= {canonical}")));
            }
        }
    }

    fn exec_svy_replay(&mut self, opts_raw: &str, quiet: bool) -> Result<(), String> {
        let state = self
            .last_svy
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if let Some(ref tab) = state.tab_state {
            // Replay `svy: tabulate`
            let mut dopts = SvyTabDisplayOpts {
                level: state.level,
                ..SvyTabDisplayOpts::default()
            };
            for tok in split_option_tokens(opts_raw) {
                let low = tok.to_ascii_lowercase();
                match low.as_str() {
                    "count" | "coun" => dopts.count = true,
                    "cell" | "cel" => dopts.cell = true,
                    "row" => dopts.row = true,
                    "column" | "col" | "colum" => dopts.column = true,
                    "obs" => dopts.obs = true,
                    "se" => {
                        dopts.se = true;
                        if tab.var_computed_for.is_none() {
                            return Err(rc_err(
                                111,
                                "se not available; rerun svy: tabulate with se option",
                            ));
                        }
                    }
                    "ci" => {
                        dopts.ci = true;
                        if tab.var_computed_for.is_none() {
                            return Err(rc_err(
                                111,
                                "ci not available; rerun svy: tabulate with ci option",
                            ));
                        }
                    }
                    "deff" => {
                        dopts.deff = true;
                        if tab.var_computed_for.is_none() {
                            return Err(rc_err(
                                111,
                                "deff not available; rerun svy: tabulate with deff option",
                            ));
                        }
                    }
                    "deft" => {
                        dopts.deft = true;
                        if tab.var_computed_for.is_none() {
                            return Err(rc_err(
                                111,
                                "deft not available; rerun svy: tabulate with deft option",
                            ));
                        }
                    }
                    "cv" => {
                        dopts.cv = true;
                        if tab.var_computed_for.is_none() {
                            return Err(rc_err(
                                111,
                                "cv not available; rerun svy: tabulate with cv option",
                            ));
                        }
                    }
                    "percent" | "per" | "perc" => dopts.percent = true,
                    "proportion" | "prop" => dopts.percent = false,
                    "vertical" | "vert" => dopts.vertical = true,
                    "nomarginals" | "nomarg" => dopts.nomarginals = true,
                    "nolabel" | "nolab" => dopts.nolabel = true,
                    "pearson" | "pear" => dopts.pearson = true,
                    "lr" => dopts.lr = true,
                    "null" => dopts.null = true,
                    "wald" => dopts.wald = true,
                    "llwald" => dopts.llwald = true,
                    "noadjust" | "noadj" => dopts.noadjust = true,
                    _ => {
                        if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                            dopts.level = inner
                                .trim()
                                .parse::<f64>()
                                .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                        } else if let Some(inner) = parse_paren_option(&tok, &["format", "f"]) {
                            dopts.format = Some(inner.trim().to_string());
                        } else if parse_paren_option(&tok, &["stubwidth", "cellwidth", "csepwidth"]).is_some() {
                            // accepted
                        }
                    }
                }
            }
            // Enforce Stata r(111): cannot replay ci/se/deff/deft for row/col/count if runtime computed a different item
            if (dopts.se || dopts.ci || dopts.deff || dopts.deft || dopts.cv)
                && (dopts.row && tab.setype != "row"
                    || dopts.column && tab.setype != "column"
                    || dopts.count && tab.setype != "count")
            {
                return Err(rc_err(
                    111,
                    "requested item was not computed; specify it on the svy: tabulate command",
                ));
            }
            if !quiet {
                for l in format_svy_tabulate(tab, &dopts) {
                    emit_svy_line(&l);
                }
            }
            return Ok(());
        }

        // Standard coefficient table replay
        let mut level = state.level;
        let mut eform_lbl = state.eform_label.clone();
        let mut noheader = false;
        let mut nolegend = false;
        for tok in split_option_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            match low.as_str() {
                "or" => eform_lbl = Some("Odds ratio".to_string()),
                "hr" => eform_lbl = Some("Haz. ratio".to_string()),
                "irr" => eform_lbl = Some("IRR".to_string()),
                "rrr" => eform_lbl = Some("RRR".to_string()),
                "eform" => eform_lbl = Some("exp(b)".to_string()),
                "coef" => eform_lbl = None,
                "noheader" => noheader = true,
                "nolegend" => nolegend = true,
                _ => {
                    if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                        level = inner
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                    }
                }
            }
        }
        let k = state.coefs.len();
        let ses: Vec<f64> = (0..k)
            .map(|j| {
                let v = state.vcov[j * k + j];
                if v >= 0.0 && v.is_finite() {
                    v.sqrt()
                } else {
                    f64::NAN
                }
            })
            .collect();
        let eform = eform_lbl.is_some();
        let r_table = build_svy_table_matrix(
            &state.param_names,
            &state.coefs,
            &ses,
            state.df_r,
            state.subpop_df_vec.as_deref(),
            level,
            eform,
        );
        self.r_matrices.insert("table".to_string(), r_table);
        if !quiet {
            if !noheader {
                let f_opt = match (
                    self.e_results.get("df_m").and_then(Cell::as_number),
                    self.e_results.get("df_r").and_then(Cell::as_number),
                    self.e_results.get("F").and_then(Cell::as_number),
                    self.e_results.get("p").and_then(Cell::as_number),
                ) {
                    (Some(d1), Some(d2), Some(f), Some(p)) if f.is_finite() => {
                        Some((d1, d2, f, p))
                    }
                    _ => None,
                };
                print_svy_header(
                    &state.cmd_title,
                    state.n_strata.first().copied().unwrap_or(1),
                    state.n_psu,
                    state.n_obs,
                    state.n_pop,
                    state.df_r,
                    state.n_sub.zip(state.n_subpop),
                    state.n_poststrata,
                    state.n_stdstrata,
                    f_opt,
                    state.n_reps,
                    state.n_strata_omit,
                    state.has_census,
                );
            }
            let vcetype_hdr = if state.is_rep_vce {
                state
                    .rep_vce_label
                    .as_deref()
                    .unwrap_or("Replication")
            } else {
                "Linearized"
            };
            print_svy_coef_table(
                &state.depvar,
                &state.param_names,
                &state.coefs,
                &ses,
                state.df_r,
                state.subpop_df_vec.as_deref(),
                level,
                eform_lbl.as_deref().unwrap_or("Coefficient"),
                vcetype_hdr,
                eform,
                state.is_over,
                &state.over_labels,
                &state.over_headers,
                state.is_ratio && !nolegend,
                &state.ratio_legend,
                state.has_single_missing,
            );
        }
        Ok(())
    }

    // =========================================================================
    // 5. Descriptive commands: mean, total, proportion, ratio
    // =========================================================================
    fn exec_svy_descriptive(
        &mut self,
        design: &SvyDesign,
        kind: &str,
        subrest: &str,
        subpop_expr: Option<&str>,
        dof_override: Option<f64>,
        dofsubpop: bool,
        prefix_level: f64,
        noheader: bool,
        nolegend: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, opts) = split_comma(subrest);
        let mut level = prefix_level;
        let mut over_spec: Option<String> = None;
        let mut stdize_var: Option<String> = None;
        let mut stdweight_var: Option<String> = None;
        let mut _nostdrescale = false;
        let mut nohdr = noheader;
        let mut noleg = nolegend;
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["over"]) {
                let ov = inner.trim();
                if ov.is_empty() {
                    return Err(rc_err(198, "over() requires a varlist"));
                }
                over_spec = Some(ov.to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["stdize", "std"]) {
                stdize_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["stdweight", "stdw"]) {
                stdweight_var = Some(inner.trim().to_string());
            } else if low == "nostdrescale" {
                _nostdrescale = true;
            } else if low == "noheader" || low == "nohead" {
                nohdr = true;
            } else if low == "nolegend" || low == "noleg" {
                noleg = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if low == "nolabel"
                || low == "citype"
                || parse_paren_option(&opt, &["citype", "cformat", "pformat", "sformat"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if stdize_var.is_some() != stdweight_var.is_some() {
            return Err(rc_err(
                198,
                "stdize() and stdweight() must be specified together",
            ));
        }

        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_all = ds.row_count();
        let (mut base_mask, mut subpop_mask, base_w_all) =
            build_svy_sample_masks(self, ds, design, &qualifiers, subpop_expr, None)?;

        // Check stdize/stdweight missingness
        if let (Some(ref sv), Some(ref swv)) = (&stdize_var, &stdweight_var) {
            let sc = ds.column_index(sv)?;
            let swc = ds.column_index(swv)?;
            for r in 0..n_all {
                if base_mask[r]
                    && (ds.rows[r][sc].is_missing()
                        || !matches!(ds.rows[r][swc].as_number(), Some(v) if v.is_finite() && v > 0.0))
                {
                    base_mask[r] = false;
                    if let Some(ref mut sm) = subpop_mask {
                        sm[r] = false;
                    }
                }
            }
        }

        // Parse variable/ratio specifications
        let (ratio_specs, var_names): (Vec<(String, usize, usize)>, Vec<String>) = if kind == "ratio"
        {
            let specs = split_ratio_specs_local(&varlist_raw)?;
            if specs.is_empty() {
                return Err(rc_err(100, "varlist required"));
            }
            let mut rs = Vec::new();
            for (idx, sp) in specs.iter().enumerate() {
                let (label, expr) = if let Some((l, r)) = sp.split_once(':') {
                    (l.trim().to_string(), r.trim())
                } else {
                    (format!("_ratio_{}", idx + 1), sp.trim())
                };
                let (num, den) = expr
                    .split_once('/')
                    .ok_or_else(|| rc_err(198, format!("invalid ratio spec: {sp}")))?;
                let nc = ds.column_index(num.trim())?;
                let dc = ds.column_index(den.trim())?;
                rs.push((label, nc, dc));
            }
            (rs, Vec::new())
        } else {
            let vns = expand_svy_varlist(ds, &varlist_raw)?;
            if vns.is_empty() {
                return Err(rc_err(100, "varlist required"));
            }
            (Vec::new(), vns)
        };

        // Listwise missing exclusion across target variables (only on subpop rows if subpop active)
        let mut target_cols = Vec::new();
        if kind == "ratio" {
            for &(_, nc, dc) in &ratio_specs {
                target_cols.push(nc);
                target_cols.push(dc);
            }
        } else {
            for v in &var_names {
                target_cols.push(ds.column_index(v)?);
            }
        }
        for r in 0..n_all {
            if !base_mask[r] {
                continue;
            }
            if target_cols.iter().any(|&c| ds.rows[r][c].is_missing()) {
                let in_sub = subpop_mask.as_ref().map(|sm| sm[r]).unwrap_or(true);
                if in_sub {
                    base_mask[r] = false;
                    if let Some(ref mut sm) = subpop_mask {
                        sm[r] = false;
                    }
                }
            }
        }

        // Over variables
        let over_vars: Vec<String> = match over_spec {
            Some(ref s) => expand_svy_varlist(ds, s)?,
            None => Vec::new(),
        };
        let over_cols: Vec<usize> = over_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;
        for r in 0..n_all {
            if !base_mask[r] {
                continue;
            }
            if over_cols.iter().any(|&c| ds.rows[r][c].is_missing()) {
                if let Some(ref mut sm) = subpop_mask {
                    sm[r] = false;
                } else {
                    base_mask[r] = false;
                }
            }
        }

        let sample_rows: Vec<usize> = (0..n_all).filter(|&r| base_mask[r]).collect();
        let n_obs = sample_rows.len();
        if n_obs == 0 {
            return Err(rc_err(2000, "no observations"));
        }
        let base_w: Vec<f64> = sample_rows.iter().map(|&r| base_w_all[r]).collect();
        let (eff_w, ps_res, cal_res) =
            apply_design_adjustments(ds, design, &self.matrices, &sample_rows, &base_w)?;
        let n_pop: f64 = eff_w.iter().sum();

        let in_sub_opt: Option<Vec<bool>> = subpop_mask
            .as_ref()
            .map(|sm| sample_rows.iter().map(|&r| sm[r]).collect());
        let n_sub_opt = in_sub_opt
            .as_ref()
            .map(|s| s.iter().filter(|&&b| b).count());
        let n_subpop_opt = in_sub_opt.as_ref().map(|s| {
            eff_w
                .iter()
                .zip(s.iter())
                .filter_map(|(&w, &b)| if b { Some(w) } else { None })
                .sum::<f64>()
        });

        let std_info = if let (Some(ref sv), Some(ref swv)) = (&stdize_var, &stdweight_var) {
            Some(prepare_stdize(
                ds,
                &sample_rows,
                in_sub_opt.as_deref(),
                sv,
                swv,
            )?)
        } else {
            None
        };

        // Determine over groups in deterministic sorted order
        let mut group_order: Vec<String> = Vec::new();
        let mut group_labels: Vec<String> = Vec::new();
        let mut group_map: HashMap<String, usize> = HashMap::new();
        let mut row_group: Vec<usize> = vec![0usize; n_obs];
        if over_cols.is_empty() {
            group_order.push("__all__".to_string());
            group_labels.push(String::new());
        } else {
            let mut keys: Vec<(String, String)> = Vec::new();
            for (i, &r) in sample_rows.iter().enumerate() {
                if let Some(ref s) = in_sub_opt {
                    if !s[i] {
                        continue;
                    }
                }
                let gk = over_cols
                    .iter()
                    .map(|&c| cell_key_string(&ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f");
                let gl = over_cols
                    .iter()
                    .enumerate()
                    .map(|(oi, &c)| {
                        let raw = cell_key_string(&ds.rows[r][c]);
                        coef_table::lookup_value_label(Some(ds), &over_vars[oi], &raw)
                            .unwrap_or(raw)
                    })
                    .collect::<Vec<_>>()
                    .join("#");
                keys.push((gk, gl));
            }
            keys.sort_by(|a, b| a.0.cmp(&b.0));
            keys.dedup_by(|a, b| a.0 == b.0);
            for (gk, gl) in keys {
                let id = group_order.len();
                group_map.insert(gk.clone(), id);
                group_order.push(gk);
                group_labels.push(gl);
            }
            for (i, &r) in sample_rows.iter().enumerate() {
                let gk = over_cols
                    .iter()
                    .map(|&c| cell_key_string(&ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f");
                row_group[i] = group_map.get(&gk).copied().unwrap_or(usize::MAX);
            }
        }
        let n_groups = group_order.len();

        let is_over = !over_cols.is_empty();
        let mut param_names: Vec<String> = Vec::new();
        let mut param_group: Vec<usize> = Vec::new();
        let mut ests: Vec<f64> = Vec::new();
        let mut raw_scores_list: Vec<Vec<f64>> = Vec::new();
        let mut weighted_scores: Vec<Option<Vec<f64>>> = Vec::new();
        let mut over_n_obs: Vec<usize> = Vec::new();
        let mut over_n_subp: Vec<f64> = Vec::new();
        let mut ratio_legend: Vec<(String, String, String)> = Vec::new();
        let mut over_headers: Vec<String> = Vec::new();
        if is_over {
            for (gi, gl) in group_labels.iter().enumerate() {
                over_headers.push(format!("_subpop_{}: {}", gi + 1, gl));
            }
        }

        let stage_cols = StageColumns::extract(ds, design, &sample_rows, false)?;
        let mut subpop_df_vec: Vec<f64> = Vec::new();

        let compute_group_df = |mask_fn: &dyn Fn(usize) -> bool| -> f64 {
            let sc0 = &stage_cols.stages[0];
            let mut st_psus: HashMap<&str, HashSet<&str>> = HashMap::new();
            for i in 0..n_obs {
                if mask_fn(i) {
                    st_psus
                        .entry(sc0.strata_keys[i].as_str())
                        .or_default()
                        .insert(sc0.su_keys[i].as_str());
                }
            }
            let n_h = st_psus.len();
            let n_p: usize = st_psus.values().map(|s| s.len()).sum();
            n_p.saturating_sub(n_h) as f64
        };

        if kind == "proportion" {
            for vn in &var_names {
                let col = ds.column_index(vn)?;
                let mut lvl_set: Vec<(Cell, String)> = Vec::new();
                for (i, &r) in sample_rows.iter().enumerate() {
                    if in_sub_opt.as_ref().map(|s| !s[i]).unwrap_or(false) {
                        continue;
                    }
                    let c = ds.rows[r][col].clone();
                    let k = cell_key_string(&c);
                    if !lvl_set.iter().any(|(_, kk)| kk == &k) {
                        lvl_set.push((c, k));
                    }
                }
                lvl_set.sort_by(|a, b| crate::dataset::compare_cells(&a.0, &b.0));
                for (_, lk) in &lvl_set {
                    let lbl = coef_table::lookup_value_label(Some(ds), vn, lk)
                        .unwrap_or_else(|| lk.clone());
                    for g in 0..n_groups {
                        let pname = if is_over {
                            format!("{lk}.{vn}@{}.{}", g + 1, over_vars[0])
                        } else {
                            format!("{lk}.{vn}")
                        };
                        let _ = &lbl;
                        let mut num = 0.0_f64;
                        let mut den = 0.0_f64;
                        let mut cnt = 0usize;
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if !ok {
                                continue;
                            }
                            let ck = cell_key_string(&ds.rows[r][col]);
                            den += eff_w[i];
                            if &ck == lk {
                                num += eff_w[i];
                                cnt += 1;
                            }
                        }
                        let est = if den > 0.0 { num / den } else { f64::NAN };
                        let mut z = vec![0.0_f64; n_obs];
                        if den > 0.0 {
                            for (i, &r) in sample_rows.iter().enumerate() {
                                let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                    && (!is_over || row_group[i] == g);
                                if ok {
                                    let ind = if &cell_key_string(&ds.rows[r][col]) == lk {
                                        1.0
                                    } else {
                                        0.0
                                    };
                                    z[i] = (ind - est) / den;
                                }
                            }
                        }
                        let ws = adj_weighted_score(
                            &z,
                            &base_w,
                            &eff_w,
                            ps_res.as_ref(),
                            cal_res.as_ref(),
                        );
                        param_names.push(pname);
                        param_group.push(g);
                        ests.push(est);
                        over_n_obs.push(cnt);
                        over_n_subp.push(den);
                        raw_scores_list.push(z);
                        weighted_scores.push(if est.is_finite() { Some(ws) } else { None });
                        if dofsubpop {
                            subpop_df_vec.push(compute_group_df(&|i| {
                                in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                    && (!is_over || row_group[i] == g)
                            }));
                        }
                    }
                }
            }
        } else if kind == "ratio" {
            for (lbl, nc, dc) in &ratio_specs {
                let num_nm = &ds.variables[*nc].name;
                let den_nm = &ds.variables[*dc].name;
                ratio_legend.push((lbl.clone(), num_nm.clone(), den_nm.clone()));
                for g in 0..n_groups {
                    let pname = if is_over {
                        format!("{lbl}@{}.{}", g + 1, over_vars[0])
                    } else {
                        lbl.clone()
                    };
                    let (est, z, cnt, wsum) = if let Some(ref si) = std_info {
                        let n_s = si.n_strata;
                        let mut s_num = vec![0.0_f64; n_s];
                        let mut s_den = vec![0.0_f64; n_s];
                        let mut cnt = 0usize;
                        let mut wsum = 0.0_f64;
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if !ok {
                                continue;
                            }
                            let sid = si.group_of_row[i];
                            let y = ds.rows[r][*nc].as_number().unwrap_or(0.0);
                            let x = ds.rows[r][*dc].as_number().unwrap_or(0.0);
                            s_num[sid] += eff_w[i] * y;
                            s_den[sid] += eff_w[i] * x;
                            wsum += eff_w[i];
                            cnt += 1;
                        }
                        let mut est = 0.0_f64;
                        let mut s_rat = vec![0.0_f64; n_s];
                        for sid in 0..n_s {
                            if s_den[sid] != 0.0 {
                                s_rat[sid] = s_num[sid] / s_den[sid];
                            }
                            est += si.pi[sid] * s_rat[sid];
                        }
                        let mut z = vec![0.0_f64; n_obs];
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if ok {
                                let sid = si.group_of_row[i];
                                if s_den[sid] != 0.0 {
                                    let y = ds.rows[r][*nc].as_number().unwrap_or(0.0);
                                    let x = ds.rows[r][*dc].as_number().unwrap_or(0.0);
                                    z[i] = si.pi[sid] * (y - s_rat[sid] * x) / s_den[sid];
                                }
                            }
                        }
                        (est, z, cnt, wsum)
                    } else {
                        let mut num = 0.0_f64;
                        let mut den = 0.0_f64;
                        let mut cnt = 0usize;
                        let mut wsum = 0.0_f64;
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if !ok {
                                continue;
                            }
                            let y = ds.rows[r][*nc].as_number().unwrap_or(0.0);
                            let x = ds.rows[r][*dc].as_number().unwrap_or(0.0);
                            num += eff_w[i] * y;
                            den += eff_w[i] * x;
                            wsum += eff_w[i];
                            cnt += 1;
                        }
                        let est = if den != 0.0 { num / den } else { f64::NAN };
                        let mut z = vec![0.0_f64; n_obs];
                        if den != 0.0 {
                            for (i, &r) in sample_rows.iter().enumerate() {
                                let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                    && (!is_over || row_group[i] == g);
                                if ok {
                                    let y = ds.rows[r][*nc].as_number().unwrap_or(0.0);
                                    let x = ds.rows[r][*dc].as_number().unwrap_or(0.0);
                                    z[i] = (y - est * x) / den;
                                }
                            }
                        }
                        (est, z, cnt, wsum)
                    };
                    let ws = adj_weighted_score(
                        &z,
                        &base_w,
                        &eff_w,
                        ps_res.as_ref(),
                        cal_res.as_ref(),
                    );
                    param_names.push(pname);
                    param_group.push(g);
                    ests.push(est);
                    over_n_obs.push(cnt);
                    over_n_subp.push(wsum);
                    raw_scores_list.push(z);
                    weighted_scores.push(if est.is_finite() { Some(ws) } else { None });
                    if dofsubpop {
                        subpop_df_vec.push(compute_group_df(&|i| {
                            in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g)
                        }));
                    }
                }
            }
        } else {
            // mean or total
            let is_mean = kind == "mean";
            for vn in &var_names {
                let col = ds.column_index(vn)?;
                for g in 0..n_groups {
                    let pname = if is_over {
                        format!("c.{vn}@{}.{}", g + 1, over_vars[0])
                    } else {
                        vn.clone()
                    };
                    if let Some(ref si) = std_info {
                        // Direct standardization across stdize strata
                        let n_s = si.n_strata;
                        let mut s_num = vec![0.0_f64; n_s];
                        let mut s_den = vec![0.0_f64; n_s];
                        let mut cnt = 0usize;
                        let mut wsum = 0.0_f64;
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if !ok {
                                continue;
                            }
                            let sid = si.group_of_row[i];
                            let y = ds.rows[r][col].as_number().unwrap_or(0.0);
                            s_num[sid] += eff_w[i] * y;
                            s_den[sid] += eff_w[i];
                            wsum += eff_w[i];
                            cnt += 1;
                        }
                        let mut est = 0.0_f64;
                        let mut s_mean = vec![0.0_f64; n_s];
                        for sid in 0..n_s {
                            if s_den[sid] > 0.0 {
                                s_mean[sid] = s_num[sid] / s_den[sid];
                            }
                            let mult = si.pi[sid];
                            est += mult * s_mean[sid];
                        }
                        let mut z = vec![0.0_f64; n_obs];
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if ok {
                                let sid = si.group_of_row[i];
                                if s_den[sid] > 0.0 {
                                    let y = ds.rows[r][col].as_number().unwrap_or(0.0);
                                    z[i] = si.pi[sid] * (y - s_mean[sid]) / s_den[sid];
                                }
                            }
                        }
                        let ws = adj_weighted_score(
                            &z,
                            &base_w,
                            &eff_w,
                            ps_res.as_ref(),
                            cal_res.as_ref(),
                        );
                        param_names.push(pname);
                        param_group.push(g);
                        ests.push(est);
                        over_n_obs.push(cnt);
                        over_n_subp.push(wsum);
                        raw_scores_list.push(z);
                        weighted_scores.push(if est.is_finite() { Some(ws) } else { None });
                    } else {
                        let mut num = 0.0_f64;
                        let mut den = 0.0_f64;
                        let mut cnt = 0usize;
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if !ok {
                                continue;
                            }
                            let y = ds.rows[r][col].as_number().unwrap_or(0.0);
                            num += eff_w[i] * y;
                            den += eff_w[i];
                            cnt += 1;
                        }
                        let est = if is_mean {
                            if den > 0.0 { num / den } else { f64::NAN }
                        } else {
                            num
                        };
                        let mut z = vec![0.0_f64; n_obs];
                        for (i, &r) in sample_rows.iter().enumerate() {
                            let ok = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g);
                            if ok {
                                let y = ds.rows[r][col].as_number().unwrap_or(0.0);
                                z[i] = if is_mean {
                                    if den > 0.0 {
                                        (y - est) / den
                                    } else {
                                        0.0
                                    }
                                } else {
                                    y
                                };
                            }
                        }
                        let ws = adj_weighted_score(
                            &z,
                            &base_w,
                            &eff_w,
                            ps_res.as_ref(),
                            cal_res.as_ref(),
                        );
                        param_names.push(pname);
                        param_group.push(g);
                        ests.push(est);
                        over_n_obs.push(cnt);
                        over_n_subp.push(den);
                        raw_scores_list.push(z);
                        weighted_scores.push(if est.is_finite() { Some(ws) } else { None });
                    }
                    if dofsubpop {
                        subpop_df_vec.push(compute_group_df(&|i| {
                            in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true)
                                && (!is_over || row_group[i] == g)
                        }));
                    }
                }
            }
        }

        let k = ests.len();
        let cov_res = compute_multistage_cov(
            &weighted_scores,
            &stage_cols,
            in_sub_opt.as_deref(),
            &design.effective_singleunit(),
        );
        let mut cov_flat = cov_res.cov;
        symmetrize_flat(&mut cov_flat, k);

        // Reference SRS / SRSSUBPOP / MSP covariance matrices for `estat effects` & `estat sd`
        let fpc1_opt = &stage_cols.stages[0].fpc_vals;
        let has_fpc1 = stage_cols.stages[0].has_fpc;
        let f_srs = if has_fpc1 {
            let valid: Vec<f64> = fpc1_opt.iter().filter_map(|x| *x).collect();
            if valid.is_empty() {
                0.0
            } else {
                let first = valid[0];
                if valid.iter().all(|&v| (v - first).abs() < 1e-6) {
                    fpc_rate(Some(first), cov_res.n_psu)
                } else {
                    0.0
                }
            }
        } else {
            0.0
        };
        let raw_scores_opt: Vec<Option<Vec<f64>>> =
            raw_scores_list.into_iter().map(Some).collect();
        let (v_srs, v_srswr) = compute_srs_cov(&raw_scores_opt, &eff_w, in_sub_opt.as_deref(), has_fpc1, false);
        let (v_srssub, v_srssubwr) = if in_sub_opt.is_some() || is_over {
            if !is_over {
                let (vs, vswr) =
                    compute_srs_cov(&raw_scores_opt, &eff_w, in_sub_opt.as_deref(), has_fpc1, true);
                (Some(vs), Some(vswr))
            } else {
                let kk = raw_scores_opt.len();
                let mut vs = vec![0.0_f64; kk * kk];
                let mut vswr = vec![0.0_f64; kk * kk];
                for g in 0..n_groups {
                    let gmask: Vec<bool> = (0..n_obs)
                        .map(|i| {
                            in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true) && row_group[i] == g
                        })
                        .collect();
                    let gidxs: Vec<usize> = (0..kk).filter(|&j| param_group[j] == g).collect();
                    if gidxs.is_empty() {
                        continue;
                    }
                    let sub_scores: Vec<Option<Vec<f64>>> =
                        gidxs.iter().map(|&j| raw_scores_opt[j].clone()).collect();
                    let (gvs, gvswr) =
                        compute_srs_cov(&sub_scores, &eff_w, Some(&gmask), has_fpc1, true);
                    let m = gidxs.len();
                    for a in 0..m {
                        for b in 0..m {
                            vs[gidxs[a] * kk + gidxs[b]] = gvs[a * m + b];
                            vswr[gidxs[a] * kk + gidxs[b]] = gvswr[a * m + b];
                        }
                    }
                }
                (Some(vs), Some(vswr))
            }
        } else {
            (None, None)
        };
        let v_msp = if kind == "mean" && std_info.is_none() {
            if !is_over {
                let y_cols: Vec<Vec<f64>> = var_names
                    .iter()
                    .filter_map(|vn| ds.column_index(vn).ok())
                    .map(|c| {
                        sample_rows
                            .iter()
                            .map(|&r| ds.rows[r][c].as_number().unwrap_or(0.0))
                            .collect()
                    })
                    .collect();
                Some(compute_msp_mean_cov(&y_cols, in_sub_opt.as_deref(), None, None))
            } else {
                // Unweighted within-group MSP covariance for `mean ..., over(...)`
                let kk = raw_scores_opt.len();
                let mut vm = vec![0.0_f64; kk * kk];
                let n_v = var_names.len();
                let y_cols: Vec<Vec<f64>> = var_names
                    .iter()
                    .filter_map(|vn| ds.column_index(vn).ok())
                    .map(|c| {
                        sample_rows
                            .iter()
                            .map(|&r| ds.rows[r][c].as_number().unwrap_or(0.0))
                            .collect()
                    })
                    .collect();
                for g in 0..n_groups {
                    let g_rows: Vec<usize> = (0..n_obs)
                        .filter(|&i| {
                            in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true) && row_group[i] == g
                        })
                        .collect();
                    let ng = g_rows.len();
                    if ng < 2 {
                        continue;
                    }
                    let ngf = ng as f64;
                    let mut g_means = vec![0.0_f64; n_v];
                    for vi in 0..n_v {
                        let s: f64 = g_rows.iter().map(|&i| y_cols[vi][i]).sum();
                        g_means[vi] = s / ngf;
                    }
                    for va in 0..n_v {
                        for vb in va..n_v {
                            let cov_sum: f64 = g_rows
                                .iter()
                                .map(|&i| (y_cols[va][i] - g_means[va]) * (y_cols[vb][i] - g_means[vb]))
                                .sum();
                            let v = cov_sum / (ngf * (ngf - 1.0));
                            let pa = va * n_groups + g;
                            let pb = vb * n_groups + g;
                            if pa < kk && pb < kk {
                                vm[pa * kk + pb] = v;
                                vm[pb * kk + pa] = v;
                            }
                        }
                    }
                }
                Some(vm)
            }
        } else {
            Some(compute_msp_cov(&raw_scores_opt, &eff_w, in_sub_opt.as_deref()))
        };
        let _ = f_srs;

        let df_r = dof_override.unwrap_or_else(|| {
            if dofsubpop && in_sub_opt.is_some() {
                let n_sub_strata = cov_res
                    .stages
                    .first()
                    .map(|s| s.n_strata.saturating_sub(cov_res.n_strata_omit))
                    .unwrap_or(0);
                cov_res.n_subpsu.saturating_sub(n_sub_strata) as f64
            } else {
                cov_res.df_r as f64
            }
        });
        let ses: Vec<f64> = (0..k)
            .map(|j| {
                let v = cov_flat[j * k + j];
                if v >= 0.0 && v.is_finite() {
                    v.sqrt()
                } else {
                    f64::NAN
                }
            })
            .collect();

        let title = match kind {
            "mean" => "Survey: Mean estimation",
            "total" => "Survey: Total estimation",
            "proportion" => "Survey: Proportion estimation",
            _ => "Survey: Ratio estimation",
        };
        let col_hdr = match kind {
            "mean" => "Mean",
            "total" => "Total",
            "proportion" => "Proportion",
            _ => "Ratio",
        };
        if !quiet {
            if !nohdr {
                print_svy_header(
                    title,
                    cov_res.stages.first().map(|s| s.n_strata).unwrap_or(1),
                    cov_res.n_psu,
                    n_obs,
                    n_pop,
                    Some(df_r),
                    n_sub_opt.zip(n_subpop_opt),
                    ps_res.as_ref().map(|p| p.n_poststrata),
                    std_info.as_ref().map(|s| s.n_strata),
                    None,
                    None,
                    cov_res.n_strata_omit,
                    cov_res.has_census,
                );
                if let Some(ref cal) = cal_res {
                    emit_svy_line(&format!("     Calibration: {}", cal.method));
                }
            }
            print_svy_coef_table(
                "",
                &param_names,
                &ests,
                &ses,
                Some(df_r),
                if dofsubpop {
                    Some(subpop_df_vec.as_slice())
                } else {
                    None
                },
                level,
                col_hdr,
                "Linearized",
                false,
                is_over,
                &group_labels,
                &over_headers,
                kind == "ratio" && !noleg,
                &ratio_legend,
                cov_res.has_single_missing,
            );
        }

        // Build col names/eqs
        let mut cnames = Vec::with_capacity(k);
        let mut ceqs = Vec::with_capacity(k);
        for p in &param_names {
            let (eq, nm) = split_eq_name(p);
            ceqs.push(eq);
            cnames.push(nm);
        }
        let r_table = build_svy_table_matrix(
            &param_names,
            &ests,
            &ses,
            Some(df_r),
            if dofsubpop {
                Some(subpop_df_vec.as_slice())
            } else {
                None
            },
            level,
            false,
        );
        self.r_matrices.insert("table".to_string(), r_table);

        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), row_mat(ests.clone(), &cnames, &ceqs, "y1"));
        e_mats.insert(
            "V".to_string(),
            StataMatrix {
                rows: k,
                cols: k,
                data: cov_flat.clone(),
                row_names: cnames.clone(),
                row_eqs: ceqs.clone(),
                col_names: cnames.clone(),
                col_eqs: ceqs.clone(),
            },
        );
        e_mats.insert(
            "V_srs".to_string(),
            StataMatrix {
                rows: k,
                cols: k,
                data: v_srs.clone(),
                row_names: cnames.clone(),
                row_eqs: ceqs.clone(),
                col_names: cnames.clone(),
                col_eqs: ceqs.clone(),
            },
        );
        e_mats.insert(
            "V_srswr".to_string(),
            StataMatrix {
                rows: k,
                cols: k,
                data: v_srswr.clone(),
                row_names: cnames.clone(),
                row_eqs: ceqs.clone(),
                col_names: cnames.clone(),
                col_eqs: ceqs.clone(),
            },
        );
        if let Some(ref vs) = v_srssub {
            e_mats.insert(
                "V_srssub".to_string(),
                StataMatrix {
                    rows: k,
                    cols: k,
                    data: vs.clone(),
                    row_names: cnames.clone(),
                    row_eqs: ceqs.clone(),
                    col_names: cnames.clone(),
                    col_eqs: ceqs.clone(),
                },
            );
        }
        if let Some(ref vs) = v_srssubwr {
            e_mats.insert(
                "V_srssubwr".to_string(),
                StataMatrix {
                    rows: k,
                    cols: k,
                    data: vs.clone(),
                    row_names: cnames.clone(),
                    row_eqs: ceqs.clone(),
                    col_names: cnames.clone(),
                    col_eqs: ceqs.clone(),
                },
            );
        }
        if let Some(ref vm) = v_msp {
            e_mats.insert(
                "V_msp".to_string(),
                StataMatrix {
                    rows: k,
                    cols: k,
                    data: vm.clone(),
                    row_names: cnames.clone(),
                    row_eqs: ceqs.clone(),
                    col_names: cnames.clone(),
                    col_eqs: ceqs.clone(),
                },
            );
        }
        e_mats.insert(
            "_N".to_string(),
            row_mat(
                over_n_obs.iter().map(|&n| n as f64).collect(),
                &cnames,
                &ceqs,
                "r1",
            ),
        );
        e_mats.insert(
            "_N_subp".to_string(),
            row_mat(over_n_subp.clone(), &cnames, &ceqs, "r1"),
        );
        if dofsubpop {
            e_mats.insert(
                "_N_sub_df".to_string(),
                row_mat(subpop_df_vec.clone(), &cnames, &ceqs, "r1"),
            );
        }
        let n_st_vec: Vec<usize> = cov_res.stages.iter().map(|s| s.n_strata).collect();
        let n_sg_vec: Vec<usize> = cov_res.stages.iter().map(|s| s.n_single).collect();
        let n_ct_vec: Vec<usize> = cov_res.stages.iter().map(|s| s.n_certain).collect();
        let sc_vec: Vec<f64> = cov_res.stages.iter().map(|s| s.scale_factor).collect();

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String(kind.to_string()));
        e_map.insert("cmdname".to_string(), Cell::String(kind.to_string()));
        e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
        e_map.insert("vce".to_string(), Cell::String("linearized".to_string()));
        e_map.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        e_map.insert("N_pop".to_string(), Cell::Number(n_pop));
        e_map.insert(
            "N_strata".to_string(),
            Cell::Number(n_st_vec.first().copied().unwrap_or(1) as f64),
        );
        e_map.insert("N_strata_omit".to_string(), Cell::Number(cov_res.n_strata_omit as f64));
        e_map.insert("N_psu".to_string(), Cell::Number(cov_res.n_psu as f64));
        e_map.insert("df_r".to_string(), Cell::Number(df_r));
        e_map.insert("stages".to_string(), Cell::Number(cov_res.stages.len() as f64));
        if let Some(ns) = n_sub_opt {
            e_map.insert("N_sub".to_string(), Cell::Number(ns as f64));
            e_map.insert("N_subpsu".to_string(), Cell::Number(cov_res.n_subpsu as f64));
        }
        if let Some(nsp) = n_subpop_opt {
            e_map.insert("N_subpop".to_string(), Cell::Number(nsp));
        }
        if let Some(ref p) = ps_res {
            e_map.insert("N_poststrata".to_string(), Cell::Number(p.n_poststrata as f64));
        }
        if cov_res.has_census {
            e_map.insert("census".to_string(), Cell::Number(1.0));
        }
        if let Some(ref s) = std_info {
            e_map.insert("N_std".to_string(), Cell::Number(s.n_strata as f64));
            e_map.insert("N_stdstrata".to_string(), Cell::Number(s.n_strata as f64));
        }
        if is_over {
            e_map.insert("over".to_string(), Cell::String(over_vars.join(" ")));
            e_map.insert("N_over".to_string(), Cell::Number(n_groups as f64));
        }
        if !ratio_legend.is_empty() {
            e_map.insert(
                "namelist".to_string(),
                Cell::String(
                    ratio_legend
                        .iter()
                        .map(|(l, _, _)| l.clone())
                        .collect::<Vec<_>>()
                        .join(" "),
                ),
            );
        }

        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for j in 0..k {
            bmap.insert(param_names[j].clone(), ests[j]);
            semap.insert(param_names[j].clone(), ses[j]);
        }

        let mut eff_w_full = vec![0.0_f64; n_all];
        for (i, &r) in sample_rows.iter().enumerate() {
            eff_w_full[r] = eff_w[i];
        }

        self.e_results = e_map;
        self.e_matrices = e_mats;
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(base_mask.clone());
        self.last_regression = Some(make_synthetic_svy_reg(
            ModelKind::Ols,
            "",
            &param_names,
            &ests,
            &cov_flat,
            &base_mask,
            n_obs,
            Some(df_r),
        ));
        self.last_svy = Some(SvyEstState {
            design: design.clone(),
            sample_mask: base_mask,
            subpop_mask,
            n_obs,
            n_sub: n_sub_opt,
            n_pop,
            n_subpop: n_subpop_opt,
            n_strata: n_st_vec,
            n_strata_single: n_sg_vec,
            n_strata_certain: n_ct_vec,
            n_strata_omit: cov_res.n_strata_omit,
            scale_factors: sc_vec,
            n_psu: cov_res.n_psu,
            n_subpsu: Some(cov_res.n_subpsu),
            df_r: Some(df_r),
            subpop_df_vec: if dofsubpop {
                Some(subpop_df_vec)
            } else {
                None
            },
            has_single_missing: cov_res.has_single_missing,
            has_census: cov_res.has_census,
            is_stdized: std_info.is_some(),
            is_poststrat: ps_res.is_some(),
            is_calibrated: cal_res.is_some(),
            n_stdstrata: std_info.as_ref().map(|s| s.n_strata),
            n_poststrata: ps_res.as_ref().map(|p| p.n_poststrata),
            over_vars,
            over_n_obs: Some(over_n_obs),
            over_n_subp: Some(over_n_subp),
            v_srs: Some(v_srs),
            v_srswr: Some(v_srswr),
            v_srssub,
            v_srssubwr,
            v_msp,
            tab_state: None,
            gof_info: None,
            eff_weights: Some(eff_w_full),
            param_names,
            coefs: ests,
            vcov: cov_flat,
            eform_label: None,
            cmd_title: title.to_string(),
            depvar: String::new(),
            is_over,
            over_labels: group_labels,
            over_headers,
            is_ratio: kind == "ratio",
            ratio_legend,
            is_mean_total_prop: true,
            level,
            is_rep_vce: false,
            rep_vce_label: None,
            rep_mse: false,
            n_reps: None,
        });
        Ok(())
    }

    // =========================================================================
    // 6. svy: tabulate (one-way & two-way) + collect integration
    // =========================================================================
    fn exec_svy_tabulate(
        &mut self,
        design: &SvyDesign,
        subrest: &str,
        subpop_expr: Option<&str>,
        dof_override: Option<f64>,
        _dofsubpop: bool,
        prefix_level: f64,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, opts) = split_comma(subrest);
        let mut dopts = SvyTabDisplayOpts {
            level: prefix_level,
            ..SvyTabDisplayOpts::default()
        };
        let mut tab_var: Option<String> = None;
        let mut stdize_var: Option<String> = None;
        let mut stdweight_var: Option<String> = None;
        let mut _nostdrescale = false;
        let mut missing_opt = false;
        let mut _srssubpop = false;
        let mut collect_name: Option<String> = None;

        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "count" | "coun" => dopts.count = true,
                "cell" | "cel" => dopts.cell = true,
                "row" => dopts.row = true,
                "column" | "col" | "colum" => dopts.column = true,
                "obs" => dopts.obs = true,
                "se" => dopts.se = true,
                "ci" => dopts.ci = true,
                "deff" => dopts.deff = true,
                "deft" => dopts.deft = true,
                "cv" => dopts.cv = true,
                "srssubpop" => {
                    _srssubpop = true;
                    dopts.srssubpop = true;
                }
                "percent" | "per" | "perc" => dopts.percent = true,
                "proportion" | "prop" => dopts.percent = false,
                "vertical" | "vert" => dopts.vertical = true,
                "nomarginals" | "nomarg" => dopts.nomarginals = true,
                "nolabel" | "nolab" => dopts.nolabel = true,
                "missing" | "miss" => missing_opt = true,
                "pearson" | "pear" => dopts.pearson = true,
                "lr" => dopts.lr = true,
                "null" => dopts.null = true,
                "wald" => dopts.wald = true,
                "llwald" => dopts.llwald = true,
                "noadjust" | "noadj" => dopts.noadjust = true,
                "nostdrescale" => _nostdrescale = true,
                "collect" => collect_name = Some("Tabulate".to_string()),
                _ => {
                    if let Some(inner) = parse_paren_option(&opt, &["collect"]) {
                        collect_name = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["tab"]) {
                        tab_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["stdize", "std"]) {
                        stdize_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["stdweight", "stdw"]) {
                        stdweight_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["format", "f"]) {
                        dopts.format = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                        dopts.level = inner
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                    } else if parse_paren_option(&opt, &["stubwidth", "cellwidth", "csepwidth"]).is_some() {
                        // accepted
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
            }
        }

        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let vars = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            expand_svy_varlist(ds, &varlist_raw)?
        };
        if vars.is_empty() || vars.len() > 2 {
            return Err(rc_err(198, "svy: tabulate requires 1 or 2 variables"));
        }
        let row_var = vars[0].clone();
        let col_var = vars.get(1).cloned();

        let (tab_state, base_mask, subpop_mask, eff_w_full) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let n_all = ds.row_count();
            let (mut base_mask, mut subpop_mask, base_w_all) =
                build_svy_sample_masks(self, ds, design, &qualifiers, subpop_expr, None)?;
            let r_col = ds.column_index(&row_var)?;
            let c_col = match col_var.as_deref() {
                Some(v) => Some(ds.column_index(v)?),
                None => None,
            };
            let t_col = match tab_var.as_deref() {
                Some(v) => Some(ds.column_index(v)?),
                None => None,
            };
            if !missing_opt {
                for r in 0..n_all {
                    if !base_mask[r] {
                        continue;
                    }
                    let bad = ds.rows[r][r_col].is_missing()
                        || c_col.map(|c| ds.rows[r][c].is_missing()).unwrap_or(false)
                        || t_col.map(|c| ds.rows[r][c].is_missing()).unwrap_or(false);
                    if bad {
                        base_mask[r] = false;
                        if let Some(ref mut sm) = subpop_mask {
                            sm[r] = false;
                        }
                    }
                }
            }
            let sample_rows: Vec<usize> = (0..n_all).filter(|&r| base_mask[r]).collect();
            let base_w: Vec<f64> = sample_rows.iter().map(|&r| base_w_all[r]).collect();
            let (eff_w, ps_res, cal_res) =
                apply_design_adjustments(ds, design, &self.matrices, &sample_rows, &base_w)?;
            let _in_sub_opt: Option<Vec<bool>> = subpop_mask
                .as_ref()
                .map(|sm| sample_rows.iter().map(|&r| sm[r]).collect());
            let stdize_pair = match (&stdize_var, &stdweight_var) {
                (Some(sv), Some(swv)) => Some((sv.as_str(), swv.as_str())),
                _ => None,
            };
            let _ = _nostdrescale;
            let eff_pw_col = design.pweight.as_deref().and_then(|w| ds.column_index(w).ok());
            let st = compute_svy_tabulate(
                ds,
                design,
                &row_var,
                col_var.as_deref(),
                tab_var.as_deref(),
                missing_opt,
                &base_mask,
                subpop_mask.as_deref(),
                eff_pw_col,
                dopts.primary_item(),
                stdize_pair,
                &self.matrices,
                dof_override,
                _dofsubpop,
            )?;
            let mut eff_w_full = vec![0.0_f64; n_all];
            for (i, &r) in sample_rows.iter().enumerate() {
                eff_w_full[r] = eff_w[i];
            }
            let _ = (ps_res, cal_res, base_w);
            (st, base_mask, subpop_mask, eff_w_full)
        };

        if !quiet {
            for l in format_svy_tabulate(&tab_state, &dopts) {
                emit_svy_line(&l);
            }
        }

        // Populate e() results
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("tabulate".to_string()));
        e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
        e_map.insert("vce".to_string(), Cell::String("linearized".to_string()));
        e_map.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        e_map.insert("rowvar".to_string(), Cell::String(row_var.clone()));
        if let Some(ref cv) = col_var {
            e_map.insert("colvar".to_string(), Cell::String(cv.clone()));
        }
        e_map.insert("r".to_string(), Cell::Number(tab_state.r as f64));
        e_map.insert("c".to_string(), Cell::Number(tab_state.c as f64));
        e_map.insert("N".to_string(), Cell::Number(tab_state.n_obs as f64));
        e_map.insert("N_pop".to_string(), Cell::Number(tab_state.n_pop));
        e_map.insert("N_strata".to_string(), Cell::Number(tab_state.n_strata as f64));
        e_map.insert("N_psu".to_string(), Cell::Number(tab_state.n_psu as f64));
        e_map.insert("df_r".to_string(), Cell::Number(tab_state.df_r));
        e_map.insert("total".to_string(), Cell::Number(tab_state.total_w));
        if let Some(ns) = tab_state.n_sub {
            e_map.insert("N_sub".to_string(), Cell::Number(ns as f64));
        }
        if let Some(nsp) = tab_state.n_subpop {
            e_map.insert("N_subpop".to_string(), Cell::Number(nsp));
        }
        if let Some(ref t) = tab_state.tests {
            e_map.insert("mgdeff".to_string(), Cell::Number(t.mgdeff));
            e_map.insert("cvgdeff".to_string(), Cell::Number(t.cvgdeff));
            e_map.insert("cun_Pear".to_string(), Cell::Number(t.cun_pear));
            e_map.insert("F_Pear".to_string(), Cell::Number(t.f_pear));
            e_map.insert("df1_Pear".to_string(), Cell::Number(t.df1_pear));
            e_map.insert("df2_Pear".to_string(), Cell::Number(t.df2_pear));
            e_map.insert("p_Pear".to_string(), Cell::Number(t.p_pear));
            e_map.insert("cun_Penl".to_string(), Cell::Number(t.cun_penl));
            e_map.insert("F_Penl".to_string(), Cell::Number(t.f_penl));
            e_map.insert("df1_Penl".to_string(), Cell::Number(t.df1_penl));
            e_map.insert("df2_Penl".to_string(), Cell::Number(t.df2_penl));
            e_map.insert("p_Penl".to_string(), Cell::Number(t.p_penl));
            e_map.insert("cun_LR".to_string(), Cell::Number(t.cun_lr));
            e_map.insert("F_LR".to_string(), Cell::Number(t.f_lr));
            e_map.insert("df1_LR".to_string(), Cell::Number(t.df1_lr));
            e_map.insert("df2_LR".to_string(), Cell::Number(t.df2_lr));
            e_map.insert("p_LR".to_string(), Cell::Number(t.p_lr));
            e_map.insert("cun_LRnl".to_string(), Cell::Number(t.cun_lrnl));
            e_map.insert("F_LRnl".to_string(), Cell::Number(t.f_lrnl));
            e_map.insert("df1_LRnl".to_string(), Cell::Number(t.df1_lrnl));
            e_map.insert("df2_LRnl".to_string(), Cell::Number(t.df2_lrnl));
            e_map.insert("p_LRnl".to_string(), Cell::Number(t.p_lrnl));
            e_map.insert("cun_Wald".to_string(), Cell::Number(t.cun_wald));
            e_map.insert("Fun_Wald".to_string(), Cell::Number(t.fun_wald));
            e_map.insert("pun_Wald".to_string(), Cell::Number(t.pun_wald));
            e_map.insert("F_Wald".to_string(), Cell::Number(t.f_wald));
            e_map.insert("p_Wald".to_string(), Cell::Number(t.p_wald));
            e_map.insert("cun_LLW".to_string(), Cell::Number(t.cun_llw));
            e_map.insert("Fun_LLW".to_string(), Cell::Number(t.fun_llw));
            e_map.insert("pun_LLW".to_string(), Cell::Number(t.pun_llw));
            e_map.insert("F_LLW".to_string(), Cell::Number(t.f_llw));
            e_map.insert("p_LLW".to_string(), Cell::Number(t.p_llw));
        }

        let rc = tab_state.r * tab_state.c;
        let b_data = tab_state.prop_mat.clone();
        let b_names: Vec<String> = (1..=rc).map(|i| format!("p{i}")).collect();
        let b_eqs = vec![String::new(); rc];
        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), row_mat(b_data.clone(), &b_names, &b_eqs, "y1"));
        e_mats.insert(
            "V".to_string(),
            StataMatrix {
                rows: rc,
                cols: rc,
                data: tab_state.v_cells.clone(),
                row_names: b_names.clone(),
                row_eqs: b_eqs.clone(),
                col_names: b_names.clone(),
                col_eqs: b_eqs.clone(),
            },
        );
        e_mats.insert(
            "Obs".to_string(),
            StataMatrix::new(tab_state.r, tab_state.c, tab_state.obs_mat.clone()),
        );
        e_mats.insert(
            "Prop".to_string(),
            StataMatrix::new(tab_state.r, tab_state.c, tab_state.prop_mat.clone()),
        );
        e_mats.insert(
            "Row".to_string(),
            StataMatrix::new(tab_state.r, tab_state.c, tab_state.row_prop_mat.clone()),
        );
        e_mats.insert(
            "Col".to_string(),
            StataMatrix::new(tab_state.r, tab_state.c, tab_state.col_prop_mat.clone()),
        );
        e_mats.insert(
            "Deff".to_string(),
            StataMatrix::new(1, rc, tab_state.deff_mat.clone()),
        );
        e_mats.insert(
            "Deft".to_string(),
            StataMatrix::new(1, rc, tab_state.deft_mat.clone()),
        );
        e_mats.insert(
            "V_srs".to_string(),
            StataMatrix::new(rc, rc, tab_state.v_srs_cells.clone()),
        );
        e_mats.insert(
            "V_row".to_string(),
            StataMatrix::new(tab_state.r, tab_state.r, tab_state.v_row.clone()),
        );
        e_mats.insert(
            "V_col".to_string(),
            StataMatrix::new(tab_state.c, tab_state.c, tab_state.v_col.clone()),
        );

        if let Some(ref cname) = collect_name {
            if let Some(ds) = self.dataset.as_ref() {
                super::table_collect::populate_svy_tab_collection(
                    &mut self.collections,
                    ds,
                    &tab_state,
                    &dopts,
                    cname,
                );
            }
        }

        self.e_results = e_map;
        self.e_matrices = e_mats;
        self.e_sample = Some(base_mask.clone());
        self.last_regression = None;
        self.last_svy = Some(SvyEstState {
            design: design.clone(),
            sample_mask: base_mask,
            subpop_mask,
            n_obs: tab_state.n_obs,
            n_sub: tab_state.n_sub,
            n_pop: tab_state.n_pop,
            n_subpop: tab_state.n_subpop,
            n_strata: vec![tab_state.n_strata],
            n_strata_single: vec![0],
            n_strata_certain: vec![0],
            n_strata_omit: 0,
            scale_factors: vec![1.0],
            n_psu: tab_state.n_psu,
            n_subpsu: tab_state.n_subpsu,
            df_r: Some(tab_state.df_r),
            subpop_df_vec: None,
            has_single_missing: tab_state.has_single_missing,
            has_census: tab_state.has_census,
            is_stdized: tab_state.stdize_n_strata.is_some(),
            is_poststrat: tab_state.n_poststrata.is_some(),
            is_calibrated: false,
            n_stdstrata: tab_state.stdize_n_strata,
            n_poststrata: tab_state.n_poststrata,
            over_vars: Vec::new(),
            over_n_obs: None,
            over_n_subp: None,
            v_srs: Some(tab_state.v_srs_cells.clone()),
            v_srswr: Some(tab_state.v_srs_cells.clone()),
            v_srssub: None,
            v_srssubwr: None,
            v_msp: None,
            tab_state: Some(tab_state),
            gof_info: None,
            eff_weights: Some(eff_w_full),
            param_names: b_names,
            coefs: b_data,
            vcov: Vec::new(),
            eform_label: None,
            cmd_title: "Survey: Tabulation".to_string(),
            depvar: String::new(),
            is_over: false,
            over_labels: Vec::new(),
            over_headers: Vec::new(),
            is_ratio: false,
            ratio_legend: Vec::new(),
            is_mean_total_prop: false,
            level: dopts.level,
            is_rep_vce: false,
            rep_vce_label: None,
            rep_mse: false,
            n_reps: None,
        });
        Ok(())
    }

    // =========================================================================
    // 7. Linearized Regression: svy: regress
    // =========================================================================
    fn exec_svy_regress(
        &mut self,
        design: &SvyDesign,
        subrest: &str,
        subpop_expr: Option<&str>,
        dof_override: Option<f64>,
        noadjust: bool,
        prefix_level: f64,
        noheader: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, opts) = split_comma(subrest);
        let mut noconstant = false;
        let mut level = prefix_level;
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "noconstant" | "nocons" | "nocon") {
                noconstant = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            }
        }
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let toks = split_names(&varlist_raw);
        if toks.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        let depvar = toks[0].clone();
        let rhs_tokens = toks[1..].to_vec();

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_all = ds.row_count();
        let dep_col = ds.column_index(&depvar)?;
        let dep_name = ds.variables[dep_col].name.clone();
        let (mut base_mask, mut subpop_mask, base_w_all) =
            build_svy_sample_masks(self, ds, design, &qualifiers, subpop_expr, None)?;

        // First select estimation rows to expand factor variables cleanly
        let pre_rows: Vec<usize> = (0..n_all)
            .filter(|&r| {
                base_mask[r]
                    && subpop_mask.as_ref().map(|sm| sm[r]).unwrap_or(true)
                    && !ds.rows[r][dep_col].is_missing()
            })
            .collect();
        if pre_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let (mut term_names_base, terms) = expand_rhs_design_with_cons(ds, &rhs_tokens, &pre_rows, !noconstant)?;
        if !noconstant {
            term_names_base.push("_cons".to_string());
        }
        let p = term_names_base.len();

        // Filter out rows with missing depvar or RHS (only drop out-of-subpop rows when no subpop is active)
        for r in 0..n_all {
            if !base_mask[r] {
                continue;
            }
            let bad = ds.rows[r][dep_col].is_missing()
                || terms.iter().any(|t| t.eval(&ds.rows[r]).is_none());
            if bad {
                let in_sub = subpop_mask.as_ref().map(|sm| sm[r]).unwrap_or(true);
                if in_sub {
                    base_mask[r] = false;
                    if let Some(ref mut sm) = subpop_mask {
                        sm[r] = false;
                    }
                }
            }
        }
        let sample_rows: Vec<usize> = (0..n_all).filter(|&r| base_mask[r]).collect();
        let n_obs = sample_rows.len();
        if n_obs <= p {
            return Err(rc_err(2001, "insufficient observations"));
        }
        let base_w: Vec<f64> = sample_rows.iter().map(|&r| base_w_all[r]).collect();
        let (eff_w, ps_res, cal_res) =
            apply_design_adjustments(ds, design, &self.matrices, &sample_rows, &base_w)?;
        let in_sub_opt: Option<Vec<bool>> = subpop_mask
            .as_ref()
            .map(|sm| sample_rows.iter().map(|&r| sm[r]).collect());
        let n_sub_opt = in_sub_opt.as_ref().map(|s| s.iter().filter(|&&b| b).count());
        let n_subpop_opt = in_sub_opt.as_ref().map(|s| {
            eff_w
                .iter()
                .zip(s.iter())
                .filter_map(|(&w, &b)| if b { Some(w) } else { None })
                .sum::<f64>()
        });
        let n_pop: f64 = eff_w.iter().sum();

        // Build X'WX and X'Wy on estimation (or subpop) rows
        let mut xtx = vec![vec![0.0_f64; p]; p];
        let mut xty = vec![0.0_f64; p];
        let mut xs: Vec<Vec<f64>> = Vec::with_capacity(n_obs);
        let mut ys: Vec<f64> = Vec::with_capacity(n_obs);
        let mut w_sub_sum = 0.0_f64;
        let mut wy_sub_sum = 0.0_f64;
        for (i, &r) in sample_rows.iter().enumerate() {
            let y = ds.rows[r][dep_col].as_number().unwrap_or(0.0);
            let mut xrow = Vec::with_capacity(p);
            for t in &terms {
                xrow.push(t.eval(&ds.rows[r]).unwrap_or(0.0));
            }
            if !noconstant {
                xrow.push(1.0);
            }
            let in_s = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true);
            if in_s {
                let w = eff_w[i];
                w_sub_sum += w;
                wy_sub_sum += w * y;
                for a in 0..p {
                    let wxa = w * xrow[a];
                    xty[a] += wxa * y;
                    for b in a..p {
                        xtx[a][b] += wxa * xrow[b];
                    }
                }
            }
            xs.push(xrow);
            ys.push(y);
        }
        for a in 0..p {
            for b in 0..a {
                xtx[a][b] = xtx[b][a];
            }
        }
        // Detect collinear/zero columns and invert active block
        let act: Vec<usize> = (0..p).filter(|&j| xtx[j][j].abs() > 1e-12).collect();
        let mut xtx_sub = vec![vec![0.0_f64; act.len()]; act.len()];
        for (ai, &a) in act.iter().enumerate() {
            for (bi, &b) in act.iter().enumerate() {
                xtx_sub[ai][bi] = xtx[a][b];
            }
        }
        let xtx_inv_sub = invert_matrix(&xtx_sub)
            .map_err(|_| rc_err(430, "design matrix is singular"))?;
        let mut xtx_inv = vec![vec![0.0_f64; p]; p];
        for (ai, &a) in act.iter().enumerate() {
            for (bi, &b) in act.iter().enumerate() {
                xtx_inv[a][b] = xtx_inv_sub[ai][bi];
            }
        }
        let mut coefs = vec![0.0_f64; p];
        for a in 0..p {
            for b in 0..p {
                coefs[a] += xtx_inv[a][b] * xty[b];
            }
        }

        // Compute R^2 and parameter linearized scores z_i = (X'WX)^{-1} x_i e_i
        let ybar = if w_sub_sum > 0.0 {
            wy_sub_sum / w_sub_sum
        } else {
            0.0
        };
        let mut rss = 0.0_f64;
        let mut tss = 0.0_f64;
        let mut raw_z: Vec<Vec<f64>> = (0..p).map(|_| vec![0.0_f64; n_obs]).collect();
        for i in 0..n_obs {
            let in_s = in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true);
            if !in_s {
                continue;
            }
            let yhat: f64 = xs[i].iter().zip(&coefs).map(|(a, b)| a * b).sum();
            let e = ys[i] - yhat;
            rss += eff_w[i] * e * e;
            tss += eff_w[i] * (ys[i] - ybar).powi(2);
            for a in 0..p {
                let mut s = 0.0_f64;
                for b in 0..p {
                    s += xtx_inv[a][b] * xs[i][b];
                }
                raw_z[a][i] = s * e;
            }
        }
        let r2 = if tss > 0.0 { (1.0 - rss / tss).clamp(0.0, 1.0) } else { f64::NAN };
        let weighted_scores: Vec<Option<Vec<f64>>> = (0..p)
            .map(|a| {
                Some(adj_weighted_score(
                    &raw_z[a],
                    &base_w,
                    &eff_w,
                    ps_res.as_ref(),
                    cal_res.as_ref(),
                ))
            })
            .collect();
        let stage_cols = StageColumns::extract(ds, design, &sample_rows, false)?;
        let cov_res = compute_multistage_cov(
            &weighted_scores,
            &stage_cols,
            in_sub_opt.as_deref(),
            &design.effective_singleunit(),
        );
        let mut cov_flat = cov_res.cov;
        symmetrize_flat(&mut cov_flat, p);

        let df_r = dof_override.unwrap_or(cov_res.df_r as f64);
        let slope_idx: Vec<usize> = (0..p)
            .filter(|&j| term_names_base[j] != "_cons" && cov_flat[j * p + j] > 0.0)
            .collect();
        let f_opt = if !slope_idx.is_empty() && !cov_res.has_single_missing {
            wald_f_stat(&coefs, &cov_flat, &slope_idx, df_r, !noadjust)
                .map(|(f, d1, d2, pv)| (d1, d2, f, pv))
        } else {
            None
        };

        let ses: Vec<f64> = (0..p)
            .map(|j| {
                let v = cov_flat[j * p + j];
                if v >= 0.0 && v.is_finite() { v.sqrt() } else { f64::NAN }
            })
            .collect();

        if !quiet {
            if !noheader {
                print_svy_header(
                    "Survey: Linear regression",
                    cov_res.stages.first().map(|s| s.n_strata).unwrap_or(1),
                    cov_res.n_psu,
                    n_obs,
                    n_pop,
                    Some(df_r),
                    n_sub_opt.zip(n_subpop_opt),
                    ps_res.as_ref().map(|p| p.n_poststrata),
                    None,
                    f_opt,
                    None,
                    cov_res.n_strata_omit,
                    cov_res.has_census,
                );
                if r2.is_finite() {
                    emit_svy_line(&format!("{:<38}{:>22} = {:>11.4}", "", "R-squared", r2));
                }
            }
            print_svy_coef_table(
                &dep_name,
                &term_names_base,
                &coefs,
                &ses,
                Some(df_r),
                None,
                level,
                "Coefficient",
                "Linearized",
                false,
                false,
                &[],
                &[],
                false,
                &[],
                cov_res.has_single_missing,
            );
        }

        let mut cnames = term_names_base.clone();
        let ceqs = vec![String::new(); p];
        if !noconstant && cnames.len() == p - 1 {
            cnames.push("_cons".to_string());
        }
        let r_table = build_svy_table_matrix(&cnames, &coefs, &ses, Some(df_r), None, level, false);
        self.r_matrices.insert("table".to_string(), r_table);

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("regress".to_string()));
        e_map.insert("cmdname".to_string(), Cell::String("regress".to_string()));
        e_map.insert("depvar".to_string(), Cell::String(dep_name.clone()));
        e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
        e_map.insert("vce".to_string(), Cell::String("linearized".to_string()));
        e_map.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        e_map.insert("N_pop".to_string(), Cell::Number(n_pop));
        e_map.insert("N_strata".to_string(), Cell::Number(cov_res.stages[0].n_strata as f64));
        e_map.insert("N_psu".to_string(), Cell::Number(cov_res.n_psu as f64));
        e_map.insert("df_r".to_string(), Cell::Number(df_r));
        e_map.insert("df_m".to_string(), Cell::Number(slope_idx.len() as f64));
        e_map.insert("r2".to_string(), Cell::Number(r2));
        if let Some((d1, d2, fv, pv)) = f_opt {
            e_map.insert("F".to_string(), Cell::Number(fv));
            e_map.insert("df_m".to_string(), Cell::Number(d1));
            e_map.insert("p".to_string(), Cell::Number(pv));
            e_map.insert("df_r".to_string(), Cell::Number(df_r));
            let _ = d2;
        }
        if let Some(ns) = n_sub_opt {
            e_map.insert("N_sub".to_string(), Cell::Number(ns as f64));
        }
        if let Some(nsp) = n_subpop_opt {
            e_map.insert("N_subpop".to_string(), Cell::Number(nsp));
        }

        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), row_mat(coefs.clone(), &cnames, &ceqs, "y1"));
        e_mats.insert(
            "V".to_string(),
            StataMatrix {
                rows: p,
                cols: p,
                data: cov_flat.clone(),
                row_names: cnames.clone(),
                row_eqs: ceqs.clone(),
                col_names: cnames.clone(),
                col_eqs: ceqs.clone(),
            },
        );

        let mut reg = make_synthetic_svy_reg(
            ModelKind::Ols,
            &dep_name,
            &cnames,
            &coefs,
            &cov_flat,
            &base_mask,
            n_obs,
            Some(df_r),
        );
        reg.depvar_col = dep_col;
        reg.terms = terms;
        reg.noconstant = noconstant;
        reg.r2 = r2;
        reg.f_stat = f_opt.map(|x| x.2);
        reg.df_m = slope_idx.len();

        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for j in 0..p {
            bmap.insert(cnames[j].clone(), coefs[j]);
            semap.insert(cnames[j].clone(), ses[j]);
        }

        let mut eff_w_full = vec![0.0_f64; n_all];
        for (i, &r) in sample_rows.iter().enumerate() {
            eff_w_full[r] = eff_w[i];
        }

        self.e_results = e_map;
        self.e_matrices = e_mats;
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(base_mask.clone());
        self.last_regression = Some(reg);
        self.last_svy = Some(SvyEstState {
            design: design.clone(),
            sample_mask: base_mask,
            subpop_mask,
            n_obs,
            n_sub: n_sub_opt,
            n_pop,
            n_subpop: n_subpop_opt,
            n_strata: cov_res.stages.iter().map(|s| s.n_strata).collect(),
            n_strata_single: cov_res.stages.iter().map(|s| s.n_single).collect(),
            n_strata_certain: cov_res.stages.iter().map(|s| s.n_certain).collect(),
            n_strata_omit: cov_res.n_strata_omit,
            scale_factors: cov_res.stages.iter().map(|s| s.scale_factor).collect(),
            n_psu: cov_res.n_psu,
            n_subpsu: Some(cov_res.n_subpsu),
            df_r: Some(df_r),
            subpop_df_vec: None,
            has_single_missing: cov_res.has_single_missing,
            has_census: cov_res.has_census,
            is_stdized: false,
            is_poststrat: ps_res.is_some(),
            is_calibrated: cal_res.is_some(),
            n_stdstrata: None,
            n_poststrata: ps_res.as_ref().map(|p| p.n_poststrata),
            over_vars: Vec::new(),
            over_n_obs: None,
            over_n_subp: None,
            v_srs: None,
            v_srswr: None,
            v_srssub: None,
            v_srssubwr: None,
            v_msp: None,
            tab_state: None,
            gof_info: None,
            eff_weights: Some(eff_w_full),
            param_names: cnames,
            coefs,
            vcov: cov_flat,
            eform_label: None,
            cmd_title: "Survey: Linear regression".to_string(),
            depvar: dep_name,
            is_over: false,
            over_labels: Vec::new(),
            over_headers: Vec::new(),
            is_ratio: false,
            ratio_legend: Vec::new(),
            is_mean_total_prop: false,
            level,
            is_rep_vce: false,
            rep_vce_label: None,
            rep_mse: false,
            n_reps: None,
        });
        Ok(())
    }

    // =========================================================================
    // 8. Linearized GLMs, Ordered/Multinomial, Survival: svy: logit/probit/...
    // =========================================================================
    fn exec_svy_model(
        &mut self,
        design: &SvyDesign,
        cmd_low: &str,
        subrest: &str,
        subpop_expr: Option<&str>,
        dof_override: Option<f64>,
        noadjust: bool,
        prefix_level: f64,
        eform_opt: Option<&str>,
        prefix_coef: bool,
        noheader: bool,
        quiet: bool,
    ) -> Result<(), String> {
        // Parse subcommand options
        let (main, opts) = split_comma(subrest);
        let mut level = prefix_level;
        let mut eform_lbl = eform_opt.map(str::to_string);
        let mut saw_coef = prefix_coef;
        let mut strata_var: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut exposure_var: Option<String> = None;
        let mut efron = false;
        let mut noconstant = false;
        let mut baseoutcome: Option<f64> = None;
        let mut family_opt: Option<String> = None;
        let mut link_opt: Option<String> = None;
        let mut ll_opt: Option<f64> = None;
        let mut ul_opt: Option<f64> = None;

        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "or" => eform_lbl = Some("Odds ratio".to_string()),
                "hr" => eform_lbl = Some("Haz. ratio".to_string()),
                "irr" => eform_lbl = Some("IRR".to_string()),
                "rrr" => eform_lbl = Some("RRR".to_string()),
                "eform" => eform_lbl = Some("exp(b)".to_string()),
                "coef" | "nohr" => {
                    eform_lbl = None;
                    saw_coef = true;
                }
                "efron" => efron = true,
                "breslow" | "nolog" | "noshow" => {}
                "noconstant" | "nocons" | "nocon" => noconstant = true,
                _ => {
                    if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                        level = inner
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                    } else if let Some(inner) = parse_paren_option(&opt, &["strata", "strat"]) {
                        strata_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                        offset_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                        exposure_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["baseoutcome", "base"]) {
                        baseoutcome = inner.trim().parse::<f64>().ok();
                    } else if let Some(inner) = parse_paren_option(&opt, &["family", "fam"]) {
                        family_opt = Some(inner.trim().to_ascii_lowercase());
                    } else if let Some(inner) = parse_paren_option(&opt, &["link"]) {
                        link_opt = Some(inner.trim().to_ascii_lowercase());
                    } else if let Some(inner) = parse_paren_option(&opt, &["ll"]) {
                        ll_opt = inner.trim().parse::<f64>().ok();
                    } else if let Some(inner) = parse_paren_option(&opt, &["ul"]) {
                        ul_opt = inner.trim().parse::<f64>().ok();
                    }
                }
            }
        }
        let _ = (saw_coef, noconstant, baseoutcome, family_opt, link_opt, ll_opt, ul_opt);

        let canon_cmd = if cmd_low.starts_with("logist") {
            "logistic"
        } else if cmd_low.starts_with("logi") {
            "logit"
        } else if cmd_low.starts_with("prob") {
            "probit"
        } else if cmd_low.starts_with("clogl") {
            "cloglog"
        } else if cmd_low.starts_with("pois") {
            "poisson"
        } else if cmd_low.starts_with("ologi") {
            "ologit"
        } else if cmd_low.starts_with("oprob") {
            "oprobit"
        } else if cmd_low.starts_with("mlogi") {
            "mlogit"
        } else if cmd_low.starts_with("stco") {
            "stcox"
        } else if cmd_low.starts_with("nbre") {
            "nbreg"
        } else if cmd_low == "gnbreg" {
            "gnbreg"
        } else if cmd_low == "glm" {
            "glm"
        } else if cmd_low.starts_with("tobi") {
            "tobit"
        } else if cmd_low == "intreg" {
            "intreg"
        } else if cmd_low == "truncreg" {
            "truncreg"
        } else if cmd_low == "streg" {
            "streg"
        } else {
            "ivregress"
        };

        // Dedicated fast exact linearized path for stcox (supports strata() + Breslow ties!)
        if canon_cmd == "stcox" {
            return self.exec_svy_stcox(
                design,
                main,
                subpop_expr,
                strata_var.as_deref(),
                efron,
                dof_override,
                noadjust,
                level,
                eform_lbl,
                noheader,
                quiet,
            );
        }

        // Dedicated linearized path for logit/logistic/probit/cloglog/poisson using exact IRWS + score linearization
        if matches!(
            canon_cmd,
            "logit" | "logistic" | "probit" | "cloglog" | "poisson"
        ) {
            return self.exec_svy_glm_binary_poisson(
                design,
                canon_cmd,
                main,
                subpop_expr,
                offset_var.as_deref(),
                exposure_var.as_deref(),
                dof_override,
                noadjust,
                level,
                eform_lbl,
                noheader,
                quiet,
            );
        }

        // General weighted-command + numerical-score fallback for ologit, oprobit, mlogit, nbreg, glm, tobit, intreg, truncreg, streg, ivregress
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let temp_w = "__dodo_svy_effw";
        let (sample_rows, base_mask, subpop_mask, base_w, eff_w, ps_res, cal_res) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let (bm, sm, bw_all) =
                build_svy_sample_masks(self, ds, design, &qualifiers, subpop_expr, None)?;
            let sr: Vec<usize> = (0..ds.row_count()).filter(|&r| bm[r]).collect();
            let bw: Vec<f64> = sr.iter().map(|&r| bw_all[r]).collect();
            let (ew, ps, cal) = apply_design_adjustments(ds, design, &self.matrices, &sr, &bw)?;
            (sr, bm, sm, bw, ew, ps, cal)
        };
        let n_all = base_mask.len();
        let mut eff_w_full = vec![0.0_f64; n_all];
        for (i, &r) in sample_rows.iter().enumerate() {
            let in_s = subpop_mask.as_ref().map(|m| m[r]).unwrap_or(true);
            if in_s {
                eff_w_full[r] = eff_w[i];
            }
        }
        {
            let ds_mut = self.dataset.as_mut().unwrap();
            let cells: Vec<Cell> = eff_w_full
                .iter()
                .map(|&v| if v > 0.0 { Cell::Number(v) } else { Cell::Missing })
                .collect();
            let _ = ds_mut.drop_variable(temp_w);
            ds_mut.add_variable(temp_w.to_string(), VariableType::Double, cells)?;
        }
        let inner_cmd = if opts.trim().is_empty() {
            format!("{canon_cmd} {varlist_raw} [pw={temp_w}]")
        } else {
            format!("{canon_cmd} {varlist_raw} [pw={temp_w}], {opts}")
        };
        let fit_res = self.exec_command_line(&inner_cmd, true);
        if let Some(ds_mut) = self.dataset.as_mut() {
            let _ = ds_mut.drop_variable(temp_w);
        }
        fit_res?;

        // Recompute linearized covariance for ologit/oprobit using exact analytical scores!
        if matches!(canon_cmd, "ologit" | "oprobit") {
            if let Some(reg) = self.last_regression.clone() {
                let ds = self.dataset.as_ref().unwrap();
                let is_logit = canon_cmd == "ologit";
                let k_x = reg.terms.len();
                let outcomes = &reg.categories;
                let n_cut = outcomes.len().saturating_sub(1);
                let betas = &reg.coefs[..k_x];
                let cutpoints = &reg.coefs[k_x..k_x + n_cut];
                let p_tot = k_x + n_cut;
                let mut scores: Vec<Vec<f64>> = vec![vec![0.0; sample_rows.len()]; p_tot];
                let mut hess = vec![vec![0.0_f64; p_tot]; p_tot];
                let cdf = |z: f64| {
                    if is_logit {
                        1.0 / (1.0 + (-z).exp())
                    } else {
                        normal_cdf(z)
                    }
                };
                let pdf = |z: f64| {
                    if is_logit {
                        let p = 1.0 / (1.0 + (-z).exp());
                        p * (1.0 - p)
                    } else {
                        (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt()
                    }
                };
                let in_sub_opt: Option<Vec<bool>> = subpop_mask
                    .as_ref()
                    .map(|sm| sample_rows.iter().map(|&r| sm[r]).collect());
                let mut outcome_map: HashMap<i64, usize> = HashMap::new();
                for (oi, &ov) in outcomes.iter().enumerate() {
                    outcome_map.insert(ov.round() as i64, oi);
                }
                for (i, &r) in sample_rows.iter().enumerate() {
                    if in_sub_opt.as_ref().map(|s| !s[i]).unwrap_or(false) {
                        continue;
                    }
                    let Some(yv) = ds.rows[r][reg.depvar_col].as_number() else {
                        continue;
                    };
                    let Some(&oi) = outcome_map.get(&(yv.round() as i64)) else {
                        continue;
                    };
                    let mut x = Vec::with_capacity(k_x);
                    let mut ok = true;
                    for t in &reg.terms {
                        match t.eval(&ds.rows[r]) {
                            Some(v) => x.push(v),
                            None => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                    let eta: f64 = x.iter().zip(betas.iter()).map(|(a, b)| a * b).sum();
                    let hi = if oi < n_cut { cutpoints[oi] - eta } else { f64::INFINITY };
                    let lo = if oi > 0 { cutpoints[oi - 1] - eta } else { f64::NEG_INFINITY };
                    let fhi = if hi.is_finite() { cdf(hi) } else { 1.0 };
                    let flo = if lo.is_finite() { cdf(lo) } else { 0.0 };
                    let prob = (fhi - flo).max(1e-15);
                    let phi_hi = if hi.is_finite() { pdf(hi) } else { 0.0 };
                    let phi_lo = if lo.is_finite() { pdf(lo) } else { 0.0 };
                    let dphi = |z: f64| {
                        if is_logit {
                            let pr = 1.0 / (1.0 + (-z).exp());
                            let pf = pr * (1.0 - pr);
                            pf * (1.0 - 2.0 * pr)
                        } else {
                            -z * (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt()
                        }
                    };
                    let dphi_hi = if hi.is_finite() { dphi(hi) } else { 0.0 };
                    let dphi_lo = if lo.is_finite() { dphi(lo) } else { 0.0 };
                    let r_hi = phi_hi / prob;
                    let r_lo = phi_lo / prob;
                    let mut g = vec![0.0_f64; p_tot];
                    let d_eta = r_lo - r_hi;
                    for j in 0..k_x {
                        g[j] = d_eta * x[j];
                    }
                    if oi < n_cut {
                        g[k_x + oi] = r_hi;
                    }
                    if oi > 0 {
                        g[k_x + oi - 1] = -r_lo;
                    }
                    let wi = eff_w[i];
                    for a in 0..p_tot {
                        scores[a][i] = g[a];
                    }
                    // Exact negative Hessian -d^2 ln(P_i) / d(theta) d(theta)'
                    let h_ee = d_eta * d_eta - (dphi_hi - dphi_lo) / prob;
                    for a in 0..k_x {
                        for b in a..k_x {
                            hess[a][b] += wi * h_ee * x[a] * x[b];
                        }
                    }
                    if oi < n_cut {
                        let h_hh = r_hi * r_hi - dphi_hi / prob;
                        let h_eh = d_eta * r_hi + dphi_hi / prob;
                        for a in 0..k_x {
                            hess[a][k_x + oi] += wi * h_eh * x[a];
                        }
                        hess[k_x + oi][k_x + oi] += wi * h_hh;
                    }
                    if oi > 0 {
                        let h_ll = r_lo * r_lo + dphi_lo / prob;
                        let h_el = -d_eta * r_lo - dphi_lo / prob;
                        for a in 0..k_x {
                            hess[a][k_x + oi - 1] += wi * h_el * x[a];
                        }
                        hess[k_x + oi - 1][k_x + oi - 1] += wi * h_ll;
                    }
                    if oi > 0 && oi < n_cut {
                        let h_hl = -r_hi * r_lo;
                        hess[k_x + oi - 1][k_x + oi] += wi * h_hl;
                    }
                }
                for a in 0..p_tot {
                    for b in 0..a {
                        hess[a][b] = hess[b][a];
                    }
                }
                if let Ok(h_inv) = invert_matrix(&hess) {
                    let mut raw_u: Vec<Vec<f64>> = (0..p_tot).map(|_| vec![0.0; sample_rows.len()]).collect();
                    for i in 0..sample_rows.len() {
                        for a in 0..p_tot {
                            let mut s = 0.0;
                            for b in 0..p_tot {
                                s += h_inv[a][b] * scores[b][i];
                            }
                            raw_u[a][i] = s;
                        }
                    }
                    let wscores: Vec<Option<Vec<f64>>> = (0..p_tot)
                        .map(|a| {
                            Some(adj_weighted_score(
                                &raw_u[a],
                                &base_w,
                                &eff_w,
                                ps_res.as_ref(),
                                cal_res.as_ref(),
                            ))
                        })
                        .collect();
                    let stage_cols = StageColumns::extract(ds, design, &sample_rows, false)?;
                    let cov_res = compute_multistage_cov(
                        &wscores,
                        &stage_cols,
                        in_sub_opt.as_deref(),
                        &design.effective_singleunit(),
                    );
                    let mut cov_flat = cov_res.cov;
                    symmetrize_flat(&mut cov_flat, p_tot);
                    let df_r = dof_override.unwrap_or(cov_res.df_r as f64);
                    let all_b = reg.coefs[..p_tot].to_vec();
                    let mut cnames = reg.term_names[..k_x].to_vec();
                    let mut ceqs = vec![reg.depvar_name.clone(); k_x];
                    for ci in 0..n_cut {
                        cnames.push("_cons".to_string());
                        ceqs.push(format!("/cut{}", ci + 1));
                    }
                    let full_names: Vec<String> = ceqs
                        .iter()
                        .zip(cnames.iter())
                        .map(|(e, n)| format!("{e}:{n}"))
                        .collect();
                    let ses: Vec<f64> = (0..p_tot)
                        .map(|j| {
                            let v = cov_flat[j * p_tot + j];
                            if v >= 0.0 && v.is_finite() { v.sqrt() } else { f64::NAN }
                        })
                        .collect();
                    let n_obs = sample_rows.len();
                    let n_pop: f64 = eff_w.iter().sum();
                    let n_sub_opt = in_sub_opt.as_ref().map(|s| s.iter().filter(|&&b| b).count());
                    let n_subpop_opt = in_sub_opt.as_ref().map(|s| {
                        eff_w.iter().zip(s.iter()).filter_map(|(&w, &b)| if b { Some(w) } else { None }).sum()
                    });
                    let f_idx: Vec<usize> = (0..k_x).collect();
                    let f_opt = wald_f_stat(&all_b, &cov_flat, &f_idx, df_r, !noadjust)
                        .map(|(f, d1, d2, pv)| (d1, d2, f, pv));
                    let title = if is_logit {
                        "Survey: Ordered logistic regression"
                    } else {
                        "Survey: Ordered probit regression"
                    };
                    if !quiet {
                        if !noheader {
                            print_svy_header(
                                title,
                                cov_res.stages[0].n_strata,
                                cov_res.n_psu,
                                n_obs,
                                n_pop,
                                Some(df_r),
                                n_sub_opt.zip(n_subpop_opt),
                                ps_res.as_ref().map(|p| p.n_poststrata),
                                None,
                                f_opt,
                                None,
                                cov_res.n_strata_omit,
                                cov_res.has_census,
                            );
                        }
                        print_svy_coef_table(
                            &reg.depvar_name,
                            &full_names,
                            &all_b,
                            &ses,
                            Some(df_r),
                            None,
                            level,
                            eform_lbl.as_deref().unwrap_or("Coefficient"),
                            "Linearized",
                            eform_lbl.is_some(),
                            false,
                            &[],
                            &[],
                            false,
                            &[],
                            cov_res.has_single_missing,
                        );
                    }
                    self.e_results.insert("prefix".to_string(), Cell::String("svy".to_string()));
                    self.e_results.insert("vce".to_string(), Cell::String("linearized".to_string()));
                    self.e_results.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
                    self.e_results.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
                    self.e_results.insert("N".to_string(), Cell::Number(n_obs as f64));
                    self.e_results.insert("N_pop".to_string(), Cell::Number(n_pop));
                    self.e_results.insert("N_strata".to_string(), Cell::Number(cov_res.stages[0].n_strata as f64));
                    self.e_results.insert("N_psu".to_string(), Cell::Number(cov_res.n_psu as f64));
                    self.e_results.insert("df_r".to_string(), Cell::Number(df_r));
                    if let Some((d1, _, fv, pv)) = f_opt {
                        self.e_results.insert("F".to_string(), Cell::Number(fv));
                        self.e_results.insert("df_m".to_string(), Cell::Number(d1));
                        self.e_results.insert("p".to_string(), Cell::Number(pv));
                    }
                    self.e_matrices.insert("b".to_string(), row_mat(all_b.clone(), &cnames, &ceqs, "y1"));
                    self.e_matrices.insert(
                        "V".to_string(),
                        StataMatrix {
                            rows: p_tot,
                            cols: p_tot,
                            data: cov_flat.clone(),
                            row_names: cnames.clone(),
                            row_eqs: ceqs.clone(),
                            col_names: cnames.clone(),
                            col_eqs: ceqs.clone(),
                        },
                    );
                    let r_table = build_svy_table_matrix(
                        &full_names,
                        &all_b,
                        &ses,
                        Some(df_r),
                        None,
                        level,
                        eform_lbl.is_some(),
                    );
                    self.r_matrices.insert("table".to_string(), r_table);
                    let mut bmap = HashMap::new();
                    let mut semap = HashMap::new();
                    for j in 0..p_tot {
                        bmap.insert(full_names[j].clone(), all_b[j]);
                        semap.insert(full_names[j].clone(), ses[j]);
                    }
                    self.b_coefs = Some(bmap);
                    self.se_coefs = Some(semap);
                    self.last_svy = Some(SvyEstState {
                        design: design.clone(),
                        sample_mask: base_mask,
                        subpop_mask,
                        n_obs,
                        n_sub: n_sub_opt,
                        n_pop,
                        n_subpop: n_subpop_opt,
                        n_strata: cov_res.stages.iter().map(|s| s.n_strata).collect(),
                        n_strata_single: cov_res.stages.iter().map(|s| s.n_single).collect(),
                        n_strata_certain: cov_res.stages.iter().map(|s| s.n_certain).collect(),
                        n_strata_omit: cov_res.n_strata_omit,
                        scale_factors: cov_res.stages.iter().map(|s| s.scale_factor).collect(),
                        n_psu: cov_res.n_psu,
                        n_subpsu: Some(cov_res.n_subpsu),
                        df_r: Some(df_r),
                        subpop_df_vec: None,
                        has_single_missing: cov_res.has_single_missing,
                        has_census: cov_res.has_census,
                        is_stdized: false,
                        is_poststrat: ps_res.is_some(),
                        is_calibrated: cal_res.is_some(),
                        n_stdstrata: None,
                        n_poststrata: ps_res.as_ref().map(|p| p.n_poststrata),
                        over_vars: Vec::new(),
                        over_n_obs: None,
                        over_n_subp: None,
                        v_srs: None,
                        v_srswr: None,
                        v_srssub: None,
                        v_srssubwr: None,
                        v_msp: None,
                        tab_state: None,
                        gof_info: None,
                        eff_weights: Some(eff_w_full),
                        param_names: full_names,
                        coefs: all_b,
                        vcov: cov_flat,
                        eform_label: eform_lbl,
                        cmd_title: title.to_string(),
                        depvar: reg.depvar_name,
                        is_over: false,
                        over_labels: Vec::new(),
                        over_headers: Vec::new(),
                        is_ratio: false,
                        ratio_legend: Vec::new(),
                        is_mean_total_prop: false,
                        level,
                        is_rep_vce: false,
                        rep_vce_label: None,
                        rep_mse: false,
                        n_reps: None,
                    });
                    return Ok(());
                }
            }
        }

        // For other commands fitted with [pw=__dodo_svy_effw], annotate survey e() metadata
        let ds = self.dataset.as_ref().unwrap();
        let stage_cols = StageColumns::extract(ds, design, &sample_rows, false)?;
        let n_strata = {
            let mut hs = HashSet::new();
            for s in &stage_cols.stages[0].strata_keys {
                hs.insert(s.as_str());
            }
            hs.len()
        };
        let n_psu = {
            let mut hs = HashSet::new();
            for i in 0..sample_rows.len() {
                hs.insert((
                    stage_cols.stages[0].strata_keys[i].as_str(),
                    stage_cols.stages[0].su_keys[i].as_str(),
                ));
            }
            hs.len()
        };
        let df_r = dof_override.unwrap_or(n_psu.saturating_sub(n_strata) as f64);
        let n_pop: f64 = eff_w.iter().sum();
        self.e_results.insert("prefix".to_string(), Cell::String("svy".to_string()));
        self.e_results.insert("vce".to_string(), Cell::String("linearized".to_string()));
        self.e_results.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        self.e_results.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        self.e_results.insert("N_strata".to_string(), Cell::Number(n_strata as f64));
        self.e_results.insert("N_psu".to_string(), Cell::Number(n_psu as f64));
        self.e_results.insert("N_pop".to_string(), Cell::Number(n_pop));
        self.e_results.insert("df_r".to_string(), Cell::Number(df_r));
        if let (Some(b), Some(v)) = (self.e_matrices.get("b").cloned(), self.e_matrices.get("V").cloned()) {
            let pnames: Vec<String> = (0..b.cols)
                .map(|j| {
                    let eq = b.col_eqs.get(j).map(String::as_str).unwrap_or("");
                    let cn = b.col_names.get(j).map(String::as_str).unwrap_or("");
                    if eq.is_empty() { cn.to_string() } else { format!("{eq}:{cn}") }
                })
                .collect();
            self.last_svy = Some(SvyEstState {
                design: design.clone(),
                sample_mask: base_mask,
                subpop_mask,
                n_obs: sample_rows.len(),
                n_sub: None,
                n_pop,
                n_subpop: None,
                n_strata: vec![n_strata],
                n_strata_single: vec![0],
                n_strata_certain: vec![0],
                n_strata_omit: 0,
                scale_factors: vec![1.0],
                n_psu,
                n_subpsu: None,
                df_r: Some(df_r),
                subpop_df_vec: None,
                has_single_missing: false,
                has_census: false,
                is_stdized: false,
                is_poststrat: ps_res.is_some(),
                is_calibrated: cal_res.is_some(),
                n_stdstrata: None,
                n_poststrata: ps_res.as_ref().map(|p| p.n_poststrata),
                over_vars: Vec::new(),
                over_n_obs: None,
                over_n_subp: None,
                v_srs: None,
                v_srswr: None,
                v_srssub: None,
                v_srssubwr: None,
                v_msp: None,
                tab_state: None,
                gof_info: None,
                eff_weights: Some(eff_w_full),
                param_names: pnames,
                coefs: b.data,
                vcov: v.data,
                eform_label: eform_lbl,
                cmd_title: format!("Survey: {canon_cmd}"),
                depvar: String::new(),
                is_over: false,
                over_labels: Vec::new(),
                over_headers: Vec::new(),
                is_ratio: false,
                ratio_legend: Vec::new(),
                is_mean_total_prop: false,
                level,
                is_rep_vce: false,
                rep_vce_label: None,
                rep_mse: false,
                n_reps: None,
            });
            if !quiet {
                let _ = self.exec_svy_replay("", false);
            }
        }
        Ok(())
    }

    /// Exact IRWS + Taylor-linearized sandwich for `svy: logit/logistic/probit/cloglog/poisson`.
    fn exec_svy_glm_binary_poisson(
        &mut self,
        design: &SvyDesign,
        canon_cmd: &str,
        main: &str,
        subpop_expr: Option<&str>,
        offset_var: Option<&str>,
        exposure_var: Option<&str>,
        dof_override: Option<f64>,
        noadjust: bool,
        level: f64,
        eform_lbl: Option<String>,
        noheader: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let toks = split_names(&varlist_raw);
        if toks.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        let depvar = toks[0].clone();
        let rhs_tokens = toks[1..].to_vec();

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_all = ds.row_count();
        let dep_col = ds.column_index(&depvar)?;
        let dep_name = ds.variables[dep_col].name.clone();
        let off_col = match offset_var.or(exposure_var) {
            Some(v) => Some(ds.column_index(v)?),
            None => None,
        };
        let off_is_log = exposure_var.is_some();

        let (mut base_mask, mut subpop_mask, base_w_all) =
            build_svy_sample_masks(self, ds, design, &qualifiers, subpop_expr, None)?;
        let pre_rows: Vec<usize> = (0..n_all)
            .filter(|&r| {
                base_mask[r]
                    && subpop_mask.as_ref().map(|sm| sm[r]).unwrap_or(true)
                    && !ds.rows[r][dep_col].is_missing()
            })
            .collect();
        if pre_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let (mut term_names_base, terms) = expand_rhs_design_with_cons(ds, &rhs_tokens, &pre_rows, true)?;
        term_names_base.push("_cons".to_string());
        let p = term_names_base.len();

        for r in 0..n_all {
            if !base_mask[r] {
                continue;
            }
            let bad = ds.rows[r][dep_col].is_missing()
                || off_col.map(|c| ds.rows[r][c].is_missing()).unwrap_or(false)
                || terms.iter().any(|t| t.eval(&ds.rows[r]).is_none());
            if bad {
                let in_sub = subpop_mask.as_ref().map(|sm| sm[r]).unwrap_or(true);
                if in_sub {
                    base_mask[r] = false;
                    if let Some(ref mut sm) = subpop_mask {
                        sm[r] = false;
                    }
                }
            }
        }
        let sample_rows: Vec<usize> = (0..n_all).filter(|&r| base_mask[r]).collect();
        let n_obs = sample_rows.len();
        if n_obs == 0 {
            return Err(rc_err(2000, "no observations"));
        }
        let base_w: Vec<f64> = sample_rows.iter().map(|&r| base_w_all[r]).collect();
        let (eff_w, ps_res, cal_res) =
            apply_design_adjustments(ds, design, &self.matrices, &sample_rows, &base_w)?;
        let in_sub_opt: Option<Vec<bool>> = subpop_mask
            .as_ref()
            .map(|sm| sample_rows.iter().map(|&r| sm[r]).collect());

        let is_binary = canon_cmd != "poisson";
        let mut xs: Vec<Vec<f64>> = Vec::with_capacity(n_obs);
        let mut ys: Vec<f64> = Vec::with_capacity(n_obs);
        let mut offs: Vec<f64> = Vec::with_capacity(n_obs);
        for &r in &sample_rows {
            let y_raw = ds.rows[r][dep_col].as_number().unwrap_or(0.0);
            let y = if is_binary {
                if y_raw != 0.0 { 1.0 } else { 0.0 }
            } else {
                y_raw
            };
            let mut xrow = Vec::with_capacity(p);
            for t in &terms {
                xrow.push(t.eval(&ds.rows[r]).unwrap_or(0.0));
            }
            xrow.push(1.0);
            let ov = off_col
                .and_then(|c| ds.rows[r][c].as_number())
                .map(|v| if off_is_log { v.max(1e-300).ln() } else { v })
                .unwrap_or(0.0);
            xs.push(xrow);
            ys.push(y);
            offs.push(ov);
        }

        // Newton-Raphson / IRLS optimization
        let mut beta = vec![0.0_f64; p];
        if canon_cmd == "poisson" {
            let mut wy = 0.0;
            let mut ww = 0.0;
            for i in 0..n_obs {
                if in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true) {
                    wy += eff_w[i] * ys[i];
                    ww += eff_w[i];
                }
            }
            if wy > 0.0 && ww > 0.0 {
                beta[p - 1] = (wy / ww).ln();
            }
        }
        let mut h_inv = vec![vec![0.0_f64; p]; p];
        let mut phat = vec![0.0_f64; n_obs];
        let mut sr_vec = vec![0.0_f64; n_obs];
        for _iter in 0..100 {
            let mut grad = vec![0.0_f64; p];
            let mut info = vec![vec![0.0_f64; p]; p];
            for i in 0..n_obs {
                let eta: f64 = xs[i].iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>() + offs[i];
                let (mu, wt, sr) = match canon_cmd {
                    "logit" | "logistic" => {
                        let e = eta.clamp(-35.0, 35.0);
                        let pr = 1.0 / (1.0 + (-e).exp());
                        (pr, pr * (1.0 - pr), ys[i] - pr)
                    }
                    "probit" => {
                        let e = eta.clamp(-8.0, 8.0);
                        let pr = normal_cdf(e).clamp(1e-15, 1.0 - 1e-15);
                        let phi = (-0.5 * e * e).exp() / (2.0 * std::f64::consts::PI).sqrt();
                        let d = (pr * (1.0 - pr)).max(1e-15);
                        (pr, phi * phi / d, (ys[i] - pr) * phi / d)
                    }
                    "cloglog" => {
                        let e = eta.clamp(-20.0, 3.0);
                        let ee = e.exp();
                        let pr = (1.0 - (-ee).exp()).clamp(1e-15, 1.0 - 1e-15);
                        let dp = (ee * (-ee).exp()).max(1e-15);
                        let d = (pr * (1.0 - pr)).max(1e-15);
                        (pr, dp * dp / d, (ys[i] - pr) * dp / d)
                    }
                    _ => {
                        let e = eta.clamp(-30.0, 30.0);
                        let mu = e.exp();
                        (mu, mu, ys[i] - mu)
                    }
                };
                phat[i] = mu;
                sr_vec[i] = sr;
                if in_sub_opt.as_ref().map(|s| !s[i]).unwrap_or(false) {
                    continue;
                }
                let wi = eff_w[i];
                for a in 0..p {
                    grad[a] += wi * sr * xs[i][a];
                    let wxa = wi * wt * xs[i][a];
                    for b in a..p {
                        info[a][b] += wxa * xs[i][b];
                    }
                }
            }
            for a in 0..p {
                for b in 0..a {
                    info[a][b] = info[b][a];
                }
            }
            let act: Vec<usize> = (0..p).filter(|&j| info[j][j].abs() > 1e-12).collect();
            let mut isub = vec![vec![0.0_f64; act.len()]; act.len()];
            for (ai, &a) in act.iter().enumerate() {
                for (bi, &b) in act.iter().enumerate() {
                    isub[ai][bi] = info[a][b];
                }
            }
            let isub_inv = invert_matrix(&isub)
                .map_err(|_| rc_err(430, "Hessian is singular"))?;
            h_inv = vec![vec![0.0_f64; p]; p];
            for (ai, &a) in act.iter().enumerate() {
                for (bi, &b) in act.iter().enumerate() {
                    h_inv[a][b] = isub_inv[ai][bi];
                }
            }
            let mut max_step = 0.0_f64;
            for a in 0..p {
                let mut step = 0.0_f64;
                for b in 0..p {
                    step += h_inv[a][b] * grad[b];
                }
                beta[a] += step;
                if step.abs() > max_step {
                    max_step = step.abs();
                }
            }
            if max_step < 1e-10 {
                break;
            }
        }

        // Refresh phat & sr_vec at converged beta
        for i in 0..n_obs {
            let eta: f64 = xs[i].iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>() + offs[i];
            let (mu, sr) = match canon_cmd {
                "logit" | "logistic" => {
                    let e = eta.clamp(-35.0, 35.0);
                    let pr = 1.0 / (1.0 + (-e).exp());
                    (pr, ys[i] - pr)
                }
                "probit" => {
                    let e = eta.clamp(-8.0, 8.0);
                    let pr = normal_cdf(e).clamp(1e-15, 1.0 - 1e-15);
                    let phi = (-0.5 * e * e).exp() / (2.0 * std::f64::consts::PI).sqrt();
                    (pr, (ys[i] - pr) * phi / (pr * (1.0 - pr)).max(1e-15))
                }
                "cloglog" => {
                    let e = eta.clamp(-20.0, 3.0);
                    let ee = e.exp();
                    let pr = (1.0 - (-ee).exp()).clamp(1e-15, 1.0 - 1e-15);
                    let dp = (ee * (-ee).exp()).max(1e-15);
                    (pr, (ys[i] - pr) * dp / (pr * (1.0 - pr)).max(1e-15))
                }
                _ => {
                    let mu = eta.clamp(-30.0, 30.0).exp();
                    (mu, ys[i] - mu)
                }
            };
            phat[i] = mu;
            sr_vec[i] = sr;
        }

        let mut raw_z: Vec<Vec<f64>> = (0..p).map(|_| vec![0.0_f64; n_obs]).collect();
        for i in 0..n_obs {
            if in_sub_opt.as_ref().map(|s| !s[i]).unwrap_or(false) {
                continue;
            }
            for a in 0..p {
                let mut s = 0.0_f64;
                for b in 0..p {
                    s += h_inv[a][b] * xs[i][b];
                }
                raw_z[a][i] = s * sr_vec[i];
            }
        }
        let wscores: Vec<Option<Vec<f64>>> = (0..p)
            .map(|a| {
                Some(adj_weighted_score(
                    &raw_z[a],
                    &base_w,
                    &eff_w,
                    ps_res.as_ref(),
                    cal_res.as_ref(),
                ))
            })
            .collect();
        let stage_cols = StageColumns::extract(ds, design, &sample_rows, false)?;
        let cov_res = compute_multistage_cov(
            &wscores,
            &stage_cols,
            in_sub_opt.as_deref(),
            &design.effective_singleunit(),
        );
        let mut cov_flat = cov_res.cov;
        symmetrize_flat(&mut cov_flat, p);

        let df_r = dof_override.unwrap_or(cov_res.df_r as f64);
        let slope_idx: Vec<usize> = (0..p)
            .filter(|&j| term_names_base[j] != "_cons" && cov_flat[j * p + j] > 0.0)
            .collect();
        let f_opt = if !slope_idx.is_empty() && !cov_res.has_single_missing {
            wald_f_stat(&beta, &cov_flat, &slope_idx, df_r, !noadjust)
                .map(|(f, d1, d2, pv)| (d1, d2, f, pv))
        } else {
            None
        };
        let ses: Vec<f64> = (0..p)
            .map(|j| {
                let v = cov_flat[j * p + j];
                if v >= 0.0 && v.is_finite() { v.sqrt() } else { f64::NAN }
            })
            .collect();
        let n_pop: f64 = eff_w.iter().sum();
        let n_sub_opt = in_sub_opt.as_ref().map(|s| s.iter().filter(|&&b| b).count());
        let n_subpop_opt = in_sub_opt.as_ref().map(|s| {
            eff_w.iter().zip(s.iter()).filter_map(|(&w, &b)| if b { Some(w) } else { None }).sum()
        });
        let title = match canon_cmd {
            "logit" | "logistic" => "Survey: Logistic regression",
            "probit" => "Survey: Probit regression",
            "cloglog" => "Survey: Complementary log-log regression",
            _ => "Survey: Poisson regression",
        };
        if !quiet {
            if !noheader {
                print_svy_header(
                    title,
                    cov_res.stages[0].n_strata,
                    cov_res.n_psu,
                    n_obs,
                    n_pop,
                    Some(df_r),
                    n_sub_opt.zip(n_subpop_opt),
                    ps_res.as_ref().map(|p| p.n_poststrata),
                    None,
                    f_opt,
                    None,
                    cov_res.n_strata_omit,
                    cov_res.has_census,
                );
                if let Some(ref cal) = cal_res {
                    emit_svy_line(&format!("     Calibration: {}", cal.method));
                }
            }
            print_svy_coef_table(
                &dep_name,
                &term_names_base,
                &beta,
                &ses,
                Some(df_r),
                None,
                level,
                eform_lbl.as_deref().unwrap_or("Coefficient"),
                "Linearized",
                eform_lbl.is_some(),
                false,
                &[],
                &[],
                false,
                &[],
                cov_res.has_single_missing,
            );
        }

        let mut cnames = term_names_base.clone();
        let ceqs = vec![String::new(); p];
        if cnames.len() == p - 1 {
            cnames.push("_cons".to_string());
        }
        let r_table = build_svy_table_matrix(
            &cnames,
            &beta,
            &ses,
            Some(df_r),
            None,
            level,
            eform_lbl.is_some(),
        );
        self.r_matrices.insert("table".to_string(), r_table);

        let kind = match canon_cmd {
            "logit" | "logistic" => ModelKind::Logit,
            "probit" => ModelKind::Probit,
            "cloglog" => ModelKind::Cloglog,
            _ => ModelKind::Poisson,
        };
        let mut reg = make_synthetic_svy_reg(
            kind,
            &dep_name,
            &cnames,
            &beta,
            &cov_flat,
            &base_mask,
            n_obs,
            Some(df_r),
        );
        reg.depvar_col = dep_col;
        reg.terms = terms;
        reg.noconstant = false;
        reg.offset_col = off_col;
        reg.offset_is_log = off_is_log;
        reg.df_m = slope_idx.len();
        reg.f_stat = f_opt.map(|x| x.2);

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String(canon_cmd.to_string()));
        e_map.insert("cmdname".to_string(), Cell::String(canon_cmd.to_string()));
        e_map.insert("depvar".to_string(), Cell::String(dep_name.clone()));
        e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
        e_map.insert("vce".to_string(), Cell::String("linearized".to_string()));
        e_map.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        e_map.insert("N_pop".to_string(), Cell::Number(n_pop));
        e_map.insert("N_strata".to_string(), Cell::Number(cov_res.stages[0].n_strata as f64));
        e_map.insert("N_psu".to_string(), Cell::Number(cov_res.n_psu as f64));
        e_map.insert("df_r".to_string(), Cell::Number(df_r));
        e_map.insert("df_m".to_string(), Cell::Number(slope_idx.len() as f64));
        if let Some((d1, _, fv, pv)) = f_opt {
            e_map.insert("F".to_string(), Cell::Number(fv));
            e_map.insert("df_m".to_string(), Cell::Number(d1));
            e_map.insert("p".to_string(), Cell::Number(pv));
        }
        if let Some(ns) = n_sub_opt {
            e_map.insert("N_sub".to_string(), Cell::Number(ns as f64));
        }
        if let Some(nsp) = n_subpop_opt {
            e_map.insert("N_subpop".to_string(), Cell::Number(nsp));
        }

        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), row_mat(beta.clone(), &cnames, &ceqs, "y1"));
        e_mats.insert(
            "V".to_string(),
            StataMatrix {
                rows: p,
                cols: p,
                data: cov_flat.clone(),
                row_names: cnames.clone(),
                row_eqs: ceqs.clone(),
                col_names: cnames.clone(),
                col_eqs: ceqs.clone(),
            },
        );
        let gof_info = if matches!(canon_cmd, "logit" | "logistic" | "probit") {
            let mut gy = Vec::new();
            let mut gp = Vec::new();
            let mut gw = Vec::new();
            let mut gr = Vec::new();
            for i in 0..n_obs {
                if in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true) {
                    gy.push(ys[i]);
                    gp.push(phat[i]);
                    gw.push(eff_w[i]);
                    gr.push(sample_rows[i]);
                }
            }
            Some(SvyGofInfo {
                depvar: dep_name.clone(),
                model_kind: if canon_cmd == "probit" {
                    "probit".to_string()
                } else {
                    "logit".to_string()
                },
                y: gy,
                phat: gp,
                weights: gw,
                row_indices: gr,
            })
        } else {
            None
        };

        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for j in 0..p {
            bmap.insert(cnames[j].clone(), beta[j]);
            semap.insert(cnames[j].clone(), ses[j]);
        }
        let mut eff_w_full = vec![0.0_f64; n_all];
        for (i, &r) in sample_rows.iter().enumerate() {
            eff_w_full[r] = eff_w[i];
        }

        self.e_results = e_map;
        self.e_matrices = e_mats;
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(base_mask.clone());
        self.last_regression = Some(reg);
        self.last_svy = Some(SvyEstState {
            design: design.clone(),
            sample_mask: base_mask,
            subpop_mask,
            n_obs,
            n_sub: n_sub_opt,
            n_pop,
            n_subpop: n_subpop_opt,
            n_strata: cov_res.stages.iter().map(|s| s.n_strata).collect(),
            n_strata_single: cov_res.stages.iter().map(|s| s.n_single).collect(),
            n_strata_certain: cov_res.stages.iter().map(|s| s.n_certain).collect(),
            n_strata_omit: cov_res.n_strata_omit,
            scale_factors: cov_res.stages.iter().map(|s| s.scale_factor).collect(),
            n_psu: cov_res.n_psu,
            n_subpsu: Some(cov_res.n_subpsu),
            df_r: Some(df_r),
            subpop_df_vec: None,
            has_single_missing: cov_res.has_single_missing,
            has_census: cov_res.has_census,
            is_stdized: false,
            is_poststrat: ps_res.is_some(),
            is_calibrated: cal_res.is_some(),
            n_stdstrata: None,
            n_poststrata: ps_res.as_ref().map(|p| p.n_poststrata),
            over_vars: Vec::new(),
            over_n_obs: None,
            over_n_subp: None,
            v_srs: None,
            v_srswr: None,
            v_srssub: None,
            v_srssubwr: None,
            v_msp: None,
            tab_state: None,
            gof_info,
            eff_weights: Some(eff_w_full),
            param_names: cnames,
            coefs: beta,
            vcov: cov_flat,
            eform_label: eform_lbl,
            cmd_title: title.to_string(),
            depvar: dep_name,
            is_over: false,
            over_labels: Vec::new(),
            over_headers: Vec::new(),
            is_ratio: false,
            ratio_legend: Vec::new(),
            is_mean_total_prop: false,
            level,
            is_rep_vce: false,
            rep_vce_label: None,
            rep_mse: false,
            n_reps: None,
        });
        Ok(())
    }

    /// Exact weighted Breslow (default) or stratified Cox PH with Taylor-linearized sandwich SEs.
    fn exec_svy_stcox(
        &mut self,
        design: &SvyDesign,
        main: &str,
        subpop_expr: Option<&str>,
        strata_var: Option<&str>,
        _efron: bool,
        dof_override: Option<f64>,
        noadjust: bool,
        level: f64,
        eform_lbl: Option<String>,
        noheader: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let rhs_tokens = split_names(&varlist_raw);
        if rhs_tokens.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let t_col = ds
            .variable_index("_t")
            .ok_or_else(|| rc_err(119, "data not stset"))?;
        let d_col = ds
            .variable_index("_d")
            .ok_or_else(|| rc_err(119, "data not stset"))?;
        let t0_col = ds.variable_index("_t0");
        let st_col = ds.variable_index("_st");
        let cstrata_col = match strata_var {
            Some(v) => Some(ds.column_index(v)?),
            None => None,
        };
        let n_all = ds.row_count();
        let (mut base_mask, mut subpop_mask, base_w_all) =
            build_svy_sample_masks(self, ds, design, &qualifiers, subpop_expr, None)?;

        let pre_rows: Vec<usize> = (0..n_all)
            .filter(|&r| {
                base_mask[r]
                    && subpop_mask.as_ref().map(|sm| sm[r]).unwrap_or(true)
                    && st_col.map(|c| ds.rows[r][c].as_number().unwrap_or(0.0) != 0.0).unwrap_or(true)
            })
            .collect();
        let (term_names, terms) = expand_rhs_design(ds, &rhs_tokens, &pre_rows)?;
        let p = terms.len();
        for r in 0..n_all {
            if !base_mask[r] {
                continue;
            }
            let st_ok = st_col
                .map(|c| ds.rows[r][c].as_number().unwrap_or(0.0) != 0.0)
                .unwrap_or(true);
            let tv = ds.rows[r][t_col].as_number();
            let t0v = t0_col.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(0.0);
            let dv = ds.rows[r][d_col].as_number();
            let ok = st_ok
                && matches!(tv, Some(t) if t.is_finite() && t > t0v)
                && dv.is_some()
                && cstrata_col.map(|c| !ds.rows[r][c].is_missing()).unwrap_or(true)
                && terms.iter().all(|t| t.eval(&ds.rows[r]).is_some());
            if !ok {
                base_mask[r] = false;
                if let Some(ref mut sm) = subpop_mask {
                    sm[r] = false;
                }
            }
        }
        let sample_rows: Vec<usize> = (0..n_all).filter(|&r| base_mask[r]).collect();
        let n_obs = sample_rows.len();
        if n_obs == 0 {
            return Err(rc_err(2000, "no observations"));
        }
        let base_w: Vec<f64> = sample_rows.iter().map(|&r| base_w_all[r]).collect();
        let (eff_w, ps_res, cal_res) =
            apply_design_adjustments(ds, design, &self.matrices, &sample_rows, &base_w)?;
        let in_sub_opt: Option<Vec<bool>> = subpop_mask
            .as_ref()
            .map(|sm| sample_rows.iter().map(|&r| sm[r]).collect());

        // Group observations by Cox stratum
        let mut cox_strata: HashMap<String, Vec<usize>> = HashMap::new();
        let mut t_v = vec![0.0_f64; n_obs];
        let mut t0_v = vec![0.0_f64; n_obs];
        let mut d_v = vec![false; n_obs];
        let mut x_v = Vec::with_capacity(n_obs);
        for (i, &r) in sample_rows.iter().enumerate() {
            t_v[i] = ds.rows[r][t_col].as_number().unwrap_or(0.0);
            t0_v[i] = t0_col.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(0.0);
            d_v[i] = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
            let mut xr = Vec::with_capacity(p);
            for t in &terms {
                xr.push(t.eval(&ds.rows[r]).unwrap_or(0.0));
            }
            x_v.push(xr);
            let sk = cstrata_col
                .map(|c| cell_key_string(&ds.rows[r][c]))
                .unwrap_or_else(|| "1".to_string());
            cox_strata.entry(sk).or_default().push(i);
        }

        let mut beta = vec![0.0_f64; p];
        let mut h_inv = vec![vec![0.0_f64; p]; p];
        let mut raw_scores: Vec<Vec<f64>> = (0..p).map(|_| vec![0.0_f64; n_obs]).collect();

        for iter in 0..50 {
            let mut grad = vec![0.0_f64; p];
            let mut info = vec![vec![0.0_f64; p]; p];
            for idx_list in cox_strata.values() {
                // Collect unique failure times in this Cox stratum
                let mut ftimes: Vec<f64> = idx_list
                    .iter()
                    .filter(|&&i| d_v[i] && in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true))
                    .map(|&i| t_v[i])
                    .collect();
                ftimes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                ftimes.dedup();
                for ft in ftimes {
                    let mut s0 = 0.0_f64;
                    let mut s1 = vec![0.0_f64; p];
                    let mut s2 = vec![vec![0.0_f64; p]; p];
                    let mut d_w = 0.0_f64;
                    let mut d_x = vec![0.0_f64; p];
                    for &i in idx_list {
                        if in_sub_opt.as_ref().map(|s| !s[i]).unwrap_or(false) {
                            continue;
                        }
                        if t_v[i] >= ft && t0_v[i] < ft {
                            let eta: f64 = x_v[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
                            let w_exp = eff_w[i] * eta.clamp(-30.0, 30.0).exp();
                            s0 += w_exp;
                            for a in 0..p {
                                s1[a] += w_exp * x_v[i][a];
                                for b in a..p {
                                    s2[a][b] += w_exp * x_v[i][a] * x_v[i][b];
                                }
                            }
                            if d_v[i] && (t_v[i] - ft).abs() == 0.0 {
                                d_w += eff_w[i];
                                for a in 0..p {
                                    d_x[a] += eff_w[i] * x_v[i][a];
                                }
                            }
                        }
                    }
                    if s0 <= 0.0 || d_w <= 0.0 {
                        continue;
                    }
                    let mut xbar = vec![0.0_f64; p];
                    for a in 0..p {
                        xbar[a] = s1[a] / s0;
                        grad[a] += d_x[a] - d_w * xbar[a];
                    }
                    for a in 0..p {
                        for b in a..p {
                            info[a][b] += d_w * (s2[a][b] / s0 - xbar[a] * xbar[b]);
                        }
                    }
                }
            }
            for a in 0..p {
                for b in 0..a {
                    info[a][b] = info[b][a];
                }
            }
            h_inv = invert_matrix(&info)
                .map_err(|_| rc_err(430, "stcox Hessian is singular"))?;
            let mut max_step = 0.0_f64;
            for a in 0..p {
                let mut step = 0.0_f64;
                for b in 0..p {
                    step += h_inv[a][b] * grad[b];
                }
                beta[a] += step;
                if step.abs() > max_step {
                    max_step = step.abs();
                }
            }
            if max_step < 1e-10 || iter == 49 {
                break;
            }
        }

        // Compute exact unweighted Breslow score residuals U_i (Lin & Wei 1989)
        for idx_list in cox_strata.values() {
            let mut ftimes: Vec<f64> = idx_list
                .iter()
                .filter(|&&i| d_v[i] && in_sub_opt.as_ref().map(|s| s[i]).unwrap_or(true))
                .map(|&i| t_v[i])
                .collect();
            ftimes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            ftimes.dedup();
            // Precompute s0, xbar, d_w / s0 per failure time
            let mut risk_info: Vec<(f64, f64, Vec<f64>)> = Vec::with_capacity(ftimes.len());
            for &ft in &ftimes {
                let mut s0 = 0.0_f64;
                let mut s1 = vec![0.0_f64; p];
                let mut d_w = 0.0_f64;
                for &i in idx_list {
                    if in_sub_opt.as_ref().map(|s| !s[i]).unwrap_or(false) {
                        continue;
                    }
                    if t_v[i] >= ft && t0_v[i] < ft {
                        let eta: f64 = x_v[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
                        let w_exp = eff_w[i] * eta.clamp(-30.0, 30.0).exp();
                        s0 += w_exp;
                        for a in 0..p {
                            s1[a] += w_exp * x_v[i][a];
                        }
                        if d_v[i] && (t_v[i] - ft).abs() == 0.0 {
                            d_w += eff_w[i];
                        }
                    }
                }
                if s0 > 0.0 && d_w > 0.0 {
                    let xbar: Vec<f64> = s1.iter().map(|&v| v / s0).collect();
                    risk_info.push((ft, d_w / s0, xbar));
                }
            }
            for &i in idx_list {
                if in_sub_opt.as_ref().map(|s| !s[i]).unwrap_or(false) {
                    continue;
                }
                let eta: f64 = x_v[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
                let e_eta = eta.clamp(-30.0, 30.0).exp();
                for (ft, dh, xbar) in &risk_info {
                    if t_v[i] >= *ft && t0_v[i] < *ft {
                        let dm = if d_v[i] && (t_v[i] - *ft).abs() == 0.0 {
                            1.0 - e_eta * (*dh)
                        } else {
                            -e_eta * (*dh)
                        };
                        for a in 0..p {
                            raw_scores[a][i] += (x_v[i][a] - xbar[a]) * dm;
                        }
                    }
                }
            }
        }
        // Bread multiply: raw_z = H^{-1} raw_scores
        let mut raw_z: Vec<Vec<f64>> = (0..p).map(|_| vec![0.0_f64; n_obs]).collect();
        for i in 0..n_obs {
            for a in 0..p {
                let mut s = 0.0_f64;
                for b in 0..p {
                    s += h_inv[a][b] * raw_scores[b][i];
                }
                raw_z[a][i] = s;
            }
        }
        let wscores: Vec<Option<Vec<f64>>> = (0..p)
            .map(|a| {
                Some(adj_weighted_score(
                    &raw_z[a],
                    &base_w,
                    &eff_w,
                    ps_res.as_ref(),
                    cal_res.as_ref(),
                ))
            })
            .collect();
        let stage_cols = StageColumns::extract(ds, design, &sample_rows, false)?;
        let cov_res = compute_multistage_cov(
            &wscores,
            &stage_cols,
            in_sub_opt.as_deref(),
            &design.effective_singleunit(),
        );
        let mut cov_flat = cov_res.cov;
        symmetrize_flat(&mut cov_flat, p);

        let df_r = dof_override.unwrap_or(cov_res.df_r as f64);
        let f_idx: Vec<usize> = (0..p).collect();
        let f_opt = wald_f_stat(&beta, &cov_flat, &f_idx, df_r, !noadjust)
            .map(|(f, d1, d2, pv)| (d1, d2, f, pv));
        let ses: Vec<f64> = (0..p)
            .map(|j| {
                let v = cov_flat[j * p + j];
                if v >= 0.0 && v.is_finite() { v.sqrt() } else { f64::NAN }
            })
            .collect();
        let n_pop: f64 = eff_w.iter().sum();
        let n_sub_opt = in_sub_opt.as_ref().map(|s| s.iter().filter(|&&b| b).count());
        let n_subpop_opt = in_sub_opt.as_ref().map(|s| {
            eff_w.iter().zip(s.iter()).filter_map(|(&w, &b)| if b { Some(w) } else { None }).sum()
        });
        let eform = eform_lbl.is_some();
        if !quiet {
            if !noheader {
                print_svy_header(
                    "Survey: Cox regression",
                    cov_res.stages[0].n_strata,
                    cov_res.n_psu,
                    n_obs,
                    n_pop,
                    Some(df_r),
                    n_sub_opt.zip(n_subpop_opt),
                    ps_res.as_ref().map(|p| p.n_poststrata),
                    None,
                    f_opt,
                    None,
                    cov_res.n_strata_omit,
                    cov_res.has_census,
                );
                if let Some(ref cal) = cal_res {
                    emit_svy_line(&format!("     Calibration: {}", cal.method));
                }
            }
            print_svy_coef_table(
                "_t",
                &term_names,
                &beta,
                &ses,
                Some(df_r),
                None,
                level,
                eform_lbl.as_deref().unwrap_or("Coefficient"),
                "Linearized",
                eform,
                false,
                &[],
                &[],
                false,
                &[],
                cov_res.has_single_missing,
            );
        }

        let ceqs = vec![String::new(); p];
        let r_table = build_svy_table_matrix(&term_names, &beta, &ses, Some(df_r), None, level, eform);
        self.r_matrices.insert("table".to_string(), r_table);

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("stcox".to_string()));
        e_map.insert("cmd2".to_string(), Cell::String("stcox".to_string()));
        e_map.insert("depvar".to_string(), Cell::String("_t".to_string()));
        e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
        e_map.insert("vce".to_string(), Cell::String("linearized".to_string()));
        e_map.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        e_map.insert("N_pop".to_string(), Cell::Number(n_pop));
        e_map.insert("N_strata".to_string(), Cell::Number(cov_res.stages[0].n_strata as f64));
        e_map.insert("N_psu".to_string(), Cell::Number(cov_res.n_psu as f64));
        e_map.insert("df_r".to_string(), Cell::Number(df_r));
        e_map.insert("df_m".to_string(), Cell::Number(p as f64));
        if let Some((d1, _, fv, pv)) = f_opt {
            e_map.insert("F".to_string(), Cell::Number(fv));
            e_map.insert("df_m".to_string(), Cell::Number(d1));
            e_map.insert("p".to_string(), Cell::Number(pv));
        }

        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), row_mat(beta.clone(), &term_names, &ceqs, "y1"));
        e_mats.insert(
            "V".to_string(),
            StataMatrix {
                rows: p,
                cols: p,
                data: cov_flat.clone(),
                row_names: term_names.clone(),
                row_eqs: ceqs.clone(),
                col_names: term_names.clone(),
                col_eqs: ceqs.clone(),
            },
        );
        let mut reg = make_synthetic_svy_reg(
            ModelKind::Stcox,
            "_t",
            &term_names,
            &beta,
            &cov_flat,
            &base_mask,
            n_obs,
            Some(df_r),
        );
        reg.terms = terms;
        reg.noconstant = true;

        let mut eff_w_full = vec![0.0_f64; n_all];
        for (i, &r) in sample_rows.iter().enumerate() {
            eff_w_full[r] = eff_w[i];
        }
        self.e_results = e_map;
        self.e_matrices = e_mats;
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for j in 0..p {
            bmap.insert(term_names[j].clone(), beta[j]);
            semap.insert(term_names[j].clone(), ses[j]);
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(base_mask.clone());
        self.last_regression = Some(reg);
        self.last_svy = Some(SvyEstState {
            design: design.clone(),
            sample_mask: base_mask,
            subpop_mask,
            n_obs,
            n_sub: n_sub_opt,
            n_pop,
            n_subpop: n_subpop_opt,
            n_strata: cov_res.stages.iter().map(|s| s.n_strata).collect(),
            n_strata_single: cov_res.stages.iter().map(|s| s.n_single).collect(),
            n_strata_certain: cov_res.stages.iter().map(|s| s.n_certain).collect(),
            n_strata_omit: cov_res.n_strata_omit,
            scale_factors: cov_res.stages.iter().map(|s| s.scale_factor).collect(),
            n_psu: cov_res.n_psu,
            n_subpsu: Some(cov_res.n_subpsu),
            df_r: Some(df_r),
            subpop_df_vec: None,
            has_single_missing: cov_res.has_single_missing,
            has_census: cov_res.has_census,
            is_stdized: false,
            is_poststrat: ps_res.is_some(),
            is_calibrated: cal_res.is_some(),
            n_stdstrata: None,
            n_poststrata: ps_res.as_ref().map(|p| p.n_poststrata),
            over_vars: Vec::new(),
            over_n_obs: None,
            over_n_subp: None,
            v_srs: None,
            v_srswr: None,
            v_srssub: None,
            v_srssubwr: None,
            v_msp: None,
            tab_state: None,
            gof_info: None,
            eff_weights: Some(eff_w_full),
            param_names: term_names,
            coefs: beta,
            vcov: cov_flat,
            eform_label: eform_lbl,
            cmd_title: "Survey: Cox regression".to_string(),
            depvar: "_t".to_string(),
            is_over: false,
            over_labels: Vec::new(),
            over_headers: Vec::new(),
            is_ratio: false,
            ratio_legend: Vec::new(),
            is_mean_total_prop: false,
            level,
            is_rep_vce: false,
            rep_vce_label: None,
            rep_mse: false,
            n_reps: None,
        });
        Ok(())
    }

    // =========================================================================
    // 9. Replication Engine: BRR, Jackknife, Bootstrap, SDR
    // =========================================================================
    fn exec_svy_rep(
        &mut self,
        method: RepMethod,
        design: &SvyDesign,
        exp_list_str: &str,
        opts_str: &str,
        after_colon: &str,
        is_svy_prefix: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let mut mse = design.mse;
        let mut fay = design.fay.unwrap_or(0.0);
        let mut bsn = design.bsn.unwrap_or(1);
        let mut sdr_fpc = design.sdrfpc.unwrap_or(0.0);
        let mut dof_override = design.dof;
        let mut level = self.level;
        let mut subpop_expr: Option<String> = None;
        let mut hadamard_name: Option<String> = None;
        let mut rw_override: Option<String> = None;
        let mut title_opt: Option<String> = None;
        let mut saving_opt: Option<(String, bool)> = None;
        let mut keep_opt = false;
        let mut reject_expr: Option<String> = None;
        let mut nodots = false;
        let mut eform_lbl: Option<String> = None;
        let mut noadjust = false;

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if low == "mse" {
                mse = true;
            } else if low == "nomse" {
                mse = false;
            } else if low == "nodots" || low == "noisily" || low == "trace" {
                nodots = true;
            } else if low == "keep" {
                keep_opt = true;
            } else if low == "noadjust" {
                noadjust = true;
            } else if low == "or" {
                eform_lbl = Some("Odds ratio".to_string());
            } else if low == "hr" {
                eform_lbl = Some("Haz. ratio".to_string());
            } else if low == "irr" {
                eform_lbl = Some("IRR".to_string());
            } else if low == "rrr" {
                eform_lbl = Some("RRR".to_string());
            } else if low == "eform" {
                eform_lbl = Some("exp(b)".to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["fay"]) {
                fay = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid fay({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["bsn"]) {
                bsn = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid bsn({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["fpc"]) {
                sdr_fpc = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid fpc({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["dof"]) {
                dof_override = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid dof({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["subpop", "sub"]) {
                subpop_expr = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["hadamard", "h"]) {
                hadamard_name = Some(inner.trim().to_string());
            } else if let Some(inner) =
                parse_paren_option(&opt, &["rw", "brrweight", "sdrweight", "jkrweight", "bsrweight"])
            {
                rw_override = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (fp, sopts) = split_comma(&inner);
                let replace = split_option_tokens(sopts)
                    .iter()
                    .any(|s| s.eq_ignore_ascii_case("replace"));
                saving_opt = Some((strip_quotes(fp.trim()).to_string(), replace));
            } else if let Some(inner) = parse_paren_option(&opt, &["reject"]) {
                reject_expr = Some(inner.trim().to_string());
            } else if low == "verbose"
                || low == "nodrop"
                || low == "eclass"
                || low == "rclass"
                || low == "dofsubpop"
                || low == "nodofsubpop"
                || low == "noheader"
                || low == "nolegend"
                || low == "coef"
                || parse_paren_option(&opt, &["dots", "n", "vce", "cformat", "pformat", "sformat"]).is_some()
            {
                // accepted
            }
        }
        let _ = (nodots, noadjust);

        // Determine replicate weight variables if pre-existing
        let rw_vars: Vec<String> = if let Some(ref raw) = rw_override {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            expand_svy_varlist(ds, raw)?
        } else {
            match method {
                RepMethod::Brr => design.brrweight.clone(),
                RepMethod::Bootstrap => design.bsrweight.clone(),
                RepMethod::Jackknife => design.jkrweight.clone(),
                RepMethod::Sdr => design.sdrweight.clone(),
            }
        };

        let (subcmd, subrest) = split_word(after_colon.trim());
        let sub_low = subcmd.to_ascii_lowercase();
        let is_fast_desc = exp_list_str.is_empty()
            && !rw_vars.is_empty()
            && !keep_opt
            && saving_opt.is_none()
            && matches!(
                sub_low.as_str(),
                "mean" | "mea" | "total" | "tot" | "tota" | "proportion" | "prop" | "ratio" | "rat"
            );

        // Fast native path for large datasets (e.g. ss07ptx.dta 230k x 80 SDR, nmihs_bs.dta 10k x 1000 BS)
        if is_fast_desc {
            return self.exec_svy_rep_fast_desc(
                method,
                design,
                &rw_vars,
                &sub_low,
                subrest,
                subpop_expr.as_deref(),
                mse,
                fay,
                bsn,
                sdr_fpc,
                dof_override,
                level,
                title_opt,
                quiet,
            );
        }

        // General path: run command once for observed vector, then across all replicates
        let parsed_exps: Vec<(String, String)> =
            if exp_list_str.is_empty() || exp_list_str.trim() == "_b" {
                Vec::new()
            } else {
                parse_rep_exp_list(exp_list_str)?
            };

        let ds_snap = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_all = ds_snap.row_count();
        let base_w_col = design
            .pweight
            .as_deref()
            .and_then(|wn| ds_snap.column_index(wn).ok());
        let mut base_w = vec![1.0_f64; n_all];
        if let Some(wc) = base_w_col {
            for r in 0..n_all {
                base_w[r] = ds_snap.rows[r][wc].as_number().unwrap_or(0.0);
            }
        }

        // Build replicate weight columns lazily or as compact Vec<Vec<f64>>
        let (rep_weights, jk_info, n_strata_est): (Vec<Vec<f64>>, Vec<JkRepInfo>, usize) =
            if !rw_vars.is_empty() {
                let cols = extract_rep_weight_cols(ds_snap, &rw_vars)?;
                let mut rws = Vec::with_capacity(cols.len());
                for &c in &cols {
                    let v: Vec<f64> = (0..n_all)
                        .map(|r| ds_snap.rows[r][c].as_number().unwrap_or(0.0))
                        .collect();
                    rws.push(v);
                }
                let jki = if method == RepMethod::Jackknife {
                    resolve_jkr_meta(&rw_vars, &design.jkr_meta)
                } else {
                    Vec::new()
                };
                let n_st = if method == RepMethod::Jackknife {
                    let mut hs = HashSet::new();
                    for j in &jki {
                        hs.insert(j.stratum_key.as_str());
                    }
                    hs.len()
                } else {
                    design
                        .strata
                        .as_deref()
                        .and_then(|sn| ds_snap.column_index(sn).ok())
                        .map(|sc| {
                            let mut hs = HashSet::new();
                            for r in 0..n_all {
                                if !ds_snap.rows[r][sc].is_missing() {
                                    hs.insert(cell_key_string(&ds_snap.rows[r][sc]));
                                }
                            }
                            hs.len()
                        })
                        .unwrap_or(1)
                };
                (rws, jki, n_st)
            } else if method == RepMethod::Brr {
                // Hadamard matrix BRR
                let hname = hadamard_name
                    .as_deref()
                    .ok_or_else(|| rc_err(198, "brr requires brrweight() or hadamard()"))?;
                let hmat = self
                    .matrices
                    .get(hname)
                    .ok_or_else(|| rc_err(111, format!("matrix {hname} not found")))?
                    .clone();
                let sc = design
                    .strata
                    .as_deref()
                    .map(|s| ds_snap.column_index(s))
                    .transpose()?;
                let pc = design
                    .psu
                    .as_deref()
                    .map(|s| ds_snap.column_index(s))
                    .transpose()?;
                type PsuEntry = (Cell, Vec<usize>);
                type StratumEntry = (Cell, Vec<PsuEntry>);
                let mut strata_psus: Vec<StratumEntry> = Vec::new();
                {
                    let mut s_map: HashMap<String, (Cell, HashMap<String, PsuEntry>)> =
                        HashMap::new();
                    for r in 0..n_all {
                        let s_cell = sc
                            .map(|c| ds_snap.rows[r][c].clone())
                            .unwrap_or(Cell::Number(1.0));
                        let sk = cell_key_string(&s_cell);
                        let p_cell = pc
                            .map(|c| ds_snap.rows[r][c].clone())
                            .unwrap_or(Cell::Number(r as f64));
                        let pk = cell_key_string(&p_cell);
                        let s_ent = s_map
                            .entry(sk)
                            .or_insert_with(|| (s_cell, HashMap::new()));
                        let p_ent = s_ent
                            .1
                            .entry(pk)
                            .or_insert_with(|| (p_cell, Vec::new()));
                        p_ent.1.push(r);
                    }
                    let mut s_list: Vec<_> = s_map.into_values().collect();
                    s_list.sort_by(|a, b| crate::dataset::compare_cells(&a.0, &b.0));
                    for (s_cell, pm) in s_list {
                        let mut p_list: Vec<_> = pm.into_values().collect();
                        p_list.sort_by(|a, b| crate::dataset::compare_cells(&a.0, &b.0));
                        strata_psus.push((s_cell, p_list));
                    }
                }
                let n_strata = strata_psus.len();
                let n_reps = validate_hadamard(&hmat, n_strata)?;
                let mut rws = Vec::with_capacity(n_reps);
                for ri in 0..n_reps {
                    let mut w = base_w.clone();
                    for (hi, (_, psu_list)) in strata_psus.iter().enumerate() {
                        let sign = hmat.data[ri * hmat.cols + hi];
                        let mult_a = if sign > 0.0 { 2.0 - fay } else { fay };
                        let mult_b = if sign > 0.0 { fay } else { 2.0 - fay };
                        if let Some((_, rows_a)) = psu_list.first() {
                            for &r in rows_a {
                                w[r] *= mult_a;
                            }
                        }
                        if let Some((_, rows_b)) = psu_list.get(1) {
                            for &r in rows_b {
                                w[r] *= mult_b;
                            }
                        }
                    }
                    rws.push(w);
                }
                (rws, Vec::new(), n_strata)
            } else if method == RepMethod::Jackknife {
                // Automatic leave-one-PSU-out jackknife
                let sc = design
                    .strata
                    .as_deref()
                    .map(|s| ds_snap.column_index(s))
                    .transpose()?;
                let pc = design
                    .psu
                    .as_deref()
                    .filter(|s| *s != "_n")
                    .map(|s| ds_snap.column_index(s))
                    .transpose()?;
                let fc = design
                    .fpc
                    .as_deref()
                    .map(|s| ds_snap.column_index(s))
                    .transpose()?;
                type JkStratumMap = BTreeMap<String, (Option<f64>, BTreeMap<String, Vec<usize>>)>;
                let mut strata_psus: JkStratumMap = BTreeMap::new();
                for r in 0..n_all {
                    let sk = sc
                        .map(|c| cell_key_string(&ds_snap.rows[r][c]))
                        .unwrap_or_else(|| "1".to_string());
                    let pk = pc
                        .map(|c| cell_key_string(&ds_snap.rows[r][c]))
                        .unwrap_or_else(|| r.to_string());
                    let fv = fc.and_then(|c| ds_snap.rows[r][c].as_number());
                    let entry = strata_psus
                        .entry(sk)
                        .or_insert_with(|| (fv, BTreeMap::new()));
                    entry.1.entry(pk).or_default().push(r);
                }
                let n_strata = strata_psus.len();
                let mut rws = Vec::new();
                let mut jki = Vec::new();
                for (sk, (fpc_raw, psu_map)) in &strata_psus {
                    let nh = psu_map.len();
                    if nh < 2 {
                        continue;
                    }
                    let fh = fpc_rate(*fpc_raw, nh);
                    let mult = ((nh - 1) as f64) / (nh as f64);
                    let scale_up = (nh as f64) / ((nh - 1) as f64);
                    for omit_pk in psu_map.keys() {
                        let mut w = base_w.clone();
                        for (pk, rows) in psu_map {
                            if pk == omit_pk {
                                for &r in rows {
                                    w[r] = 0.0;
                                }
                            } else {
                                for &r in rows {
                                    w[r] *= scale_up;
                                }
                            }
                        }
                        rws.push(w);
                        jki.push(JkRepInfo {
                            stratum_key: sk.clone(),
                            fpc: fh,
                            multiplier: mult,
                        });
                    }
                }
                (rws, jki, n_strata)
            } else {
                return Err(rc_err(
                    198,
                    format!("{} requires replicate weights to be svyset", method.as_str()),
                ));
            };

        let temp_w = "__dodo_repw";
        // Build inner command with [pw=__dodo_repw] injected before `,` or end
        let inject_weight = |cmd: &str| -> String {
            let (m, o) = split_comma(cmd);
            let w_tag = format!("[pw={temp_w}]");
            if o.trim().is_empty() {
                format!("{} {w_tag}", m.trim())
            } else {
                format!("{} {w_tag}, {}", m.trim(), o.trim())
            }
        };
        let weighted_cmd = inject_weight(after_colon);

        // Full-sample run
        {
            let ds_mut = self.dataset.as_mut().unwrap();
            let _ = ds_mut.drop_variable(temp_w);
            let cells: Vec<Cell> = base_w
                .iter()
                .map(|&v| if v > 0.0 && v.is_finite() { Cell::Number(v) } else { Cell::Missing })
                .collect();
            ds_mut.add_variable(temp_w.to_string(), VariableType::Double, cells)?;
        }
        let full_res = self.exec_command_line(&weighted_cmd, true);
        if full_res.is_err() {
            if let Some(ds_mut) = self.dataset.as_mut() {
                let _ = ds_mut.drop_variable(temp_w);
            }
            full_res?;
        }
        let (param_names, observed, n_obs_full, e_sample_full) = if parsed_exps.is_empty() {
            let b = self
                .e_matrices
                .get("b")
                .cloned()
                .ok_or_else(|| rc_err(301, "command did not return e(b)"))?;
            let names: Vec<String> = (0..b.cols)
                .map(|j| {
                    let eq = b.col_eqs.get(j).map(String::as_str).unwrap_or("");
                    let cn = b.col_names.get(j).map(String::as_str).unwrap_or("");
                    if eq.is_empty() { cn.to_string() } else { format!("{eq}:{cn}") }
                })
                .collect();
            let n_o = self
                .e_results
                .get("N")
                .and_then(Cell::as_number)
                .unwrap_or(n_all as f64) as usize;
            let es = self.e_sample.clone().unwrap_or_else(|| vec![true; n_all]);
            (names, b.data, n_o, es)
        } else {
            let mut names = Vec::with_capacity(parsed_exps.len());
            let mut vals = Vec::with_capacity(parsed_exps.len());
            for (nm, ex) in &parsed_exps {
                names.push(nm.clone());
                let v = self.eval_scalar_expr_val(ex)?;
                vals.push(v);
            }
            let n_o = self
                .e_results
                .get("N")
                .or_else(|| self.r_results.get("N"))
                .and_then(Cell::as_number)
                .unwrap_or(n_all as f64) as usize;
            (names, vals, n_o, vec![true; n_all])
        };
        let k = observed.len();
        let n_pop: f64 = base_w.iter().filter(|v| v.is_finite() && **v > 0.0).sum();

        // Execute across all replicates
        let mut valid_reps: Vec<Vec<f64>> = Vec::with_capacity(rep_weights.len());
        let mut valid_jk: Vec<JkRepInfo> = Vec::with_capacity(rep_weights.len());
        let mut n_misreps = 0usize;
        let tw_col = self.dataset.as_ref().unwrap().column_index(temp_w)?;
        for (ri, rw) in rep_weights.iter().enumerate() {
            {
                let ds_mut = self.dataset.as_mut().unwrap();
                for r in 0..n_all {
                    let v = rw[r];
                    ds_mut.rows[r][tw_col] = if v > 0.0 && v.is_finite() {
                        Cell::Number(v)
                    } else {
                        Cell::Missing
                    };
                }
            }
            let rres = self.exec_command_line(&weighted_cmd, true);
            if rres.is_err() {
                n_misreps += 1;
                continue;
            }
            if let Some(ref re) = reject_expr {
                if self.eval_scalar_expr_val(re).unwrap_or(0.0) != 0.0 {
                    n_misreps += 1;
                    continue;
                }
            }
            let vec_opt: Option<Vec<f64>> = if parsed_exps.is_empty() {
                self.e_matrices.get("b").map(|b| b.data.clone())
            } else {
                let mut vs = Vec::with_capacity(k);
                let mut ok = true;
                for (_, ex) in &parsed_exps {
                    match self.eval_scalar_expr_val(ex) {
                        Ok(v) if v.is_finite() => vs.push(v),
                        _ => {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok { Some(vs) } else { None }
            };
            match vec_opt {
                Some(v) if v.len() == k && v.iter().all(|x| x.is_finite()) => {
                    valid_reps.push(v);
                    if !jk_info.is_empty() {
                        valid_jk.push(jk_info[ri].clone());
                    }
                }
                _ => n_misreps += 1,
            }
        }
        if let Some(ds_mut) = self.dataset.as_mut() {
            let _ = ds_mut.drop_variable(temp_w);
        }

        // Save replicate estimates if `saving()` specified
        if let Some((ref path, replace)) = saving_opt {
            let mut rds = Dataset::empty();
            rds.rows = vec![Vec::new(); valid_reps.len()];
            for (j, nm) in param_names.iter().enumerate() {
                let col_vals: Vec<Cell> = valid_reps.iter().map(|rv| Cell::Number(rv[j])).collect();
                rds.add_variable(nm.clone(), VariableType::Double, col_vals)?;
            }
            let p = self.resolve_path(path)?;
            if p.exists() && !replace {
                return Err(rc_err(602, format!("file {path} already exists")));
            }
            rds.to_dta(&p)?;
        }

        let (mean_vec, vcov_flat) = if method == RepMethod::Jackknife {
            compute_jackknife_vcov(&valid_reps, &valid_jk, &observed, mse)
        } else {
            compute_simple_rep_vcov(method, &valid_reps, &observed, mse, fay, bsn, sdr_fpc)
        };
        let n_reps = valid_reps.len();
        let df_r_opt: Option<f64> = dof_override.or(match method {
            RepMethod::Brr => {
                if n_strata_est > 1 {
                    Some(n_strata_est as f64)
                } else {
                    Some(n_reps.saturating_sub(1).max(1) as f64)
                }
            }
            RepMethod::Jackknife => Some(n_reps.saturating_sub(n_strata_est).max(1) as f64),
            RepMethod::Bootstrap | RepMethod::Sdr => None,
        });

        let ses: Vec<f64> = (0..k)
            .map(|j| {
                let v = vcov_flat[j * k + j];
                if v >= 0.0 && v.is_finite() { v.sqrt() } else { f64::NAN }
            })
            .collect();
        let title = title_opt.unwrap_or_else(|| method.default_title().to_string());
        let vcetype_hdr = method.col_header(mse);
        let eform = eform_lbl.is_some();
        if !quiet {
            print_svy_header(
                &title,
                n_strata_est,
                if method == RepMethod::Jackknife { n_reps } else { 0 },
                n_obs_full,
                n_pop,
                df_r_opt,
                None,
                None,
                None,
                None,
                Some(n_reps),
                0,
                false,
            );
            print_svy_coef_table(
                "",
                &param_names,
                &observed,
                &ses,
                df_r_opt,
                None,
                level,
                eform_lbl.as_deref().unwrap_or("Coefficient"),
                vcetype_hdr,
                eform,
                false,
                &[],
                &[],
                false,
                &[],
                false,
            );
        }

        let mut cnames = Vec::with_capacity(k);
        let mut ceqs = Vec::with_capacity(k);
        for pn in &param_names {
            let (e, n) = split_eq_name(pn);
            ceqs.push(e);
            cnames.push(n);
        }
        let r_table = build_svy_table_matrix(
            &param_names,
            &observed,
            &ses,
            df_r_opt,
            None,
            level,
            eform,
        );
        self.r_matrices.insert("table".to_string(), r_table);

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String(if is_svy_prefix { sub_low.clone() } else { method.as_str().to_string() }));
        e_map.insert("prefix".to_string(), Cell::String(if is_svy_prefix { "svy".to_string() } else { method.as_str().to_string() }));
        e_map.insert("vce".to_string(), Cell::String(method.as_str().to_string()));
        e_map.insert("vcetype".to_string(), Cell::String(vcetype_hdr.to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        e_map.insert("N".to_string(), Cell::Number(n_obs_full as f64));
        e_map.insert("N_pop".to_string(), Cell::Number(n_pop));
        e_map.insert("N_reps".to_string(), Cell::Number(n_reps as f64));
        e_map.insert("N_misreps".to_string(), Cell::Number(n_misreps as f64));
        e_map.insert("N_strata".to_string(), Cell::Number(n_strata_est as f64));
        if mse {
            e_map.insert("mse".to_string(), Cell::String("mse".to_string()));
        }
        if method == RepMethod::Bootstrap && bsn > 1 {
            e_map.insert("bsn".to_string(), Cell::Number(bsn as f64));
        }
        if method == RepMethod::Brr {
            e_map.insert("fay".to_string(), Cell::Number(fay));
        }
        if method == RepMethod::Sdr && sdr_fpc > 0.0 {
            e_map.insert("sdrfpc".to_string(), Cell::Number(sdr_fpc));
        }
        if let Some(df) = df_r_opt {
            e_map.insert("df_r".to_string(), Cell::Number(df));
        }

        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), row_mat(observed.clone(), &cnames, &ceqs, "y1"));
        e_mats.insert(
            "V".to_string(),
            StataMatrix {
                rows: k,
                cols: k,
                data: vcov_flat.clone(),
                row_names: cnames.clone(),
                row_eqs: ceqs.clone(),
                col_names: cnames.clone(),
                col_eqs: ceqs.clone(),
            },
        );
        let rep_b_key = match method {
            RepMethod::Brr => "b_brr",
            RepMethod::Jackknife => "b_jk",
            RepMethod::Bootstrap => "b_bs",
            RepMethod::Sdr => "b_sdr",
        };
        e_mats.insert(rep_b_key.to_string(), row_mat(mean_vec, &cnames, &ceqs, "y1"));

        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for j in 0..k {
            bmap.insert(param_names[j].clone(), observed[j]);
            semap.insert(param_names[j].clone(), ses[j]);
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        if method == RepMethod::Jackknife {
            e_map.insert("N_psu".to_string(), Cell::Number(n_reps as f64));
        }
        self.e_results = e_map;
        self.e_matrices = e_mats;
        self.e_sample = Some(e_sample_full.clone());
        self.last_regression = Some(make_synthetic_svy_reg(
            ModelKind::Ols,
            "",
            &param_names,
            &observed,
            &vcov_flat,
            &e_sample_full,
            n_obs_full,
            df_r_opt,
        ));
        self.last_svy = Some(SvyEstState {
            design: design.clone(),
            sample_mask: e_sample_full,
            subpop_mask: None,
            n_obs: n_obs_full,
            n_sub: None,
            n_pop,
            n_subpop: None,
            n_strata: vec![n_strata_est],
            n_strata_single: vec![0],
            n_strata_certain: vec![0],
            n_strata_omit: 0,
            scale_factors: vec![1.0],
            n_psu: 0,
            n_subpsu: None,
            df_r: df_r_opt,
            subpop_df_vec: None,
            has_single_missing: false,
            has_census: false,
            is_stdized: false,
            is_poststrat: false,
            is_calibrated: false,
            n_stdstrata: None,
            n_poststrata: None,
            over_vars: Vec::new(),
            over_n_obs: None,
            over_n_subp: None,
            v_srs: None,
            v_srswr: None,
            v_srssub: None,
            v_srssubwr: None,
            v_msp: None,
            tab_state: None,
            gof_info: None,
            eff_weights: Some(base_w),
            param_names,
            coefs: observed,
            vcov: vcov_flat,
            eform_label: eform_lbl,
            cmd_title: title,
            depvar: String::new(),
            is_over: false,
            over_labels: Vec::new(),
            over_headers: Vec::new(),
            is_ratio: false,
            ratio_legend: Vec::new(),
            is_mean_total_prop: false,
            level,
            is_rep_vce: true,
            rep_vce_label: Some(vcetype_hdr.to_string()),
            rep_mse: mse,
            n_reps: Some(n_reps),
        });
        Ok(())
    }

    /// Ultra-fast native replication loop for `mean`/`total`/`proportion`/`ratio`
    /// avoiding dataset cloning across hundreds/thousands of replicates.
    fn exec_svy_rep_fast_desc(
        &mut self,
        method: RepMethod,
        design: &SvyDesign,
        rw_vars: &[String],
        sub_low: &str,
        subrest: &str,
        subpop_expr: Option<&str>,
        mse: bool,
        fay: f64,
        bsn: usize,
        sdr_fpc: f64,
        dof_override: Option<f64>,
        level: f64,
        title_opt: Option<String>,
        quiet: bool,
    ) -> Result<(), String> {
        let kind = if sub_low.starts_with("mea") {
            "mean"
        } else if sub_low.starts_with("tot") {
            "total"
        } else if sub_low.starts_with("prop") {
            "proportion"
        } else {
            "ratio"
        };
        let (main, opts) = split_comma(subrest);
        let mut over_spec: Option<String> = None;
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["over"]) {
                over_spec = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let _ = inner;
            }
        }
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_all = ds.row_count();
        let (mut base_mask, mut subpop_mask, base_w_all) =
            build_svy_sample_masks(self, ds, design, &qualifiers, subpop_expr, None)?;
        let rep_cols = extract_rep_weight_cols(ds, rw_vars)?;
        let n_reps = rep_cols.len();

        let (ratio_specs, var_names): (Vec<(String, usize, usize)>, Vec<String>) = if kind == "ratio"
        {
            let specs = split_ratio_specs_local(&varlist_raw)?;
            let mut rs = Vec::new();
            for (idx, sp) in specs.iter().enumerate() {
                let (label, expr) = if let Some((l, r)) = sp.split_once(':') {
                    (l.trim().to_string(), r.trim())
                } else {
                    (format!("_ratio_{}", idx + 1), sp.trim())
                };
                let (num, den) = expr
                    .split_once('/')
                    .ok_or_else(|| rc_err(198, format!("invalid ratio spec: {sp}")))?;
                rs.push((label, ds.column_index(num.trim())?, ds.column_index(den.trim())?));
            }
            (rs, Vec::new())
        } else {
            (Vec::new(), expand_svy_varlist(ds, &varlist_raw)?)
        };

        let mut target_cols = Vec::new();
        if kind == "ratio" {
            for &(_, nc, dc) in &ratio_specs {
                target_cols.push(nc);
                target_cols.push(dc);
            }
        } else {
            for v in &var_names {
                target_cols.push(ds.column_index(v)?);
            }
        }
        let over_vars: Vec<String> = match over_spec {
            Some(ref s) => expand_svy_varlist(ds, s)?,
            None => Vec::new(),
        };
        let over_cols: Vec<usize> = over_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        for r in 0..n_all {
            if !base_mask[r] {
                continue;
            }
            if target_cols.iter().any(|&c| ds.rows[r][c].is_missing())
                || over_cols.iter().any(|&c| ds.rows[r][c].is_missing())
            {
                base_mask[r] = false;
                if let Some(ref mut sm) = subpop_mask {
                    sm[r] = false;
                }
            }
        }

        let sample_rows: Vec<usize> = (0..n_all).filter(|&r| base_mask[r]).collect();
        let n_obs = sample_rows.len();
        if n_obs == 0 {
            return Err(rc_err(2000, "no observations"));
        }
        let in_sub: Vec<bool> = sample_rows
            .iter()
            .map(|&r| subpop_mask.as_ref().map(|sm| sm[r]).unwrap_or(true))
            .collect();
        let base_w: Vec<f64> = sample_rows.iter().map(|&r| base_w_all[r]).collect();
        let n_pop: f64 = base_w.iter().sum();

        // Build groups
        let is_over = !over_cols.is_empty();
        let mut group_order: Vec<String> = Vec::new();
        let mut group_labels: Vec<String> = Vec::new();
        let mut group_map: HashMap<String, usize> = HashMap::new();
        let mut row_group = vec![0usize; n_obs];
        if !is_over {
            group_order.push("__all__".to_string());
            group_labels.push(String::new());
        } else {
            let mut keys = Vec::new();
            for (i, &r) in sample_rows.iter().enumerate() {
                if !in_sub[i] {
                    continue;
                }
                let gk = over_cols
                    .iter()
                    .map(|&c| cell_key_string(&ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f");
                let gl = over_cols
                    .iter()
                    .enumerate()
                    .map(|(oi, &c)| {
                        let raw = cell_key_string(&ds.rows[r][c]);
                        coef_table::lookup_value_label(Some(ds), &over_vars[oi], &raw)
                            .unwrap_or(raw)
                    })
                    .collect::<Vec<_>>()
                    .join("#");
                keys.push((gk, gl));
            }
            keys.sort_by(|a, b| a.0.cmp(&b.0));
            keys.dedup_by(|a, b| a.0 == b.0);
            for (gk, gl) in keys {
                group_map.insert(gk.clone(), group_order.len());
                group_order.push(gk);
                group_labels.push(gl);
            }
            for (i, &r) in sample_rows.iter().enumerate() {
                let gk = over_cols
                    .iter()
                    .map(|&c| cell_key_string(&ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f");
                row_group[i] = group_map.get(&gk).copied().unwrap_or(usize::MAX);
            }
        }
        let n_groups = group_order.len();
        let mut over_headers = Vec::new();
        if is_over {
            for (gi, gl) in group_labels.iter().enumerate() {
                over_headers.push(format!("_subpop_{}: {}", gi + 1, gl));
            }
        }

        // Pre-extract numeric arrays for fast inner loop: (param_name, num_arr, den_arr_opt, group_id)
        let mut param_names = Vec::new();
        let mut p_num: Vec<Vec<f64>> = Vec::new();
        let mut p_den: Vec<Option<Vec<f64>>> = Vec::new();
        let mut p_grp: Vec<usize> = Vec::new();
        let mut ratio_legend = Vec::new();

        if kind == "ratio" {
            for (lbl, nc, dc) in &ratio_specs {
                ratio_legend.push((
                    lbl.clone(),
                    ds.variables[*nc].name.clone(),
                    ds.variables[*dc].name.clone(),
                ));
                let yv: Vec<f64> = sample_rows
                    .iter()
                    .map(|&r| ds.rows[r][*nc].as_number().unwrap_or(0.0))
                    .collect();
                let xv: Vec<f64> = sample_rows
                    .iter()
                    .map(|&r| ds.rows[r][*dc].as_number().unwrap_or(0.0))
                    .collect();
                for g in 0..n_groups {
                    param_names.push(if is_over {
                        format!("{lbl}@{}.{}", g + 1, over_vars[0])
                    } else {
                        lbl.clone()
                    });
                    p_num.push(yv.clone());
                    p_den.push(Some(xv.clone()));
                    p_grp.push(g);
                }
            }
        } else if kind == "proportion" {
            for vn in &var_names {
                let col = ds.column_index(vn)?;
                let mut lvls: Vec<(Cell, String)> = Vec::new();
                for (i, &r) in sample_rows.iter().enumerate() {
                    if !in_sub[i] {
                        continue;
                    }
                    let c = ds.rows[r][col].clone();
                    let k = cell_key_string(&c);
                    if !lvls.iter().any(|(_, kk)| kk == &k) {
                        lvls.push((c, k));
                    }
                }
                lvls.sort_by(|a, b| crate::dataset::compare_cells(&a.0, &b.0));
                for (_, lk) in &lvls {
                    let ind: Vec<f64> = sample_rows
                        .iter()
                        .map(|&r| if &cell_key_string(&ds.rows[r][col]) == lk { 1.0 } else { 0.0 })
                        .collect();
                    for g in 0..n_groups {
                        param_names.push(if is_over {
                            format!("{lk}.{vn}@{}.{}", g + 1, over_vars[0])
                        } else {
                            format!("{lk}.{vn}")
                        });
                        p_num.push(ind.clone());
                        p_den.push(None);
                        p_grp.push(g);
                    }
                }
            }
        } else {
            for vn in &var_names {
                let col = ds.column_index(vn)?;
                let yv: Vec<f64> = sample_rows
                    .iter()
                    .map(|&r| ds.rows[r][col].as_number().unwrap_or(0.0))
                    .collect();
                for g in 0..n_groups {
                    param_names.push(if is_over {
                        format!("c.{vn}@{}.{}", g + 1, over_vars[0])
                    } else {
                        vn.clone()
                    });
                    p_num.push(yv.clone());
                    p_den.push(None);
                    p_grp.push(g);
                }
            }
        }

        let k = param_names.len();
        let is_total = kind == "total";
        let eval_with_w = |w_fn: &dyn Fn(usize) -> f64| -> Vec<f64> {
            let mut num = vec![0.0_f64; k];
            let mut den = vec![0.0_f64; k];
            for i in 0..n_obs {
                if !in_sub[i] {
                    continue;
                }
                let wi = w_fn(i);
                if wi == 0.0 || !wi.is_finite() {
                    continue;
                }
                let rg = row_group[i];
                for j in 0..k {
                    if !is_over || rg == p_grp[j] {
                        num[j] += wi * p_num[j][i];
                        if !is_total {
                            if let Some(ref d) = p_den[j] {
                                den[j] += wi * d[i];
                            } else {
                                den[j] += wi;
                            }
                        }
                    }
                }
            }
            (0..k)
                .map(|j| {
                    if is_total {
                        num[j]
                    } else if den[j] != 0.0 {
                        num[j] / den[j]
                    } else {
                        f64::NAN
                    }
                })
                .collect()
        };

        let observed = eval_with_w(&|i| base_w[i]);
        let mut reps = Vec::with_capacity(n_reps);
        for &rc in &rep_cols {
            let rv = eval_with_w(&|i| ds.rows[sample_rows[i]][rc].as_number().unwrap_or(0.0));
            if rv.iter().all(|v| v.is_finite()) {
                reps.push(rv);
            }
        }

        let (jk_info, n_strata_est) = if method == RepMethod::Jackknife {
            let info = resolve_jkr_meta(rw_vars, &design.jkr_meta);
            let mut hs = HashSet::new();
            for j in &info {
                hs.insert(j.stratum_key.as_str());
            }
            let n_st = hs.len().max(1);
            (info, n_st)
        } else {
            let n_st = design
                .strata
                .as_deref()
                .and_then(|sn| ds.column_index(sn).ok())
                .map(|sc| {
                    let mut hs = HashSet::new();
                    for &r in &sample_rows {
                        if !ds.rows[r][sc].is_missing() {
                            hs.insert(cell_key_string(&ds.rows[r][sc]));
                        }
                    }
                    hs.len()
                })
                .unwrap_or(1);
            (Vec::new(), n_st)
        };

        let (mean_vec, vcov_flat) = if method == RepMethod::Jackknife {
            compute_jackknife_vcov(&reps, &jk_info, &observed, mse)
        } else {
            compute_simple_rep_vcov(method, &reps, &observed, mse, fay, bsn, sdr_fpc)
        };
        let n_valid = reps.len();
        let df_r_opt = dof_override.or(match method {
            RepMethod::Brr => {
                if n_strata_est > 1 {
                    Some(n_strata_est as f64)
                } else {
                    Some(n_valid.saturating_sub(1).max(1) as f64)
                }
            }
            RepMethod::Jackknife => Some(n_valid.saturating_sub(n_strata_est).max(1) as f64),
            RepMethod::Bootstrap | RepMethod::Sdr => None,
        });
        let ses: Vec<f64> = (0..k)
            .map(|j| {
                let v = vcov_flat[j * k + j];
                if v >= 0.0 && v.is_finite() { v.sqrt() } else { f64::NAN }
            })
            .collect();
        let vcetype_hdr = method.col_header(mse);
        let title = title_opt.unwrap_or_else(|| format!("Survey: {} estimation", kind));
        let col_hdr = match kind {
            "mean" => "Mean",
            "total" => "Total",
            "proportion" => "Proportion",
            _ => "Ratio",
        };
        let n_sub_opt = subpop_mask.as_ref().map(|_| in_sub.iter().filter(|&&b| b).count());
        let n_subpop_opt = subpop_mask.as_ref().map(|_| {
            base_w.iter().zip(in_sub.iter()).filter_map(|(&w, &b)| if b { Some(w) } else { None }).sum()
        });
        if !quiet {
            print_svy_header(
                &title,
                n_strata_est,
                0,
                n_obs,
                n_pop,
                df_r_opt,
                n_sub_opt.zip(n_subpop_opt),
                None,
                None,
                None,
                Some(n_valid),
                0,
                false,
            );
            print_svy_coef_table(
                "",
                &param_names,
                &observed,
                &ses,
                df_r_opt,
                None,
                level,
                col_hdr,
                vcetype_hdr,
                false,
                is_over,
                &group_labels,
                &over_headers,
                kind == "ratio",
                &ratio_legend,
                false,
            );
        }
        let mut cnames = Vec::with_capacity(k);
        let mut ceqs = Vec::with_capacity(k);
        for pn in &param_names {
            let (e, n) = split_eq_name(pn);
            ceqs.push(e);
            cnames.push(n);
        }
        let r_table = build_svy_table_matrix(&param_names, &observed, &ses, df_r_opt, None, level, false);
        self.r_matrices.insert("table".to_string(), r_table);
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String(kind.to_string()));
        e_map.insert("prefix".to_string(), Cell::String("svy".to_string()));
        e_map.insert("vce".to_string(), Cell::String(method.as_str().to_string()));
        e_map.insert("vcetype".to_string(), Cell::String(vcetype_hdr.to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String("svy_estat".to_string()));
        e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        e_map.insert("N_pop".to_string(), Cell::Number(n_pop));
        e_map.insert("N_reps".to_string(), Cell::Number(n_valid as f64));
        e_map.insert("N_strata".to_string(), Cell::Number(n_strata_est as f64));
        if mse {
            e_map.insert("mse".to_string(), Cell::String("mse".to_string()));
        }
        if method == RepMethod::Bootstrap && bsn > 1 {
            e_map.insert("bsn".to_string(), Cell::Number(bsn as f64));
        }
        if method == RepMethod::Brr {
            e_map.insert("fay".to_string(), Cell::Number(fay));
        }
        if method == RepMethod::Sdr && sdr_fpc > 0.0 {
            e_map.insert("sdrfpc".to_string(), Cell::Number(sdr_fpc));
        }
        if let Some(df) = df_r_opt {
            e_map.insert("df_r".to_string(), Cell::Number(df));
        }
        let mut e_mats = HashMap::new();
        e_mats.insert("b".to_string(), row_mat(observed.clone(), &cnames, &ceqs, "y1"));
        e_mats.insert(
            "V".to_string(),
            StataMatrix {
                rows: k,
                cols: k,
                data: vcov_flat.clone(),
                row_names: cnames.clone(),
                row_eqs: ceqs.clone(),
                col_names: cnames.clone(),
                col_eqs: ceqs.clone(),
            },
        );
        let rep_b_key = match method {
            RepMethod::Brr => "b_brr",
            RepMethod::Jackknife => "b_jk",
            RepMethod::Bootstrap => "b_bs",
            RepMethod::Sdr => "b_sdr",
        };
        e_mats.insert(rep_b_key.to_string(), row_mat(mean_vec, &cnames, &ceqs, "y1"));
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for j in 0..k {
            bmap.insert(param_names[j].clone(), observed[j]);
            semap.insert(param_names[j].clone(), ses[j]);
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        if method == RepMethod::Jackknife {
            e_map.insert("N_psu".to_string(), Cell::Number(n_valid as f64));
        }
        self.e_results = e_map;
        self.e_matrices = e_mats;
        self.e_sample = Some(base_mask.clone());
        self.last_regression = Some(make_synthetic_svy_reg(
            ModelKind::Ols,
            "",
            &param_names,
            &observed,
            &vcov_flat,
            &base_mask,
            n_obs,
            df_r_opt,
        ));
        self.last_svy = Some(SvyEstState {
            design: design.clone(),
            sample_mask: base_mask,
            subpop_mask,
            n_obs,
            n_sub: n_sub_opt,
            n_pop,
            n_subpop: n_subpop_opt,
            n_strata: vec![n_strata_est],
            n_strata_single: vec![0],
            n_strata_certain: vec![0],
            n_strata_omit: 0,
            scale_factors: vec![1.0],
            n_psu: 0,
            n_subpsu: None,
            df_r: df_r_opt,
            subpop_df_vec: None,
            has_single_missing: false,
            has_census: false,
            is_stdized: false,
            is_poststrat: false,
            is_calibrated: false,
            n_stdstrata: None,
            n_poststrata: None,
            over_vars,
            over_n_obs: None,
            over_n_subp: None,
            v_srs: None,
            v_srswr: None,
            v_srssub: None,
            v_srssubwr: None,
            v_msp: None,
            tab_state: None,
            gof_info: None,
            eff_weights: None,
            param_names,
            coefs: observed,
            vcov: vcov_flat,
            eform_label: None,
            cmd_title: title,
            depvar: String::new(),
            is_over,
            over_labels: group_labels,
            over_headers,
            is_ratio: kind == "ratio",
            ratio_legend,
            is_mean_total_prop: true,
            level,
            is_rep_vce: true,
            rep_vce_label: Some(vcetype_hdr.to_string()),
            rep_mse: mse,
            n_reps: Some(n_valid),
        });
        Ok(())
    }

    // =========================================================================
    // 10. Survey estat dispatcher: svyset|effects|lceffects|size|sd|strata|cv|gof
    // =========================================================================
    pub(super) fn exec_svy_estat(
        &mut self,
        sub: &str,
        after: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let low = sub.to_ascii_lowercase();
        let is_svy_est = matches!(
            self.e_results.get("prefix"),
            Some(Cell::String(p)) if p == "svy"
        ) && self.last_svy.is_some();
        if !is_svy_est {
            return Ok(false);
        }
        let state = self.last_svy.clone().unwrap();
        let (main, opts) = split_comma(after);
        let out = match low.as_str() {
            "svyset" | "svys" | "svyse" => compute_estat_svyset(&state),
            "effects" | "eff" | "effe" | "effec" | "effect" => {
                let mut wd = false;
                let mut wdt = false;
                let mut wm = false;
                let mut wmt = false;
                let mut sub = false;
                for tok in split_option_tokens(opts) {
                    match tok.to_ascii_lowercase().as_str() {
                        "deff" => wd = true,
                        "deft" => wdt = true,
                        "meff" => wm = true,
                        "meft" => wmt = true,
                        "srssubpop" | "srssub" => sub = true,
                        _ => return Err(rc_err(198, format!("option {tok} not allowed"))),
                    }
                }
                compute_estat_effects(&state, wd, wdt, wm, wmt, sub)?
            }
            "lceffects" | "lceff" => {
                let mut wd = false;
                let mut wdt = false;
                let mut wm = false;
                let mut wmt = false;
                let mut sub = false;
                for tok in split_option_tokens(opts) {
                    match tok.to_ascii_lowercase().as_str() {
                        "deff" => wd = true,
                        "deft" => wdt = true,
                        "meff" => wm = true,
                        "meft" => wmt = true,
                        "srssubpop" | "srssub" => sub = true,
                        _ => return Err(rc_err(198, format!("option {tok} not allowed"))),
                    }
                }
                let (c, c0) = parse_svy_linear_combination(main.trim(), &state.param_names)?;
                compute_estat_lceffects(&state, main.trim(), &c, c0, wd, wdt, wm, wmt, sub)?
            }
            "size" | "siz" => {
                let mut wo = false;
                let mut ws = false;
                for tok in split_option_tokens(opts) {
                    match tok.to_ascii_lowercase().as_str() {
                        "obs" => wo = true,
                        "size" => ws = true,
                        _ => return Err(rc_err(198, format!("option {tok} not allowed"))),
                    }
                }
                compute_estat_size(&state, wo, ws)?
            }
            "sd" => {
                let mut wv = false;
                let mut sub = false;
                for tok in split_option_tokens(opts) {
                    match tok.to_ascii_lowercase().as_str() {
                        "variance" | "var" => wv = true,
                        "srssubpop" | "srssub" => sub = true,
                        _ => return Err(rc_err(198, format!("option {tok} not allowed"))),
                    }
                }
                compute_estat_sd(&state, wv, sub)?
            }
            "strata" | "strat" => compute_estat_strata(&state),
            "cv" => {
                let noleg = split_option_tokens(opts)
                    .iter()
                    .any(|t| t.eq_ignore_ascii_case("nolegend"));
                compute_estat_cv(&state, noleg)?
            }
            "gof" => {
                let gof = state.gof_info.as_ref().ok_or_else(|| {
                    rc_err(
                        321,
                        "estat gof is only valid after svy: logit, svy: logistic, or svy: probit",
                    )
                })?;
                let mut grp = 10usize;
                let mut use_total = false;
                for tok in split_option_tokens(opts) {
                    let tl = tok.to_ascii_lowercase();
                    if tl == "total" || tl == "tot" {
                        use_total = true;
                    } else if tl == "all" {
                        // accepted
                    } else if let Some(inner) = parse_paren_option(&tok, &["group", "g"]) {
                        grp = inner
                            .trim()
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid group({inner})")))?;
                    } else {
                        return Err(rc_err(198, format!("option {tok} not allowed")));
                    }
                }
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                compute_estat_gof(&state, gof, ds, grp, use_total)?
            }
            _ => return Ok(false),
        };
        if !quiet {
            for l in &out.lines {
                emit_svy_line(l);
            }
        }
        self.r_results = out.r_results;
        self.r_matrices = out.r_matrices;
        Ok(true)
    }

    fn eval_scalar_expr_val(&mut self, expr: &str) -> Result<f64, String> {
        let env = self.scalar_env();
        let val = evaluate(expr, &env)?;
        val.as_number()
            .filter(|v| v.is_finite())
            .ok_or_else(|| rc_err(198, format!("expression did not evaluate to finite number: {expr}")))
    }
}

/// Parse a linear combination expression with Stata survey aliases:
/// `var#level.overvar` <-> `c.var@level.overvar` <-> `[var]level.overvar`.
pub(super) fn parse_svy_linear_combination(
    expr: &str,
    param_names: &[String],
) -> Result<(Vec<f64>, f64), String> {
    if let Ok(pair) = super::parser::parse_linear_combination(expr, param_names) {
        return Ok(pair);
    }
    let alt_hash: Vec<String> = param_names
        .iter()
        .map(|nm| nm.strip_prefix("c.").unwrap_or(nm).replace('@', "#"))
        .collect();
    if let Ok(pair) = super::parser::parse_linear_combination(expr, &alt_hash) {
        return Ok(pair);
    }
    let norm_expr = expr.replace('#', "@");
    let alt_at: Vec<String> = param_names
        .iter()
        .map(|nm| nm.strip_prefix("c.").unwrap_or(nm).to_string())
        .collect();
    if let Ok(pair) = super::parser::parse_linear_combination(&norm_expr, &alt_at) {
        return Ok(pair);
    }
    let alt_bracket: Vec<String> = param_names
        .iter()
        .map(|nm| {
            let s = nm.strip_prefix("c.").unwrap_or(nm);
            if let Some((v, rest)) = s.split_once('@') {
                format!("{v}:{rest}")
            } else {
                s.to_string()
            }
        })
        .collect();
    super::parser::parse_linear_combination(expr, &alt_bracket)
}

/// Split `svy: ratio` specs allowing `(name: y/x)`, `(y/x)`, and `y1/x1 y2/x2`.
fn split_ratio_specs_local(raw: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    let chars: Vec<char> = raw.trim().chars().collect();
    let mut i = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        if chars[i] == '(' {
            i += 1;
            let start = i;
            let mut depth = 1usize;
            while i < chars.len() && depth > 0 {
                match chars[i] {
                    '(' => depth += 1,
                    ')' => depth -= 1,
                    _ => {}
                }
                if depth > 0 {
                    i += 1;
                }
            }
            if depth != 0 {
                return Err(rc_err(198, format!("unmatched '(' in ratio spec: {raw}")));
            }
            let item: String = chars[start..i].iter().collect();
            if !item.trim().is_empty() {
                out.push(item.trim().to_string());
            }
            i += 1;
        } else {
            let start = i;
            while i < chars.len() && !chars[i].is_whitespace() && chars[i] != '(' {
                i += 1;
            }
            let tok: String = chars[start..i].iter().collect();
            if !tok.trim().is_empty() {
                out.push(tok.trim().to_string());
            }
        }
    }
    if out.len() >= 2 && out.len() % 2 == 0 && out.iter().all(|t| !t.contains('/')) {
        let mut paired = Vec::with_capacity(out.len() / 2);
        for pair in out.chunks(2) {
            paired.push(format!("{}/{}", pair[0], pair[1]));
        }
        return Ok(paired);
    }
    Ok(out)
}

/// Parse replication `exp_list`, e.g. `WtoH = (_b[weight]/_b[height]) slope = _b[height]`.
fn parse_rep_exp_list(raw: &str) -> Result<Vec<(String, String)>, String> {
    let mut out = Vec::new();
    let mut toks = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    for ch in raw.chars() {
        match ch {
            '(' => {
                depth += 1;
                cur.push(ch);
            }
            ')' => {
                depth = depth.saturating_sub(1);
                cur.push(ch);
            }
            c if c.is_whitespace() && depth == 0 => {
                if !cur.trim().is_empty() {
                    toks.push(cur.trim().to_string());
                }
                cur.clear();
            }
            _ => cur.push(ch),
        }
    }
    if !cur.trim().is_empty() {
        toks.push(cur.trim().to_string());
    }
    // Re-join `name = expr` triples
    let mut i = 0usize;
    let mut auto_idx = 1usize;
    while i < toks.len() {
        if i + 2 < toks.len() && toks[i + 1] == "=" {
            out.push((toks[i].clone(), toks[i + 2].clone()));
            i += 3;
        } else if let Some((l, r)) = toks[i].split_once('=') {
            if !l.trim().is_empty() && !r.trim().is_empty() {
                out.push((l.trim().to_string(), r.trim().to_string()));
            } else if l.trim().is_empty() {
                return Err(rc_err(198, format!("invalid expression: {}", toks[i])));
            } else if i + 1 < toks.len() {
                out.push((l.trim().to_string(), toks[i + 1].clone()));
                i += 1;
            }
            i += 1;
        } else {
            out.push((format!("_b_{auto_idx}"), toks[i].clone()));
            auto_idx += 1;
            i += 1;
        }
    }
    Ok(out)
}

/// Print a clean Stata 19 survey coefficient table.
fn print_svy_coef_table(
    depvar: &str,
    param_names: &[String],
    ests: &[f64],
    ses: &[f64],
    df_r_opt: Option<f64>,
    subpop_df_vec: Option<&[f64]>,
    level: f64,
    est_hdr: &str,
    vcetype_hdr: &str,
    eform: bool,
    is_over: bool,
    over_labels: &[String],
    over_headers: &[String],
    show_ratio_legend: bool,
    ratio_legend: &[(String, String, String)],
    has_single_missing: bool,
) {
    let k = ests.len();
    let alpha = 1.0 - level / 100.0;
    let has_sub_df = subpop_df_vec.is_some();
    let show_t_p = !matches!(est_hdr, "Mean" | "Total" | "Proportion" | "Ratio");
    let mut lw = depvar.len().max(13);
    if is_over && !over_labels.is_empty() {
        for ol in over_labels {
            lw = lw.max(ol.len());
        }
    }
    for p in param_names {
        let (eq, nm) = split_eq_name(p);
        lw = lw.max(eq.len());
        if !is_over {
            lw = lw.max(nm.len());
        }
    }
    let lw = lw.min(24);
    let sep = "-".repeat(lw + if has_sub_df { 77 } else { 65 });
    let use_t = df_r_opt.map(|d| d.is_finite() && d > 0.0).unwrap_or(false) || has_sub_df;
    let stat_hdr = if use_t { "t" } else { "z" };
    let p_hdr = if use_t { "P>|t|" } else { "P>|z|" };
    let lvl = fmt_level_str(level);
    emit_svy_line(&sep);
    if has_sub_df {
        if show_t_p {
            emit_svy_line(&format!(
                "{depvar:>lw$} | {:>11} {:>11} {:>10}",
                "", vcetype_hdr, "Subpop. df"
            ));
            emit_svy_line(&format!(
                "{:>lw$} | {est_hdr:>11} {:>11} {:>10} {:>7} {:>8}   [{lvl}% conf. interval]",
                "", "std. err.", "", stat_hdr, p_hdr
            ));
        } else {
            emit_svy_line(&format!(
                "{depvar:>lw$} | {:>11} {:>11} {:>10}",
                "", vcetype_hdr, "Subpop. df"
            ));
            emit_svy_line(&format!(
                "{:>lw$} | {est_hdr:>11} {:>11} {:>10}   [{lvl}% conf. interval]",
                "", "std. err.", ""
            ));
        }
    } else if show_t_p {
        emit_svy_line(&format!("{depvar:>lw$} | {:>11} {:>11}", "", vcetype_hdr));
        emit_svy_line(&format!(
            "{:>lw$} | {est_hdr:>11} {:>11} {:>7} {:>8}   [{lvl}% conf. interval]",
            "", "std. err.", stat_hdr, p_hdr
        ));
    } else {
        emit_svy_line(&format!("{depvar:>lw$} | {:>11} {:>11}", "", vcetype_hdr));
        emit_svy_line(&format!(
            "{:>lw$} | {est_hdr:>11} {:>11}   [{lvl}% conf. interval]",
            "", "std. err."
        ));
    }
    emit_svy_line(&sep);
    let mut last_eq = String::new();
    let mut last_over_grp = String::new();
    let n_over_g = over_labels.len();
    for j in 0..k {
        let (eq, nm) = split_eq_name(&param_names[j]);
        if !eq.is_empty() && eq != last_eq {
            emit_svy_line(&format!("{eq:>lw$} |"));
            last_eq = eq;
        }
        let disp_name = if is_over && n_over_g > 0 {
            let (grp_hdr, sub_lbl) = if let Some((left, right)) = nm.split_once('@') {
                let gvar = left.strip_prefix("c.").unwrap_or(left).to_string();
                let lvl_idx = right
                    .split_once('.')
                    .and_then(|(n, _)| n.parse::<usize>().ok())
                    .map(|n| n.saturating_sub(1))
                    .unwrap_or(j % n_over_g);
                let sl = over_labels.get(lvl_idx).cloned().unwrap_or_else(|| right.to_string());
                (gvar, sl)
            } else {
                (String::new(), nm.clone())
            };
            if !grp_hdr.is_empty() && grp_hdr != last_over_grp {
                emit_svy_line(&format!("{grp_hdr:>lw$} |"));
                last_over_grp = grp_hdr;
            }
            sub_lbl
        } else {
            nm.clone()
        };
        let _ = over_headers;
        let b = ests[j];
        let se = ses[j];
        let df_j = subpop_df_vec
            .and_then(|v| v.get(j).copied())
            .filter(|v| v.is_finite() && *v > 0.0)
            .or_else(|| df_r_opt.filter(|v| v.is_finite() && *v > 0.0));
        let (crit, stat, pval) = if let Some(df) = df_j {
            let c = t_inv_two_sided(alpha, df);
            let t = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
            let p = if t.is_finite() { t_two_sided_p(t.abs(), df) } else { f64::NAN };
            (c, t, p)
        } else {
            let c = normal_inv_cdf(1.0 - alpha / 2.0);
            let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
            let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
            (c, z, p)
        };
        let (bd, sed, ll, ul) = if eform {
            let eb = b.exp();
            (eb, eb * se, (b - crit * se).exp(), (b + crit * se).exp())
        } else {
            (b, se, b - crit * se, b + crit * se)
        };
        let label = if disp_name.len() > lw { &disp_name[..lw] } else { disp_name.as_str() };
        if has_sub_df {
            let sdf = df_j.map(|d| format!("{d:.1}")).unwrap_or_else(|| ".".to_string());
            if show_t_p {
                emit_svy_line(&format!(
                    "{label:>lw$} | {:>11} {:>11} {:>10} {:>7.2} {:>8.3} {:>10} {:>10}",
                    coef_table::fmt_g(bd, 9),
                    coef_table::fmt_g(sed, 9),
                    sdf,
                    stat,
                    pval,
                    coef_table::fmt_g(ll, 9),
                    coef_table::fmt_g(ul, 9)
                ));
            } else {
                emit_svy_line(&format!(
                    "{label:>lw$} | {:>11} {:>11} {:>10} {:>10} {:>10}",
                    coef_table::fmt_g(bd, 9),
                    coef_table::fmt_g(sed, 9),
                    sdf,
                    coef_table::fmt_g(ll, 9),
                    coef_table::fmt_g(ul, 9)
                ));
            }
        } else if show_t_p {
            emit_svy_line(&format!(
                "{label:>lw$} | {:>11} {:>11} {:>7.2} {:>8.3} {:>10} {:>10}",
                coef_table::fmt_g(bd, 9),
                coef_table::fmt_g(sed, 9),
                stat,
                pval,
                coef_table::fmt_g(ll, 9),
                coef_table::fmt_g(ul, 9)
            ));
        } else {
            emit_svy_line(&format!(
                "{label:>lw$} | {:>11} {:>11} {:>10} {:>10}",
                coef_table::fmt_g(bd, 9),
                coef_table::fmt_g(sed, 9),
                coef_table::fmt_g(ll, 9),
                coef_table::fmt_g(ul, 9)
            ));
        }
    }
    emit_svy_line(&sep);
    if show_ratio_legend && !ratio_legend.is_empty() {
        for (l, n, d) in ratio_legend {
            emit_svy_line(&format!("    {l}: {n}/{d}"));
        }
    }
    if has_single_missing {
        emit_svy_line("Note: Missing standard error because of stratum with single sampling unit.");
    }
}
