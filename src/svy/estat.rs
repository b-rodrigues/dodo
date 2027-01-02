//! Survey postestimation `estat` calculation and formatting helpers:
//! `svyset`, `effects`, `lceffects`, `size`, `sd`, `strata`, `cv`, and
//! `gof` (Archer-Lemeshow goodness-of-fit test for `logit`/`logistic`/`probit`).
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::HashMap;

use crate::dataset::Cell;
use crate::errors::rc_err;
use crate::matrix::StataMatrix;
use crate::regression::{chi2_sf, f_sf, invert_matrix};
use crate::svy::variance::{compute_multistage_cov, StageColumns};
use crate::svy::{format_weight_list_preview, SvyDesign, SvyEstState, SvyGofInfo};
use crate::dataset::Dataset;

/// Build the `r()` scalars and macros returned by `svyset` and `estat svyset`.
pub fn svyset_returns(design: &SvyDesign) -> HashMap<String, Cell> {
    let mut r: HashMap<String, Cell> = HashMap::new();
    let stages = design.n_stages();
    r.insert("stages".to_string(), Cell::Number(stages as f64));
    r.insert(
        "stages_wt".to_string(),
        Cell::Number(design.stages_wt() as f64),
    );
    if let Some(bsn) = design.bsn {
        if bsn > 1 {
            r.insert("bsn".to_string(), Cell::Number(bsn as f64));
        }
    }
    if let Some(fay) = design.fay {
        r.insert("fay".to_string(), Cell::Number(fay));
    }
    if let Some(dof) = design.dof {
        r.insert("dof".to_string(), Cell::Number(dof));
    }
    if let Some(ref wv) = design.pweight {
        if !wv.is_empty() {
            let wt = design.wtype.as_deref().unwrap_or("pweight");
            r.insert("wtype".to_string(), Cell::String(wt.to_string()));
            r.insert("wexp".to_string(), Cell::String(format!("= {wv}")));
            r.insert("wvar".to_string(), Cell::String(wv.clone()));
        }
    }
    if design.stages.is_empty() {
        let su1 = design.psu.as_deref().unwrap_or("_n");
        r.insert("su1".to_string(), Cell::String(su1.to_string()));
        if let Some(ref st) = design.strata {
            r.insert("strata1".to_string(), Cell::String(st.clone()));
        }
        if let Some(ref fpc) = design.fpc {
            r.insert("fpc1".to_string(), Cell::String(fpc.clone()));
        }
    } else {
        for (i, st) in design.stages.iter().enumerate() {
            let idx = i + 1;
            let su = if st.su.is_empty() { "_n" } else { st.su.as_str() };
            r.insert(format!("su{idx}"), Cell::String(su.to_string()));
            if let Some(ref s) = st.strata {
                r.insert(format!("strata{idx}"), Cell::String(s.clone()));
            }
            if let Some(ref f) = st.fpc {
                r.insert(format!("fpc{idx}"), Cell::String(f.clone()));
            }
            if design.stages.len() > 1 {
                if let Some(ref w) = st.weight {
                    if !(i == 0 && design.pweight_is_overall) {
                        r.insert(format!("weight{idx}"), Cell::String(w.clone()));
                        r.insert(format!("wvar{idx}"), Cell::String(w.clone()));
                    }
                }
            }
        }
    }
    if !design.brrweight.is_empty() {
        r.insert(
            "brrweight".to_string(),
            Cell::String(design.brrweight.join(" ")),
        );
    }
    if !design.bsrweight.is_empty() {
        r.insert(
            "bsrweight".to_string(),
            Cell::String(design.bsrweight.join(" ")),
        );
    }
    if !design.jkrweight.is_empty() {
        r.insert(
            "jkrweight".to_string(),
            Cell::String(design.jkrweight.join(" ")),
        );
    }
    if !design.sdrweight.is_empty() {
        r.insert(
            "sdrweight".to_string(),
            Cell::String(design.sdrweight.join(" ")),
        );
    }
    if let Some(sdrfpc) = design.sdrfpc {
        r.insert("sdrfpc".to_string(), Cell::String(format!("{sdrfpc}")));
    }
    r.insert("vce".to_string(), Cell::String(design.effective_vce()));
    if design.dofsubpop {
        r.insert("dofsubpop".to_string(), Cell::String("dofsubpop".to_string()));
    }
    if design.mse {
        r.insert("mse".to_string(), Cell::String("mse".to_string()));
    }
    if let Some(ref ps) = design.poststrata {
        r.insert("poststrata".to_string(), Cell::String(ps.clone()));
    }
    if let Some(ref pw) = design.postweight {
        r.insert("postweight".to_string(), Cell::String(pw.clone()));
    }
    if let Some(ref cal) = design.calibration {
        r.insert(cal.method.clone(), Cell::String(cal.raw_spec.clone()));
    }
    r.insert("settings".to_string(), Cell::String(design.format_settings()));
    r.insert(
        "singleunit".to_string(),
        Cell::String(design.effective_singleunit()),
    );
    let _ = format_weight_list_preview;
    r
}

/// Build a 1 x k StataMatrix with matching column names and equations.
pub fn row_mat(data: Vec<f64>, col_names: &[String], col_eqs: &[String], rname: &str) -> StataMatrix {
    let k = data.len();
    StataMatrix {
        rows: 1,
        cols: k,
        data,
        row_names: vec![rname.to_string()],
        row_eqs: vec![String::new()],
        col_names: col_names.to_vec(),
        col_eqs: col_eqs.to_vec(),
    }
}

/// Split `"eq:name"` into `(eq, name)`.
pub fn split_eq_name(full: &str) -> (String, String) {
    match full.split_once(':') {
        Some((e, n)) => (e.to_string(), n.to_string()),
        None => (String::new(), full.to_string()),
    }
}

/// Format a number cleanly for survey estat tables.
fn fmt_stat(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    let a = v.abs();
    if a == 0.0 {
        return "0".to_string();
    }
    if a >= 1e9 || (a > 0.0 && a < 1e-4) {
        format!("{v:.6e}")
    } else if a >= 1e6 {
        format!("{v:.1}")
    } else {
        let s = format!("{v:.6}");
        let trimmed = s.trim_end_matches('0').trim_end_matches('.');
        if trimmed == "-0" {
            "0".to_string()
        } else {
            trimmed.to_string()
        }
    }
}

fn fmt_se(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    let a = v.abs();
    if a == 0.0 {
        return "0".to_string();
    }
    if a >= 1e9 || (a > 0.0 && a < 1e-4) {
        format!("{v:.6e}")
    } else {
        format!("{v:.7}")
    }
}

fn fmt_int_commas_local(n: f64) -> String {
    if !n.is_finite() {
        return ".".to_string();
    }
    let neg = n < 0.0;
    let abs_i = n.abs().round() as u64;
    let s = abs_i.to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    if neg {
        out.push('-');
    }
    out.chars().rev().collect()
}

/// Output of an `estat` calculation: printed lines, `r()` scalars/macros, `r()` matrices.
pub struct EstatOutput {
    pub lines: Vec<String>,
    pub r_results: HashMap<String, Cell>,
    pub r_matrices: HashMap<String, StataMatrix>,
}

/// Compute `estat svyset`.
pub fn compute_estat_svyset(state: &SvyEstState) -> EstatOutput {
    let lines = state.design.format_query_lines();
    let r_results = svyset_returns(&state.design);
    EstatOutput {
        lines,
        r_results,
        r_matrices: HashMap::new(),
    }
}

/// Compute `estat effects [, deff deft srssubpop meff meft]`.
pub fn compute_estat_effects(
    state: &SvyEstState,
    want_deff: bool,
    want_deft: bool,
    want_meff: bool,
    want_meft: bool,
    srssubpop: bool,
) -> Result<EstatOutput, String> {
    let default_all = !want_deff && !want_deft && !want_meff && !want_meft;
    let show_deff = want_deff || default_all;
    let show_deft = want_deft || default_all;
    let show_meff = want_meff;
    let show_meft = want_meft;

    if (show_deff || show_deft) && (state.is_stdized || state.is_poststrat || state.is_calibrated) {
        return Err(rc_err(
            322,
            "DEFF and DEFT are not supported after poststratification, calibration, or direct standardization",
        ));
    }
    if srssubpop && state.subpop_mask.is_none() && !state.is_over {
        return Err(rc_err(322, "srssubpop requires subpop() estimation results"));
    }

    let k = state.coefs.len();
    if k == 0 {
        return Err(rc_err(301, "last estimates not found"));
    }
    let v_srs_opt = if srssubpop {
        state.v_srssub.as_ref()
    } else {
        state.v_srs.as_ref()
    };
    let v_srswr_opt = if srssubpop {
        state.v_srssubwr.as_ref().or(v_srs_opt)
    } else {
        state.v_srswr.as_ref().or(v_srs_opt)
    };
    if (show_deff || show_deft) && v_srs_opt.is_none() {
        return Err(rc_err(
            322,
            "e(V_srs) not found; cannot compute DEFF/DEFT",
        ));
    }
    if (show_meff || show_meft) && state.v_msp.is_none() {
        return Err(rc_err(
            322,
            "e(V_msp) not found; cannot compute MEFF/MEFT",
        ));
    }

    let mut deff = Vec::with_capacity(k);
    let mut deft = Vec::with_capacity(k);
    let mut meff = Vec::with_capacity(k);
    let mut meft = Vec::with_capacity(k);
    let mut col_names = Vec::with_capacity(k);
    let mut col_eqs = Vec::with_capacity(k);
    for j in 0..k {
        let (eq, nm) = split_eq_name(&state.param_names[j]);
        col_eqs.push(eq);
        col_names.push(nm);
        let vj = state.vcov[j * k + j];
        let d_val = v_srs_opt
            .map(|vs| {
                let d = vs[j * k + j];
                if d > 0.0 && d.is_finite() && vj.is_finite() {
                    vj / d
                } else {
                    f64::NAN
                }
            })
            .unwrap_or(f64::NAN);
        let dt_val = v_srswr_opt
            .map(|vs| {
                let d = vs[j * k + j];
                if d > 0.0 && d.is_finite() && vj.is_finite() && vj >= 0.0 {
                    (vj / d).sqrt()
                } else {
                    f64::NAN
                }
            })
            .unwrap_or(f64::NAN);
        let m_val = state
            .v_msp
            .as_ref()
            .map(|vm| {
                let d = vm[j * k + j];
                if d > 0.0 && d.is_finite() && vj.is_finite() {
                    vj / d
                } else {
                    f64::NAN
                }
            })
            .unwrap_or(f64::NAN);
        let mt_val = if m_val.is_finite() && m_val >= 0.0 {
            m_val.sqrt()
        } else {
            f64::NAN
        };
        deff.push(d_val);
        deft.push(dt_val);
        meff.push(m_val);
        meft.push(mt_val);
    }

    let mut lines = Vec::new();
    let sep = "-".repeat(78);
    lines.push(sep.clone());
    let mut hdr = format!("{:>15} | {:>11} {:>11}", "", "Estimate", "Std. err.");
    if show_deff {
        hdr.push_str(&format!(" {:>9}", "DEFF"));
    }
    if show_deft {
        hdr.push_str(&format!(" {:>9}", "DEFT"));
    }
    if show_meff {
        hdr.push_str(&format!(" {:>9}", "MEFF"));
    }
    if show_meft {
        hdr.push_str(&format!(" {:>9}", "MEFT"));
    }
    lines.push(hdr);
    lines.push(sep.clone());

    let mut last_eq = String::new();
    for j in 0..k {
        if !col_eqs[j].is_empty() && col_eqs[j] != last_eq {
            lines.push(format!("{:>15} |", col_eqs[j]));
            last_eq = col_eqs[j].clone();
        }
        let b = state.coefs[j];
        let vj = state.vcov[j * k + j];
        let se = if vj >= 0.0 && vj.is_finite() {
            vj.sqrt()
        } else {
            f64::NAN
        };
        let raw_lbl = if state.is_over && !state.over_labels.is_empty() {
            if let Some((_, right)) = col_names[j].split_once('@') {
                let idx = right
                    .split_once('.')
                    .and_then(|(n, _)| n.parse::<usize>().ok())
                    .map(|n| n.saturating_sub(1))
                    .unwrap_or(j % state.over_labels.len());
                state.over_labels.get(idx).cloned().unwrap_or_else(|| col_names[j].clone())
            } else {
                col_names[j].clone()
            }
        } else {
            col_names[j].clone()
        };
        let label = if raw_lbl.len() > 15 {
            &raw_lbl[..15]
        } else {
            raw_lbl.as_str()
        };
        let mut row = format!("{label:>15} | {:>11} {:>11}", fmt_stat(b), fmt_se(se));
        if show_deff {
            row.push_str(&format!(" {:>9}", fmt_stat(deff[j])));
        }
        if show_deft {
            row.push_str(&format!(" {:>9}", fmt_stat(deft[j])));
        }
        if show_meff {
            row.push_str(&format!(" {:>9}", fmt_stat(meff[j])));
        }
        if show_meft {
            row.push_str(&format!(" {:>9}", fmt_stat(meft[j])));
        }
        lines.push(row);
    }
    lines.push(sep);
    if (show_deff || show_deft) && state.design.has_fpc1() {
        lines.push(
            "Note: Weights must represent population totals for deff to be correct when".to_string(),
        );
        lines.push("      using an FPC; however, deft is invariant to the scale of weights.".to_string());
    }

    let mut r_matrices = HashMap::new();
    if show_deff {
        let key = if srssubpop { "deffsub" } else { "deff" };
        r_matrices.insert(key.to_string(), row_mat(deff, &col_names, &col_eqs, key));
    }
    if show_deft {
        let key = if srssubpop { "deftsub" } else { "deft" };
        r_matrices.insert(key.to_string(), row_mat(deft, &col_names, &col_eqs, key));
    }
    if show_meff {
        r_matrices.insert("meff".to_string(), row_mat(meff, &col_names, &col_eqs, "meff"));
    }
    if show_meft {
        r_matrices.insert("meft".to_string(), row_mat(meft, &col_names, &col_eqs, "meft"));
    }

    Ok(EstatOutput {
        lines,
        r_results: HashMap::new(),
        r_matrices,
    })
}

/// Compute quadratic form `c' M c` for row-major `k x k` matrix `M`.
fn quad_form(c: &[f64], m: &[f64], k: usize) -> f64 {
    let mut s = 0.0_f64;
    for a in 0..k {
        if c[a] == 0.0 {
            continue;
        }
        for b in 0..k {
            if c[b] == 0.0 {
                continue;
            }
            s += c[a] * m[a * k + b] * c[b];
        }
    }
    s
}

/// Compute `estat lceffects exp [, deff deft srssubpop meff meft]`.
pub fn compute_estat_lceffects(
    state: &SvyEstState,
    expr_str: &str,
    c: &[f64],
    c0: f64,
    want_deff: bool,
    want_deft: bool,
    want_meff: bool,
    want_meft: bool,
    srssubpop: bool,
) -> Result<EstatOutput, String> {
    let default_all = !want_deff && !want_deft && !want_meff && !want_meft;
    let show_deff = want_deff || default_all;
    let show_deft = want_deft || default_all;
    let show_meff = want_meff;
    let show_meft = want_meft;
    if (show_deff || show_deft) && (state.is_stdized || state.is_poststrat || state.is_calibrated) {
        return Err(rc_err(
            322,
            "DEFF and DEFT are not supported after poststratification, calibration, or direct standardization",
        ));
    }
    if srssubpop && state.subpop_mask.is_none() && !state.is_over {
        return Err(rc_err(322, "srssubpop requires subpop() estimation results"));
    }
    let k = state.coefs.len();
    let est: f64 = c.iter().zip(&state.coefs).map(|(a, b)| a * b).sum::<f64>() + c0;
    let v = quad_form(c, &state.vcov, k);
    let se = if v >= 0.0 && v.is_finite() { v.sqrt() } else { f64::NAN };

    let v_srs_opt = if srssubpop {
        state.v_srssub.as_ref()
    } else {
        state.v_srs.as_ref()
    };
    let v_srswr_opt = if srssubpop {
        state.v_srssubwr.as_ref().or(v_srs_opt)
    } else {
        state.v_srswr.as_ref().or(v_srs_opt)
    };
    let deff = v_srs_opt
        .map(|vs| {
            let d = quad_form(c, vs, k);
            if d > 0.0 && d.is_finite() && v.is_finite() {
                v / d
            } else {
                f64::NAN
            }
        })
        .unwrap_or(f64::NAN);
    let deft = v_srswr_opt
        .map(|vs| {
            let d = quad_form(c, vs, k);
            if d > 0.0 && d.is_finite() && v.is_finite() && v >= 0.0 {
                (v / d).sqrt()
            } else {
                f64::NAN
            }
        })
        .unwrap_or(f64::NAN);
    let meff = state
        .v_msp
        .as_ref()
        .map(|vm| {
            let d = quad_form(c, vm, k);
            if d > 0.0 && d.is_finite() && v.is_finite() {
                v / d
            } else {
                f64::NAN
            }
        })
        .unwrap_or(f64::NAN);
    let meft = if meff.is_finite() && meff >= 0.0 {
        meff.sqrt()
    } else {
        f64::NAN
    };

    let mut lines = Vec::new();
    lines.push(String::new());
    lines.push(format!(" ( 1)  {expr_str}"));
    lines.push(String::new());
    let sep = "-".repeat(78);
    lines.push(sep.clone());
    let mut hdr = format!("{:>12} | {:>11} {:>11}", "", "Coefficient", "Std. err.");
    if show_deff {
        hdr.push_str(&format!(" {:>9}", "DEFF"));
    }
    if show_deft {
        hdr.push_str(&format!(" {:>9}", "DEFT"));
    }
    if show_meff {
        hdr.push_str(&format!(" {:>9}", "MEFF"));
    }
    if show_meft {
        hdr.push_str(&format!(" {:>9}", "MEFT"));
    }
    lines.push(hdr);
    lines.push(sep.clone());
    let mut row = format!("{:>12} | {:>11} {:>11}", "(1)", fmt_stat(est), fmt_se(se));
    if show_deff {
        row.push_str(&format!(" {:>9}", fmt_stat(deff)));
    }
    if show_deft {
        row.push_str(&format!(" {:>9}", fmt_stat(deft)));
    }
    if show_meff {
        row.push_str(&format!(" {:>9}", fmt_stat(meff)));
    }
    if show_meft {
        row.push_str(&format!(" {:>9}", fmt_stat(meft)));
    }
    lines.push(row);
    lines.push(sep);

    let mut r_results = HashMap::new();
    r_results.insert("estimate".to_string(), Cell::Number(est));
    r_results.insert("se".to_string(), Cell::Number(se));
    if let Some(df) = state.df_r {
        r_results.insert("df".to_string(), Cell::Number(df));
    }
    if show_deff {
        r_results.insert(
            if srssubpop { "deffsub" } else { "deff" }.to_string(),
            Cell::Number(deff),
        );
    }
    if show_deft {
        r_results.insert(
            if srssubpop { "deftsub" } else { "deft" }.to_string(),
            Cell::Number(deft),
        );
    }
    if show_meff {
        r_results.insert("meff".to_string(), Cell::Number(meff));
    }
    if show_meft {
        r_results.insert("meft".to_string(), Cell::Number(meft));
    }
    Ok(EstatOutput {
        lines,
        r_results,
        r_matrices: HashMap::new(),
    })
}

/// Compute `estat size [, obs size]`.
pub fn compute_estat_size(
    state: &SvyEstState,
    want_obs: bool,
    want_size: bool,
) -> Result<EstatOutput, String> {
    if !state.is_mean_total_prop {
        return Err(rc_err(
            321,
            "estat size is only valid after svy: mean, total, proportion, or ratio",
        ));
    }
    let default_both = !want_obs && !want_size;
    let show_obs = want_obs || default_both;
    let show_size = want_size || default_both;
    let k = state.coefs.len();
    let mut col_names = Vec::with_capacity(k);
    let mut col_eqs = Vec::with_capacity(k);
    for j in 0..k {
        let (eq, nm) = split_eq_name(&state.param_names[j]);
        col_eqs.push(eq);
        col_names.push(nm);
    }
    let obs_vec: Vec<f64> = state
        .over_n_obs
        .as_ref()
        .map(|v| v.iter().map(|&n| n as f64).collect())
        .unwrap_or_else(|| vec![state.n_sub.unwrap_or(state.n_obs) as f64; k]);
    let subp_vec: Vec<f64> = state
        .over_n_subp
        .clone()
        .unwrap_or_else(|| vec![state.n_subpop.unwrap_or(state.n_pop); k]);

    let mut lines = Vec::new();
    let sep = "-".repeat(78);
    lines.push(sep.clone());
    let mut hdr = format!("{:>15} | {:>11} {:>11}", "", "Estimate", "Std. err.");
    if show_obs {
        hdr.push_str(&format!(" {:>10}", "Obs"));
    }
    if show_size {
        hdr.push_str(&format!(" {:>14}", "Size"));
    }
    lines.push(hdr);
    lines.push(sep.clone());
    let mut last_eq = String::new();
    for j in 0..k {
        if !col_eqs[j].is_empty() && col_eqs[j] != last_eq {
            lines.push(format!("{:>15} |", col_eqs[j]));
            last_eq = col_eqs[j].clone();
        }
        let b = state.coefs[j];
        let vj = state.vcov[j * k + j];
        let se = if vj >= 0.0 && vj.is_finite() { vj.sqrt() } else { f64::NAN };
        let raw_lbl = if state.is_over && !state.over_labels.is_empty() {
            if let Some((_, right)) = col_names[j].split_once('@') {
                let idx = right
                    .split_once('.')
                    .and_then(|(n, _)| n.parse::<usize>().ok())
                    .map(|n| n.saturating_sub(1))
                    .unwrap_or(j % state.over_labels.len());
                state.over_labels.get(idx).cloned().unwrap_or_else(|| col_names[j].clone())
            } else {
                col_names[j].clone()
            }
        } else {
            col_names[j].clone()
        };
        let label = if raw_lbl.len() > 15 {
            &raw_lbl[..15]
        } else {
            raw_lbl.as_str()
        };
        let mut row = format!("{label:>15} | {:>11} {:>11}", fmt_stat(b), fmt_se(se));
        if show_obs {
            row.push_str(&format!(" {:>10}", fmt_int_commas_local(obs_vec[j])));
        }
        if show_size {
            row.push_str(&format!(" {:>14}", fmt_stat(subp_vec[j])));
        }
        lines.push(row);
    }
    lines.push(sep);

    let mut r_matrices = HashMap::new();
    r_matrices.insert("_N".to_string(), row_mat(obs_vec, &col_names, &col_eqs, "_N"));
    r_matrices.insert(
        "_N_subp".to_string(),
        row_mat(subp_vec, &col_names, &col_eqs, "_N_subp"),
    );

    Ok(EstatOutput {
        lines,
        r_results: HashMap::new(),
        r_matrices,
    })
}

/// Compute `estat sd [, variance srssubpop]`.
pub fn compute_estat_sd(
    state: &SvyEstState,
    want_variance: bool,
    srssubpop: bool,
) -> Result<EstatOutput, String> {
    if state.cmd_title != "Survey: Mean estimation" && !state.cmd_title.to_ascii_lowercase().contains("mean") {
        return Err(rc_err(321, "estat sd is only valid after svy: mean"));
    }
    if srssubpop && state.subpop_mask.is_none() && !state.is_over {
        return Err(rc_err(322, "srssubpop requires subpop() estimation results"));
    }
    let k = state.coefs.len();
    let v_ref = if srssubpop {
        state.v_srssubwr.as_ref().or(state.v_srssub.as_ref())
    } else {
        state.v_srswr.as_ref().or(state.v_srs.as_ref())
    }
    .ok_or_else(|| rc_err(322, "e(V_srswr) not found; cannot compute estat sd"))?;

    let n_vec: Vec<f64> = state
        .over_n_obs
        .as_ref()
        .map(|v| v.iter().map(|&n| n as f64).collect())
        .unwrap_or_else(|| {
            let n = if srssubpop {
                state.n_sub.unwrap_or(state.n_obs)
            } else {
                state.n_obs
            };
            vec![n as f64; k]
        });

    let mut col_names = Vec::with_capacity(k);
    let mut col_eqs = Vec::with_capacity(k);
    let mut means = Vec::with_capacity(k);
    let mut vars = Vec::with_capacity(k);
    let mut sds = Vec::with_capacity(k);
    for j in 0..k {
        let (eq, nm) = split_eq_name(&state.param_names[j]);
        col_eqs.push(eq);
        col_names.push(nm);
        means.push(state.coefs[j]);
        let vr = n_vec[j] * v_ref[j * k + j];
        let sd = if vr >= 0.0 && vr.is_finite() { vr.sqrt() } else { f64::NAN };
        vars.push(vr);
        sds.push(sd);
    }

    let mut lines = Vec::new();
    let sep = "-".repeat(48);
    lines.push(sep.clone());
    lines.push(format!(
        "{:>15} | {:>12} {:>14}",
        "",
        "Mean",
        if want_variance { "Variance" } else { "Std. dev." }
    ));
    lines.push(sep.clone());
    let mut last_eq = String::new();
    for j in 0..k {
        if !col_eqs[j].is_empty() && col_eqs[j] != last_eq {
            lines.push(format!("{:>15} |", col_eqs[j]));
            last_eq = col_eqs[j].clone();
        }
        let val = if want_variance { vars[j] } else { sds[j] };
        let label = if col_names[j].len() > 15 {
            &col_names[j][..15]
        } else {
            col_names[j].as_str()
        };
        lines.push(format!(
            "{label:>15} | {:>12} {:>14}",
            crate::interpreter::coef_table::fmt_g(means[j], 9),
            crate::interpreter::coef_table::fmt_g(val, 9)
        ));
    }
    lines.push(sep);

    let mut r_matrices = HashMap::new();
    r_matrices.insert("mean".to_string(), row_mat(means, &col_names, &col_eqs, "mean"));
    r_matrices.insert("sd".to_string(), row_mat(sds, &col_names, &col_eqs, "sd"));
    r_matrices.insert(
        "variance".to_string(),
        row_mat(vars, &col_names, &col_eqs, "variance"),
    );

    Ok(EstatOutput {
        lines,
        r_results: HashMap::new(),
        r_matrices,
    })
}

/// Compute `estat strata`.
pub fn compute_estat_strata(state: &SvyEstState) -> EstatOutput {
    let n_stages = state.n_strata.len().max(1);
    let su_mode = state.design.effective_singleunit();
    let is_scaled = su_mode == "scaled";

    let mut lines = Vec::new();
    let mut hdr1 = format!(
        "  {:>5} | {:>11} {:>11} {:>9}",
        "", "Singleton", "Certainty", "Total"
    );
    let mut hdr2 = format!(
        "  {:>5} | {:>11} {:>11} {:>9}",
        "Stage", "strata", "strata", "strata"
    );
    if is_scaled {
        hdr1.push_str(&format!(" {:>9}", "Scale"));
        hdr2.push_str(&format!(" {:>9}", "factor"));
    }
    let sep = "-".repeat(if is_scaled { 55 } else { 44 });
    lines.push(hdr1);
    lines.push(hdr2);
    lines.push(sep.clone());

    let mut single_vec = Vec::with_capacity(n_stages);
    let mut cert_vec = Vec::with_capacity(n_stages);
    let mut tot_vec = Vec::with_capacity(n_stages);
    let mut scale_vec = Vec::with_capacity(n_stages);
    let mut cnames = Vec::with_capacity(n_stages);
    let mut ceqs = Vec::with_capacity(n_stages);
    let mut any_single = false;

    for i in 0..n_stages {
        let sg = state.n_strata_single.get(i).copied().unwrap_or(0);
        let ct = state.n_strata_certain.get(i).copied().unwrap_or(0);
        let tt = state.n_strata.get(i).copied().unwrap_or(0);
        let sc = state.scale_factors.get(i).copied().unwrap_or(1.0);
        if sg > 0 {
            any_single = true;
        }
        single_vec.push(sg as f64);
        cert_vec.push(ct as f64);
        tot_vec.push(tt as f64);
        scale_vec.push(sc);
        cnames.push(format!("stage{}", i + 1));
        ceqs.push(String::new());
        let mut row = format!(
            "  {:>5} | {:>11} {:>11} {:>9}",
            i + 1,
            sg,
            ct,
            tt
        );
        if is_scaled {
            row.push_str(&format!(" {:>9}", fmt_stat(sc)));
        }
        lines.push(row);
    }
    lines.push(sep);
    if any_single {
        match su_mode.as_str() {
            "missing" => {
                lines.push("Note: Missing standard error because of".to_string());
                lines.push("      stratum with single sampling unit.".to_string());
            }
            "scaled" => {
                lines.push("Note: Variances scaled within each stage to handle".to_string());
                lines.push("      strata with a single sampling unit.".to_string());
            }
            "centered" => {
                lines.push("Note: Variances centered at grand mean to handle".to_string());
                lines.push("      strata with a single sampling unit.".to_string());
            }
            "certainty" => {
                lines.push("Note: Strata with single sampling unit treated as certainty units.".to_string());
            }
            _ => {}
        }
    }

    let mut r_matrices = HashMap::new();
    r_matrices.insert(
        "_N_strata_single".to_string(),
        row_mat(single_vec, &cnames, &ceqs, "r1"),
    );
    r_matrices.insert(
        "_N_strata_certain".to_string(),
        row_mat(cert_vec, &cnames, &ceqs, "r1"),
    );
    r_matrices.insert(
        "_N_strata".to_string(),
        row_mat(tot_vec, &cnames, &ceqs, "r1"),
    );
    if is_scaled {
        r_matrices.insert("scale".to_string(), row_mat(scale_vec, &cnames, &ceqs, "r1"));
    }

    EstatOutput {
        lines,
        r_results: HashMap::new(),
        r_matrices,
    }
}

/// Compute `estat cv [, nolegend]`.
pub fn compute_estat_cv(state: &SvyEstState, nolegend: bool) -> Result<EstatOutput, String> {
    let k = state.coefs.len();
    if k == 0 {
        return Err(rc_err(301, "last estimates not found"));
    }
    let mut b_vec = Vec::with_capacity(k);
    let mut se_vec = Vec::with_capacity(k);
    let mut cv_vec = Vec::with_capacity(k);
    let mut col_names = Vec::with_capacity(k);
    let mut col_eqs = Vec::with_capacity(k);
    for j in 0..k {
        let (eq, nm) = split_eq_name(&state.param_names[j]);
        col_eqs.push(eq);
        col_names.push(nm);
        let b = state.coefs[j];
        let vj = state.vcov[j * k + j];
        let se = if vj >= 0.0 && vj.is_finite() { vj.sqrt() } else { f64::NAN };
        let cv = if b.is_finite() && b != 0.0 && se.is_finite() {
            100.0 * se / b.abs()
        } else {
            f64::NAN
        };
        b_vec.push(b);
        se_vec.push(se);
        cv_vec.push(cv);
    }

    let mut lines = Vec::new();
    let sep = "-".repeat(52);
    lines.push(sep.clone());
    lines.push(format!(
        "{:>15} | {:>11} {:>11} {:>9}",
        "", "Estimate", "Std. err.", "CV (%)"
    ));
    lines.push(sep.clone());
    let mut last_eq = String::new();
    for j in 0..k {
        if !col_eqs[j].is_empty() && col_eqs[j] != last_eq {
            lines.push(format!("{:>15} |", col_eqs[j]));
            last_eq = col_eqs[j].clone();
        }
        let label = if col_names[j].len() > 15 {
            &col_names[j][..15]
        } else {
            col_names[j].as_str()
        };
        lines.push(format!(
            "{label:>15} | {:>11} {:>11} {:>9}",
            fmt_stat(b_vec[j]),
            fmt_se(se_vec[j]),
            if cv_vec[j].is_finite() {
                let s = format!("{:.6}", cv_vec[j]);
                s.strip_prefix("0.")
                    .map(|r| format!(".{r}"))
                    .unwrap_or(s)
            } else {
                ".".to_string()
            }
        ));
    }
    lines.push(sep);
    if !nolegend && state.is_ratio && !state.ratio_legend.is_empty() {
        for (nm, num, den) in &state.ratio_legend {
            lines.push(format!("    {nm}: {num}/{den}"));
        }
    }

    let mut r_matrices = HashMap::new();
    r_matrices.insert("b".to_string(), row_mat(b_vec, &col_names, &col_eqs, "b"));
    r_matrices.insert("se".to_string(), row_mat(se_vec, &col_names, &col_eqs, "se"));
    r_matrices.insert("cv".to_string(), row_mat(cv_vec, &col_names, &col_eqs, "cv"));

    Ok(EstatOutput {
        lines,
        r_results: HashMap::new(),
        r_matrices,
    })
}

/// Compute Archer-Lemeshow goodness-of-fit test (`estat gof`) after `svy: logit`/`logistic`/`probit`.
pub fn compute_estat_gof(
    state: &SvyEstState,
    gof: &SvyGofInfo,
    ds: &Dataset,
    n_groups_req: usize,
    use_total: bool,
) -> Result<EstatOutput, String> {
    let n = gof.row_indices.len();
    if n == 0 || n_groups_req < 2 {
        return Err(rc_err(198, "group() must be an integer >= 2"));
    }
    // Sort indices by phat ascending to assign weighted quantile groups (Stata _pctile cutpoints).
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        gof.phat[a]
            .partial_cmp(&gof.phat[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let total_w: f64 = gof.weights.iter().sum();
    if total_w <= 0.0 || !total_w.is_finite() {
        return Err(rc_err(2000, "no observations"));
    }
    // Stata _pctile: cumulative weight fraction; cutpoint for quantile q is value where cum_w >= q * W
    let mut cum_w = Vec::with_capacity(n);
    let mut running = 0.0_f64;
    for &idx in &order {
        running += gof.weights[idx];
        cum_w.push(running);
    }
    let mut cuts = Vec::with_capacity(n_groups_req - 1);
    for g in 1..n_groups_req {
        let target = (g as f64 / n_groups_req as f64) * total_w;
        let pos = cum_w
            .iter()
            .position(|&cw| cw >= target)
            .unwrap_or(n - 1);
        cuts.push(gof.phat[order[pos]]);
    }
    // Deduplicate identical cutpoints while preserving order
    cuts.dedup_by(|a, b| (*a - *b).abs() <= 1e-15);
    let g_eff = cuts.len() + 1;
    let mut group_of = vec![0usize; n];
    for i in 0..n {
        let p = gof.phat[i];
        let mut gid = 0usize;
        for &c in &cuts {
            if p > c {
                gid += 1;
            } else {
                break;
            }
        }
        group_of[i] = gid.min(g_eff - 1);
    }

    // Group residual vectors and weighted means/totals.
    // Default Archer-Lemeshow uses mean residuals per group (scaled by group weight sum).
    let mut grp_w = vec![0.0_f64; g_eff];
    let mut grp_res_sum = vec![0.0_f64; g_eff];
    for i in 0..n {
        let gid = group_of[i];
        let wi = gof.weights[i];
        grp_w[gid] += wi;
        grp_res_sum[gid] += wi * (gof.y[i] - gof.phat[i]);
    }
    let mut r_bar = vec![0.0_f64; g_eff];
    for gid in 0..g_eff {
        r_bar[gid] = if use_total {
            grp_res_sum[gid]
        } else if grp_w[gid] > 0.0 {
            grp_res_sum[gid] / grp_w[gid]
        } else {
            0.0
        };
    }

    // Weighted linearized scores for each group residual:
    // - total: u_{ig} = I(i in g) * w_i * (y_i - phat_i)
    // - mean:  u_{ig} = I(i in g) * w_i * ((y_i - phat_i) - r_bar_g) / W_g
    let mut wscores: Vec<Option<Vec<f64>>> = (0..g_eff).map(|_| Some(vec![0.0_f64; n])).collect();
    for i in 0..n {
        let gid = group_of[i];
        let wi = gof.weights[i];
        let resid = gof.y[i] - gof.phat[i];
        let score = if use_total {
            wi * resid
        } else if grp_w[gid] > 0.0 {
            wi * (resid - r_bar[gid]) / grp_w[gid]
        } else {
            0.0
        };
        if let Some(ref mut v) = wscores[gid] {
            v[i] = score;
        }
    }

    let stage_cols = StageColumns::extract(ds, &state.design, &gof.row_indices, false)?;
    let cov_res = compute_multistage_cov(
        &wscores,
        &stage_cols,
        None,
        &state.design.effective_singleunit(),
    );

    // Build g_eff x g_eff matrix V(r)
    let mut v_mat = vec![vec![0.0_f64; g_eff]; g_eff];
    for a in 0..g_eff {
        for b in 0..g_eff {
            v_mat[a][b] = cov_res.cov[a * g_eff + b];
        }
    }

    let v_inv = invert_matrix(&v_mat)
        .map_err(|_| rc_err(430, "estat gof covariance matrix is singular"))?;
    let mut x2 = 0.0_f64;
    for a in 0..g_eff {
        for b in 0..g_eff {
            x2 += r_bar[a] * v_inv[a][b] * r_bar[b];
        }
    }

    let model_label = if gof.model_kind == "probit" {
        "Probit"
    } else {
        "Logistic"
    };
    let mut lines = Vec::new();
    lines.push(format!(
        "{model_label} model for {}, goodness-of-fit test",
        gof.depvar
    ));
    let mut r_results = HashMap::new();
    r_results.insert("m".to_string(), Cell::Number(g_eff as f64));

    if let Some(df_r) = state.df_r {
        if df_r.is_finite() && df_r > (g_eff as f64 - 1.0) {
            let df1 = (g_eff - 1) as f64;
            let df2 = df_r - (g_eff as f64) + 2.0;
            let f_val = if df2 > 0.0 && df_r > 0.0 {
                x2 * df2 / (df_r * (g_eff as f64))
            } else {
                f64::NAN
            };
            let p_val = if f_val.is_finite() && df1 > 0.0 && df2 > 0.0 {
                f_sf(f_val.max(0.0), df1, df2)
            } else {
                f64::NAN
            };
            lines.push(format!(
                "                  F({:.0},{:.0}) = {:>10.2}",
                df1, df2, f_val
            ));
            lines.push(format!("                 Prob > F = {:>10.4}", p_val));
            r_results.insert("F".to_string(), Cell::Number(f_val));
            r_results.insert("df1".to_string(), Cell::Number(df1));
            r_results.insert("df2".to_string(), Cell::Number(df2));
            r_results.insert("p".to_string(), Cell::Number(p_val));
        } else {
            let df = (g_eff - 1) as f64;
            let p_val = chi2_sf(x2.max(0.0), df);
            lines.push(format!("               chi2({:.0}) = {:>10.2}", df, x2));
            lines.push(format!("             Prob > chi2 = {:>10.4}", p_val));
            r_results.insert("chi2".to_string(), Cell::Number(x2));
            r_results.insert("df".to_string(), Cell::Number(df));
            r_results.insert("p".to_string(), Cell::Number(p_val));
        }
    } else {
        let df = (g_eff - 1) as f64;
        let p_val = chi2_sf(x2.max(0.0), df);
        lines.push(format!("               chi2({:.0}) = {:>10.2}", df, x2));
        lines.push(format!("             Prob > chi2 = {:>10.4}", p_val));
        r_results.insert("chi2".to_string(), Cell::Number(x2));
        r_results.insert("df".to_string(), Cell::Number(df));
        r_results.insert("p".to_string(), Cell::Number(p_val));
    }

    Ok(EstatOutput {
        lines,
        r_results,
        r_matrices: HashMap::new(),
    })
}
