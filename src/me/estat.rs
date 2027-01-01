//! Stata 19 `[ME]` postestimation `estat` subcommands:
//! - `estat df [, method(methods) post eim oim]`
//! - `estat group`
//! - `estat icc [, level(#)]`
//! - `estat recovariance [, relevel(lvl) correlation]`
//! - `estat sd [, variance verbose post coeflegend]`
//! - `estat wcorrelation [, at(var=val) all covariance list nosort format(%fmt)]`

use std::collections::HashMap;

use crate::dataset::{Cell, Dataset};
use crate::errors::rc_err;
use crate::interpreter::{parse_paren_option, split_option_tokens};
use crate::matrix::StataMatrix as Matrix;
use crate::regression::{f_sf, normal_inv_cdf};

use super::display::{fmt_stata_num, format_group_table};
use super::mixed::{compute_cluster_wcov, compute_df_for_method};
use super::{DfMethod, MeCommand, MeFamily, MeFittedModel, MeLink, ReCovType};

fn fmt_with_stata_fmt(val: f64, fmt: Option<&str>) -> String {
    let Some(f) = fmt else {
        return format!("{val:>8.3}");
    };
    let s = f.trim().trim_start_matches('%');
    if let Some(rest) = s.strip_suffix('g') {
        if let Some((w, p)) = rest.split_once('.') {
            let width: usize = w.parse().unwrap_or(8);
            let prec: usize = p.parse().unwrap_or(3);
            let formatted = format_sig(val, prec);
            return format!("{formatted:>width$}");
        }
    } else if let Some(rest) = s.strip_suffix('f') {
        if let Some((w, p)) = rest.split_once('.') {
            let width: usize = w.parse().unwrap_or(8);
            let prec: usize = p.parse().unwrap_or(3);
            return format!("{val:>width$.prec$}");
        }
    }
    format!("{val:>8.3}")
}

fn format_sig(v: f64, sig: usize) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let exp = v.abs().log10().floor() as i32;
    let dec = (sig as i32 - 1 - exp).max(0) as usize;
    let raw = format!("{v:.dec$}");
    if raw.contains('.') {
        raw.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        raw
    }
}

/// `estat group`
pub fn exec_estat_group(
    m: &MeFittedModel,
    quiet: bool,
) -> (String, HashMap<String, Cell>, HashMap<String, Matrix>) {
    let mut out = String::new();
    let mut r_scalars = HashMap::new();
    let mut r_mats = HashMap::new();

    if !quiet {
        out.push_str(&format_group_table(&m.groups));
    }
    let ng = m.groups.len();
    if ng > 0 {
        let names: Vec<String> = m.groups.iter().map(|g| g.name.clone()).collect();
        r_mats.insert(
            "N_g".to_string(),
            Matrix::from_vec_row(
                m.groups.iter().map(|g| g.n_groups as f64).collect(),
                vec![String::new(); ng],
                names.clone(),
            ),
        );
        r_mats.insert(
            "g_min".to_string(),
            Matrix::from_vec_row(
                m.groups.iter().map(|g| g.min as f64).collect(),
                vec![String::new(); ng],
                names.clone(),
            ),
        );
        r_mats.insert(
            "g_avg".to_string(),
            Matrix::from_vec_row(
                m.groups.iter().map(|g| g.avg).collect(),
                vec![String::new(); ng],
                names.clone(),
            ),
        );
        r_mats.insert(
            "g_max".to_string(),
            Matrix::from_vec_row(
                m.groups.iter().map(|g| g.max as f64).collect(),
                vec![String::new(); ng],
                names,
            ),
        );
    }
    let _ = &mut r_scalars;
    (out, r_scalars, r_mats)
}

/// `estat icc [, level(#)]`
pub fn exec_estat_icc(
    m: &MeFittedModel,
    opts_str: &str,
) -> Result<(String, HashMap<String, Cell>, HashMap<String, Matrix>), String> {
    let mut level = m.level;
    for opt in split_option_tokens(opts_str) {
        if let Some(v) = parse_paren_option(&opt, &["level", "l"]) {
            if let Ok(lv) = v.trim().parse::<f64>() {
                level = lv;
            }
        }
    }
    let alpha = (100.0 - level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let level_lbl = if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level:.1}")
    };

    // Level-1 variance depending on family/link
    let (var_e, var_e_b_idx) = match m.cmd {
        MeCommand::Mixed | MeCommand::Metobit | MeCommand::Meintreg => {
            let v = m
                .resid
                .as_ref()
                .and_then(|r| r.sigma2.first().copied())
                .ok_or_else(|| rc_err(321, "estat icc requires residual variance"))?;
            let bi = m
                .resid
                .as_ref()
                .and_then(|r| r.b_indices.first().copied());
            (v, bi)
        }
        _ => match (m.family, m.link) {
            (_, MeLink::Logit) => (std::f64::consts::PI * std::f64::consts::PI / 3.0, None),
            (_, MeLink::Probit) => (1.0, None),
            (_, MeLink::Cloglog) => (std::f64::consts::PI * std::f64::consts::PI / 6.0, None),
            (MeFamily::Gaussian, MeLink::Identity) => {
                let v = m
                    .resid
                    .as_ref()
                    .and_then(|r| r.sigma2.first().copied())
                    .unwrap_or(1.0);
                let bi = m
                    .resid
                    .as_ref()
                    .and_then(|r| r.b_indices.first().copied());
                (v, bi)
            }
            _ => {
                return Err(rc_err(
                    321,
                    "estat icc not appropriate for this model family/link",
                ));
            }
        },
    };

    // Collect random-intercept variance at each level (ordered topmost to bottommost)
    let mut lvl_vars: Vec<(String, f64, Option<usize>)> = Vec::new();
    for blk in &m.re_covs {
        if let Some(pos) = blk.term_names.iter().position(|t| t == "_cons") {
            let v = blk.cov_mat[pos][pos];
            let bi = match &blk.cov_type {
                ReCovType::Identity | ReCovType::Exchangeable => blk.b_indices.first().copied(),
                ReCovType::Fixed(_) | ReCovType::Pattern(_) => None,
                _ => blk.b_indices.get(pos).copied(),
            };
            lvl_vars.push((blk.level_var.clone(), v, bi));
        } else if blk.is_r_factor {
            let v = blk.cov_mat[0][0];
            let bi = blk.b_indices.first().copied();
            lvl_vars.push((blk.level_var.clone(), v, bi));
        }
    }
    if lvl_vars.is_empty() {
        return Err(rc_err(321, "estat icc requires at least one random intercept"));
    }

    let has_random_slopes = m
        .re_covs
        .iter()
        .any(|b| !b.is_r_factor && b.term_names.iter().any(|t| t != "_cons"));
    let has_covariates = m.fe_names.iter().any(|n| n != "_cons");
    let hdr = if has_random_slopes {
        "Conditional intraclass correlation"
    } else if has_covariates {
        "Residual intraclass correlation"
    } else {
        "Intraclass correlation"
    };

    let mut out = String::new();
    out.push('\n');
    out.push_str(hdr);
    out.push_str("\n\n");
    out.push_str(&format!(
        "                       Level |        ICC   Std. err.     [{}% conf. interval]\n",
        level_lbl
    ));
    out.push_str("-----------------------------+--------------------------------------------------\n");

    let total_var: f64 = lvl_vars.iter().map(|(_, v, _)| *v).sum::<f64>() + var_e;
    let k = lvl_vars.len();
    let mut r_scalars = HashMap::new();
    let r_mats = HashMap::new();
    r_scalars.insert("level".to_string(), Cell::Number(level));

    // Cumulative variance indices from topmost (0) down to level idx (inclusive)
    for idx in 0..k {
        let num: f64 = lvl_vars[..=idx].iter().map(|(_, v, _)| *v).sum();
        let icc = if total_var > 0.0 { num / total_var } else { 0.0 };

        // Delta method wrt estimation-metric log-SD parameters (d(var)/d(lns) = 2*var)
        let mut grad = vec![0.0; m.b.len()];
        for (j, (_, vj, bi_opt)) in lvl_vars.iter().enumerate() {
            if let Some(bi) = bi_opt {
                let d_icc_d_vj = if j <= idx {
                    (total_var - num) / (total_var * total_var)
                } else {
                    -num / (total_var * total_var)
                };
                grad[*bi] += d_icc_d_vj * 2.0 * vj;
            }
        }
        if let Some(bi_e) = var_e_b_idx {
            let d_icc_d_ve = -num / (total_var * total_var);
            grad[bi_e] += d_icc_d_ve * 2.0 * var_e;
        }
        let mut var_icc = 0.0;
        for a in 0..grad.len() {
            if grad[a] == 0.0 {
                continue;
            }
            for b in 0..grad.len() {
                if grad[b] == 0.0 {
                    continue;
                }
                var_icc += grad[a] * grad[b] * m.vcov[a][b];
            }
        }
        let se = var_icc.max(0.0).sqrt();

        // Logit-transformed CI (Stata convention for ICC)
        let (ci_lo, ci_hi) = if icc > 1e-12 && icc < 1.0 - 1e-12 && se > 0.0 {
            let logit_icc = (icc / (1.0 - icc)).ln();
            let se_logit = se / (icc * (1.0 - icc));
            let lo = 1.0 / (1.0 + (-(logit_icc - z_crit * se_logit)).exp());
            let hi = 1.0 / (1.0 + (-(logit_icc + z_crit * se_logit)).exp());
            (lo, hi)
        } else {
            (0.0, 1.0)
        };

        let label = if idx == 0 {
            lvl_vars[0].0.clone()
        } else {
            let cond = lvl_vars[..idx]
                .iter()
                .rev()
                .map(|(nm, _, _)| nm.as_str())
                .collect::<Vec<_>>()
                .join(",");
            format!("{}|{cond}", lvl_vars[idx].0)
        };
        out.push_str(&format!(
            "{:>28} | {} {}   {} {}\n",
            label,
            fmt_stata_num(icc, 10),
            fmt_stata_num(se, 10),
            fmt_stata_num(ci_lo, 11),
            fmt_stata_num(ci_hi, 11),
        ));

        // Stata numbers levels from bottommost+1 (2 for lowest RE level, 3 for parent, ...)
        let stata_lvl = k - idx + 1;
        r_scalars.insert(format!("icc{stata_lvl}"), Cell::Number(icc));
        r_scalars.insert(format!("se{stata_lvl}"), Cell::Number(se));
        if idx == 0 {
            r_scalars.insert("icc".to_string(), Cell::Number(icc));
        }
    }
    out.push_str("--------------------------------------------------------------------------------\n");

    Ok((out, r_scalars, r_mats))
}

/// `estat recovariance [, relevel(lvl) correlation]`
pub fn exec_estat_recovariance(
    m: &MeFittedModel,
    opts_str: &str,
) -> Result<(String, HashMap<String, Cell>, HashMap<String, Matrix>), String> {
    let mut show_corr = false;
    let mut relevel: Option<String> = None;
    for opt in split_option_tokens(opts_str) {
        let low = opt.trim().to_ascii_lowercase();
        if "correlation".starts_with(&low) && low.len() >= 3 {
            show_corr = true;
        } else if let Some(v) = parse_paren_option(&opt, &["relevel", "rel"]) {
            relevel = Some(v.trim().to_string());
        }
    }

    let mut out = String::new();
    let mut r_scalars = HashMap::new();
    let mut r_mats = HashMap::new();
    let mut matched = 0usize;
    let k_total = m.re_covs.len();

    for (idx, blk) in m.re_covs.iter().enumerate() {
        if let Some(ref rl) = relevel {
            if !blk.level_var.eq_ignore_ascii_case(rl) && !blk.label.eq_ignore_ascii_case(rl) {
                continue;
            }
        }
        matched += 1;
        let q = blk.cov_mat.len();
        let disp_names: Vec<String> = if blk.term_names.len() == q {
            blk.term_names.clone()
        } else {
            let base = blk.term_names.first().map(|s| s.as_str()).unwrap_or("r");
            (1..=q).map(|k| format!("{base}_{k}")).collect()
        };
        let mut mat_data = vec![0.0; q * q];
        let kind_lbl = if show_corr {
            "correlation"
        } else {
            "covariance"
        };
        out.push('\n');
        out.push_str(&format!(
            "Random-effects {kind_lbl} matrix for level {}\n\n",
            blk.label
        ));
        // Header row
        out.push_str(&format!("{:>12} |", ""));
        for tn in &disp_names {
            out.push_str(&format!(" {:>11}", tn));
        }
        out.push('\n');
        out.push_str("-------------+");
        for _ in 0..q {
            out.push_str("------------");
        }
        out.push('\n');
        for i in 0..q {
            out.push_str(&format!("{:>12} |", disp_names[i]));
            for j in 0..q {
                let val = if show_corr {
                    let denom = (blk.cov_mat[i][i] * blk.cov_mat[j][j]).max(0.0).sqrt();
                    if denom > 0.0 {
                        blk.cov_mat[i][j] / denom
                    } else if i == j {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    blk.cov_mat[i][j]
                };
                mat_data[i * q + j] = val;
                if j <= i {
                    out.push_str(&format!(" {}", fmt_stata_num(val, 11)));
                }
            }
            out.push('\n');
        }

        let stata_lvl = k_total - idx + 1;
        let r_name = if show_corr {
            format!("Corr{stata_lvl}")
        } else {
            format!("Cov{stata_lvl}")
        };
        r_mats.insert(
            r_name,
            Matrix {
                rows: q,
                cols: q,
                data: mat_data,
                row_names: disp_names.clone(),
                col_names: disp_names,
                row_eqs: vec![String::new(); q],
                col_eqs: vec![String::new(); q],
            },
        );
    }

    if matched == 0 {
        return Err(rc_err(198, "relevel() not found in model"));
    }
    r_scalars.insert("relevels".to_string(), Cell::Number(matched as f64));
    Ok((out, r_scalars, r_mats))
}

/// `estat sd [, variance verbose post coeflegend]`
pub fn exec_estat_sd(
    m: &MeFittedModel,
    opts_str: &str,
) -> (
    String,
    HashMap<String, Cell>,
    HashMap<String, Matrix>,
    Option<(Matrix, Matrix)>,
) {
    let mut show_var = false;
    let mut do_post = false;
    for opt in split_option_tokens(opts_str) {
        let low = opt.trim().to_ascii_lowercase();
        if "variance".starts_with(&low) && low.len() >= 3 {
            show_var = true;
        } else if low == "post" {
            do_post = true;
        }
    }

    let alpha = (100.0 - m.level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let level_lbl = if (m.level - m.level.round()).abs() < 1e-9 {
        format!("{}", m.level.round() as i64)
    } else {
        format!("{:.1}", m.level)
    };

    let mut out = String::new();
    out.push('\n');
    out.push_str(&format!(
        "  Random-effects parameters  |   Estimate   Std. err.     [{}% conf. interval]\n",
        level_lbl
    ));
    out.push_str("-----------------------------+--------------------------------------------------\n");

    let mut b_vals = Vec::new();
    let mut b_eqs = Vec::new();
    let mut b_names = Vec::new();
    let mut j_rows: Vec<Vec<f64>> = Vec::new();
    let nb = m.b.len();

    for blk in &m.re_covs {
        out.push_str(&format!("{}: {}\n", blk.label, blk.cov_type.label()));
        let q = blk.cov_mat.len();
        if show_var {
            for i in 0..blk.param_labels.len() {
                let lbl = &blk.param_labels[i];
                let est = blk.param_ests[i];
                let se = blk.param_ses[i];
                let lo = blk.param_ci_lo[i];
                let hi = blk.param_ci_hi[i];
                out.push_str(&format!(
                    "{:>28} | {} {}   {} {}\n",
                    lbl,
                    fmt_stata_num(est, 11),
                    fmt_stata_num(se, 10),
                    fmt_stata_num(lo, 11),
                    fmt_stata_num(hi, 11),
                ));
                b_vals.push(est);
                b_eqs.push(blk.label.clone());
                b_names.push(lbl.clone());
                let mut g = vec![0.0; nb];
                match blk.cov_type {
                    ReCovType::Identity => {
                        if let Some(&bi) = blk.b_indices.first() {
                            g[bi] = 2.0 * est;
                        }
                    }
                    ReCovType::Independent => {
                        if let Some(&bi) = blk.b_indices.get(i) {
                            g[bi] = 2.0 * est;
                        }
                    }
                    ReCovType::Exchangeable => {
                        if lbl.starts_with("var(") {
                            if let Some(&bi) = blk.b_indices.first() {
                                g[bi] = 2.0 * est;
                            }
                        } else if blk.b_indices.len() >= 2 {
                            let bi_l = blk.b_indices[0];
                            let bi_r = blk.b_indices[1];
                            let var = (2.0 * m.b[bi_l]).exp();
                            let rho = m.b[bi_r].tanh();
                            g[bi_l] = 2.0 * var * rho;
                            g[bi_r] = var * (1.0 - rho * rho);
                        }
                    }
                    ReCovType::Unstructured => {
                        if i < q {
                            if let Some(&bi) = blk.b_indices.get(i) {
                                g[bi] = 2.0 * est;
                            }
                        } else {
                            let mut pos = q;
                            let mut found = false;
                            for r in 0..q {
                                for c in (r + 1)..q {
                                    if pos == i && blk.b_indices.len() > pos {
                                        let bi_r = blk.b_indices[r];
                                        let bi_c = blk.b_indices[c];
                                        let bi_rho = blk.b_indices[pos];
                                        let sr = m.b[bi_r].exp();
                                        let sc = m.b[bi_c].exp();
                                        let rho = m.b[bi_rho].tanh();
                                        let cval = sr * sc * rho;
                                        g[bi_r] = cval;
                                        g[bi_c] = cval;
                                        g[bi_rho] = sr * sc * (1.0 - rho * rho);
                                        found = true;
                                        break;
                                    }
                                    pos += 1;
                                }
                                if found {
                                    break;
                                }
                            }
                        }
                    }
                    ReCovType::Fixed(_) => {}
                    _ => {
                        if let Some(&bi) = blk.b_indices.get(i) {
                            let se_b = m.vcov[bi][bi].max(0.0).sqrt();
                            if se_b > 1e-15 {
                                g[bi] = se / se_b;
                            }
                        }
                    }
                }
                j_rows.push(g);
            }
        } else {
            match &blk.cov_type {
                ReCovType::Identity => {
                    if let Some(&bi) = blk.b_indices.first() {
                        let lns = m.b[bi];
                        let se_lns = m.vcov[bi][bi].max(0.0).sqrt();
                        let sd = lns.exp();
                        let sd_se = sd * se_lns;
                        let lo = (lns - z_crit * se_lns).exp();
                        let hi = (lns + z_crit * se_lns).exp();
                        let lbl = if let Some(ref rv) = blk.r_var {
                            format!("sd(R.{rv})")
                        } else {
                            format!("sd({})", blk.term_names.join(" "))
                        };
                        out.push_str(&format!(
                            "{:>28} | {} {}   {} {}\n",
                            lbl,
                            fmt_stata_num(sd, 11),
                            fmt_stata_num(sd_se, 10),
                            fmt_stata_num(lo, 11),
                            fmt_stata_num(hi, 11),
                        ));
                        b_vals.push(sd);
                        b_eqs.push(blk.label.clone());
                        b_names.push(lbl);
                        let mut g = vec![0.0; nb];
                        g[bi] = sd;
                        j_rows.push(g);
                    }
                }
                ReCovType::Exchangeable => {
                    if blk.b_indices.len() >= 2 {
                        let bi_lns = blk.b_indices[0];
                        let bi_atr = blk.b_indices[1];
                        let lns = m.b[bi_lns];
                        let se_lns = m.vcov[bi_lns][bi_lns].max(0.0).sqrt();
                        let sd = lns.exp();
                        let sd_se = sd * se_lns;
                        let lo = (lns - z_crit * se_lns).exp();
                        let hi = (lns + z_crit * se_lns).exp();
                        if blk.is_r_factor {
                            let rv = blk.r_var.as_deref().unwrap_or("");
                            let lbl = format!("sd(R.{rv})");
                            out.push_str(&format!(
                                "{:>28} | {} {}   {} {}\n",
                                lbl,
                                fmt_stata_num(sd, 11),
                                fmt_stata_num(sd_se, 10),
                                fmt_stata_num(lo, 11),
                                fmt_stata_num(hi, 11),
                            ));
                            b_vals.push(sd);
                            b_eqs.push(blk.label.clone());
                            b_names.push(lbl);
                            let mut g = vec![0.0; nb];
                            g[bi_lns] = sd;
                            j_rows.push(g);
                            let atr = m.b[bi_atr];
                            let se_atr = m.vcov[bi_atr][bi_atr].max(0.0).sqrt();
                            let rho = atr.tanh();
                            let rho_se = (1.0 - rho * rho) * se_atr;
                            let c_lo = (atr - z_crit * se_atr).tanh();
                            let c_hi = (atr + z_crit * se_atr).tanh();
                            let c_lbl = format!("corr(R.{rv})");
                            out.push_str(&format!(
                                "{:>28} | {} {}   {} {}\n",
                                c_lbl,
                                fmt_stata_num(rho, 11),
                                fmt_stata_num(rho_se, 10),
                                fmt_stata_num(c_lo, 11),
                                fmt_stata_num(c_hi, 11),
                            ));
                            b_vals.push(rho);
                            b_eqs.push(blk.label.clone());
                            b_names.push(c_lbl);
                            let mut g2 = vec![0.0; nb];
                            g2[bi_atr] = 1.0 - rho * rho;
                            j_rows.push(g2);
                        } else {
                            for tn in &blk.term_names {
                                let lbl = format!("sd({tn})");
                                out.push_str(&format!(
                                    "{:>28} | {} {}   {} {}\n",
                                    lbl,
                                    fmt_stata_num(sd, 11),
                                    fmt_stata_num(sd_se, 10),
                                    fmt_stata_num(lo, 11),
                                    fmt_stata_num(hi, 11),
                                ));
                                b_vals.push(sd);
                                b_eqs.push(blk.label.clone());
                                b_names.push(lbl);
                                let mut g = vec![0.0; nb];
                                g[bi_lns] = sd;
                                j_rows.push(g);
                            }
                            let atr = m.b[bi_atr];
                            let se_atr = m.vcov[bi_atr][bi_atr].max(0.0).sqrt();
                            let rho = atr.tanh();
                            let rho_se = (1.0 - rho * rho) * se_atr;
                            let c_lo = (atr - z_crit * se_atr).tanh();
                            let c_hi = (atr + z_crit * se_atr).tanh();
                            for i in 0..blk.term_names.len() {
                                for j in (i + 1)..blk.term_names.len() {
                                    let lbl = format!("corr({},{})", blk.term_names[i], blk.term_names[j]);
                                    out.push_str(&format!(
                                        "{:>28} | {} {}   {} {}\n",
                                        lbl,
                                        fmt_stata_num(rho, 11),
                                        fmt_stata_num(rho_se, 10),
                                        fmt_stata_num(c_lo, 11),
                                        fmt_stata_num(c_hi, 11),
                                    ));
                                    b_vals.push(rho);
                                    b_eqs.push(blk.label.clone());
                                    b_names.push(lbl);
                                    let mut g = vec![0.0; nb];
                                    g[bi_atr] = 1.0 - rho * rho;
                                    j_rows.push(g);
                                }
                            }
                        }
                    }
                }
                ReCovType::Independent => {
                    if blk.is_r_factor {
                        if let Some(&bi) = blk.b_indices.first() {
                            let lns = m.b[bi];
                            let se_lns = m.vcov[bi][bi].max(0.0).sqrt();
                            let sd = lns.exp();
                            let sd_se = sd * se_lns;
                            let lo = (lns - z_crit * se_lns).exp();
                            let hi = (lns + z_crit * se_lns).exp();
                            let rv = blk.r_var.as_deref().unwrap_or("");
                            let lbl = format!("sd(R.{rv})");
                            out.push_str(&format!(
                                "{:>28} | {} {}   {} {}\n",
                                lbl,
                                fmt_stata_num(sd, 11),
                                fmt_stata_num(sd_se, 10),
                                fmt_stata_num(lo, 11),
                                fmt_stata_num(hi, 11),
                            ));
                            b_vals.push(sd);
                            b_eqs.push(blk.label.clone());
                            b_names.push(lbl);
                            let mut g = vec![0.0; nb];
                            g[bi] = sd;
                            j_rows.push(g);
                        }
                    } else {
                        for j in 0..q.min(blk.b_indices.len()) {
                            let bi = blk.b_indices[j];
                            let lns = m.b[bi];
                            let se_lns = m.vcov[bi][bi].max(0.0).sqrt();
                            let sd = lns.exp();
                            let sd_se = sd * se_lns;
                            let lo = (lns - z_crit * se_lns).exp();
                            let hi = (lns + z_crit * se_lns).exp();
                            let lbl = format!("sd({})", blk.term_names.get(j).map(|s| s.as_str()).unwrap_or("_cons"));
                            out.push_str(&format!(
                                "{:>28} | {} {}   {} {}\n",
                                lbl,
                                fmt_stata_num(sd, 11),
                                fmt_stata_num(sd_se, 10),
                                fmt_stata_num(lo, 11),
                                fmt_stata_num(hi, 11),
                            ));
                            b_vals.push(sd);
                            b_eqs.push(blk.label.clone());
                            b_names.push(lbl);
                            let mut g = vec![0.0; nb];
                            g[bi] = sd;
                            j_rows.push(g);
                        }
                    }
                }
                ReCovType::Unstructured => {
                    for j in 0..q.min(blk.b_indices.len()) {
                        let bi = blk.b_indices[j];
                        let lns = m.b[bi];
                        let se_lns = m.vcov[bi][bi].max(0.0).sqrt();
                        let sd = lns.exp();
                        let sd_se = sd * se_lns;
                        let lo = (lns - z_crit * se_lns).exp();
                        let hi = (lns + z_crit * se_lns).exp();
                        let lbl = format!("sd({})", blk.term_names.get(j).map(|s| s.as_str()).unwrap_or("_cons"));
                        out.push_str(&format!(
                            "{:>28} | {} {}   {} {}\n",
                            lbl,
                            fmt_stata_num(sd, 11),
                            fmt_stata_num(sd_se, 10),
                            fmt_stata_num(lo, 11),
                            fmt_stata_num(hi, 11),
                        ));
                        b_vals.push(sd);
                        b_eqs.push(blk.label.clone());
                        b_names.push(lbl);
                        let mut g = vec![0.0; nb];
                        g[bi] = sd;
                        j_rows.push(g);
                    }
                    let mut k = q;
                    for i in 0..q {
                        for j in (i + 1)..q {
                            if k >= blk.b_indices.len() {
                                break;
                            }
                            let bi = blk.b_indices[k];
                            let atr = m.b[bi];
                            let se_atr = m.vcov[bi][bi].max(0.0).sqrt();
                            let rho = atr.tanh();
                            let rho_se = (1.0 - rho * rho) * se_atr;
                            let lo = (atr - z_crit * se_atr).tanh();
                            let hi = (atr + z_crit * se_atr).tanh();
                            let lbl = format!("corr({},{})", blk.term_names[i], blk.term_names[j]);
                            out.push_str(&format!(
                                "{:>28} | {} {}   {} {}\n",
                                lbl,
                                fmt_stata_num(rho, 11),
                                fmt_stata_num(rho_se, 10),
                                fmt_stata_num(lo, 11),
                                fmt_stata_num(hi, 11),
                            ));
                            b_vals.push(rho);
                            b_eqs.push(blk.label.clone());
                            b_names.push(lbl);
                            let mut g = vec![0.0; nb];
                            g[bi] = 1.0 - rho * rho;
                            j_rows.push(g);
                            k += 1;
                        }
                    }
                }
                ReCovType::Fixed(_) | ReCovType::Pattern(_) => {
                    for j in 0..q {
                        let sd = blk.cov_mat[j][j].max(0.0).sqrt();
                        let lbl = format!("sd({})", blk.term_names.get(j).map(|s| s.as_str()).unwrap_or("_cons"));
                        let (sd_se, lo, hi, mut g) = (0.0, sd, sd, vec![0.0; nb]);
                        let (sd_se, lo, hi) = if let Some(&bi) = blk.param_labels.iter().position(|p| p == &format!("var({})", blk.term_names.get(j).map(|s| s.as_str()).unwrap_or("_cons"))).and_then(|pi| blk.b_indices.get(pi)) {
                            let se_v = blk.param_ses.get(j).copied().unwrap_or(0.0);
                            if se_v > 0.0 && sd > 0.0 {
                                let s_se = se_v / (2.0 * sd);
                                let se_lns = m.vcov[bi][bi].max(0.0).sqrt();
                                g[bi] = sd;
                                (s_se, (m.b[bi] - z_crit * se_lns).exp(), (m.b[bi] + z_crit * se_lns).exp())
                            } else {
                                (sd_se, lo, hi)
                            }
                        } else {
                            (sd_se, lo, hi)
                        };
                        out.push_str(&format!(
                            "{:>28} | {} {}   {} {}\n",
                            lbl,
                            fmt_stata_num(sd, 11),
                            fmt_stata_num(sd_se, 10),
                            fmt_stata_num(lo, 11),
                            fmt_stata_num(hi, 11),
                        ));
                        b_vals.push(sd);
                        b_eqs.push(blk.label.clone());
                        b_names.push(lbl);
                        j_rows.push(g);
                    }
                    for i in 0..q {
                        for j in (i + 1)..q {
                            if blk.cov_mat[i][j].abs() > 1e-12 {
                                let sd_i = blk.cov_mat[i][i].max(0.0).sqrt();
                                let sd_j = blk.cov_mat[j][j].max(0.0).sqrt();
                                let rho = if sd_i > 0.0 && sd_j > 0.0 {
                                    (blk.cov_mat[i][j] / (sd_i * sd_j)).clamp(-1.0, 1.0)
                                } else {
                                    0.0
                                };
                                let ti = blk.term_names.get(i).map(|s| s.as_str()).unwrap_or("_cons");
                                let tj = blk.term_names.get(j).map(|s| s.as_str()).unwrap_or("_cons");
                                let lbl = format!("corr({ti},{tj})");
                                out.push_str(&format!(
                                    "{:>28} | {} {}   {} {}\n",
                                    lbl,
                                    fmt_stata_num(rho, 11),
                                    fmt_stata_num(0.0, 10),
                                    fmt_stata_num(rho, 11),
                                    fmt_stata_num(rho, 11),
                                ));
                                b_vals.push(rho);
                                b_eqs.push(blk.label.clone());
                                b_names.push(lbl);
                                j_rows.push(vec![0.0; nb]);
                            }
                        }
                    }
                }
            }
        }
    }

    if let Some(ref res) = m.resid {
        for i in 0..res.param_labels.len() {
            let lbl = &res.param_labels[i];
            let est = res.param_ests[i];
            let se = res.param_ses[i];
            let lo = res.param_ci_lo[i];
            let hi = res.param_ci_hi[i];
            if !show_var && lbl.starts_with("var(") {
                let bi = res.b_indices.get(i).copied();
                let (sd, sd_se, sd_lo, sd_hi) = if let Some(b_i) = bi {
                    let lns = m.b[b_i];
                    let se_lns = m.vcov[b_i][b_i].max(0.0).sqrt();
                    let s = lns.exp();
                    (
                        s,
                        s * se_lns,
                        (lns - z_crit * se_lns).exp(),
                        (lns + z_crit * se_lns).exp(),
                    )
                } else {
                    let s = est.max(0.0).sqrt();
                    let s_se = if s > 0.0 { se / (2.0 * s) } else { 0.0 };
                    (s, s_se, lo.max(0.0).sqrt(), hi.max(0.0).sqrt())
                };
                let sd_lbl = lbl.replacen("var(", "sd(", 1);
                out.push_str(&format!(
                    "{:>28} | {} {}   {} {}\n",
                    sd_lbl,
                    fmt_stata_num(sd, 11),
                    fmt_stata_num(sd_se, 10),
                    fmt_stata_num(sd_lo, 11),
                    fmt_stata_num(sd_hi, 11),
                ));
                b_vals.push(sd);
                b_eqs.push("Residual".to_string());
                b_names.push(sd_lbl);
                let mut g = vec![0.0; nb];
                if let Some(b_i) = bi {
                    g[b_i] = sd;
                }
                j_rows.push(g);
            } else {
                out.push_str(&format!(
                    "{:>28} | {} {}   {} {}\n",
                    lbl,
                    fmt_stata_num(est, 11),
                    fmt_stata_num(se, 10),
                    fmt_stata_num(lo, 11),
                    fmt_stata_num(hi, 11),
                ));
                b_vals.push(est);
                b_eqs.push("Residual".to_string());
                b_names.push(lbl.clone());
                let mut g = vec![0.0; nb];
                if let Some(&b_i) = res.b_indices.get(i) {
                    if lbl.starts_with("var(") {
                        g[b_i] = 2.0 * est;
                    } else {
                        let se_b = m.vcov[b_i][b_i].max(0.0).sqrt();
                        if se_b > 1e-15 {
                            g[b_i] = se / se_b;
                        }
                    }
                }
                j_rows.push(g);
            }
        }
    }
    out.push_str("--------------------------------------------------------------------------------\n");

    let mut r_mats = HashMap::new();
    let k = b_vals.len();
    // Full delta-method covariance matrix: V_sd = J * m.vcov * J^T (preserves off-diagonals).
    let mut jv = vec![vec![0.0; nb]; k];
    for a in 0..k {
        for q_i in 0..nb {
            let mut s = 0.0;
            for p_i in 0..nb {
                let g = j_rows[a][p_i];
                if g != 0.0 {
                    s += g * m.vcov[p_i][q_i];
                }
            }
            jv[a][q_i] = s;
        }
    }
    let mut v_data = vec![0.0; k * k];
    for a in 0..k {
        for b in a..k {
            let mut s = 0.0;
            for q_i in 0..nb {
                let g = j_rows[b][q_i];
                if g != 0.0 {
                    s += jv[a][q_i] * g;
                }
            }
            v_data[a * k + b] = s;
            v_data[b * k + a] = s;
        }
    }
    let b_mat = Matrix::from_vec_row(b_vals, b_eqs.clone(), b_names.clone());
    let v_mat = Matrix {
        rows: k,
        cols: k,
        data: v_data,
        row_names: b_names.clone(),
        col_names: b_names,
        row_eqs: b_eqs.clone(),
        col_eqs: b_eqs,
    };
    r_mats.insert("b".to_string(), b_mat.clone());
    r_mats.insert("V".to_string(), v_mat.clone());

    let post_opt = if do_post { Some((b_mat, v_mat)) } else { None };
    (out, HashMap::new(), r_mats, post_opt)
}

/// `estat df [, method(methods) post eim oim]`
pub fn exec_estat_df(
    m: &mut MeFittedModel,
    opts_str: &str,
) -> Result<(String, HashMap<String, Cell>, HashMap<String, Matrix>, bool), String> {
    if m.cmd != MeCommand::Mixed || !m.reml {
        return Err(rc_err(321, "estat df requires REML estimation after mixed"));
    }
    let mut methods: Vec<DfMethod> = Vec::new();
    let mut do_post = false;
    for opt in split_option_tokens(opts_str) {
        let low = opt.trim().to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["method", "meth", "m"]) {
            for tok in inner.split_whitespace() {
                let dm = DfMethod::from_name(tok)
                    .ok_or_else(|| rc_err(198, format!("dfmethod({tok}) not allowed")))?;
                methods.push(dm);
            }
        } else if low == "post" {
            do_post = true;
        } else if low == "eim" || low == "oim" {
            // accepted
        }
    }
    if methods.is_empty() {
        methods.push(m.df_method.unwrap_or(DfMethod::Residual));
    }
    if do_post && methods.len() > 1 {
        return Err(rc_err(198, "post may only be used with a single DF method"));
    }

    let p = m.k_f;
    let mut cols: Vec<(DfMethod, Vec<f64>, Option<Vec<Vec<f64>>>, Option<f64>, Option<f64>)> =
        Vec::new();
    for dm in &methods {
        let (dfv, vkr, fstat, ddfm) = compute_df_for_method(m, *dm)
            .ok_or_else(|| rc_err(301, "could not compute degrees of freedom"))?;
        cols.push((*dm, dfv, vkr, fstat, ddfm));
    }

    let mut out = String::new();
    out.push_str("\nDegrees of freedom\n\n");
    out.push_str(&format!("{:>14} |", m.depvars.first().map(|s| s.as_str()).unwrap_or("")));
    for (dm, ..) in &cols {
        out.push_str(&format!(" {:>14}", dm.title()));
    }
    out.push('\n');
    out.push_str("---------------+");
    for _ in &cols {
        out.push_str("---------------");
    }
    out.push('\n');

    let mut mat_data = vec![0.0; p * cols.len()];
    let mut act_names = Vec::new();
    for j in 0..p {
        let nm = m.b_names.get(j).map(|s| s.as_str()).unwrap_or("");
        act_names.push(nm.to_string());
        out.push_str(&format!("{:>14} |", nm));
        for (c_idx, (_, dfv, ..)) in cols.iter().enumerate() {
            let v = dfv.get(j).copied().unwrap_or(f64::NAN);
            mat_data[j * cols.len() + c_idx] = v;
            out.push_str(&format!(" {:>14.5}", v));
        }
        out.push('\n');
    }
    out.push_str("---------------+");
    for _ in &cols {
        out.push_str("---------------");
    }
    out.push('\n');

    let col_names: Vec<String> = cols.iter().map(|(dm, ..)| dm.as_str().to_string()).collect();
    let mut r_mats = HashMap::new();
    r_mats.insert(
        "df".to_string(),
        Matrix {
            rows: p,
            cols: cols.len(),
            data: mat_data,
            row_names: act_names,
            col_names,
            row_eqs: vec![String::new(); p],
            col_eqs: vec![String::new(); cols.len()],
        },
    );

    if do_post {
        let (dm, dfv, vkr, fstat, ddfm) = cols.into_iter().next().unwrap();
        let dmin = dfv.iter().copied().fold(f64::INFINITY, f64::min);
        let dmax = dfv.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let davg = if !dfv.is_empty() {
            dfv.iter().sum::<f64>() / dfv.len() as f64
        } else {
            0.0
        };
        m.df_method = Some(dm);
        m.df_vec = Some(dfv);
        m.df_min = Some(dmin);
        m.df_avg = Some(davg);
        m.df_max = Some(dmax);
        m.v_kr = vkr;
        m.f_stat = fstat;
        m.ddf_m = ddfm;
        if let (Some(fv), Some(dd)) = (fstat, ddfm) {
            m.p_model = Some(f_sf(fv, m.df_m, dd));
        }
    }

    Ok((out, HashMap::new(), r_mats, do_post))
}

/// `estat wcorrelation [, at(var=val) all covariance list nosort format(%fmt)]`
pub fn exec_estat_wcorrelation(
    m: &MeFittedModel,
    dataset: &Dataset,
    opts_str: &str,
) -> Result<(String, HashMap<String, Cell>, HashMap<String, Matrix>), String> {
    let mut show_cov = false;
    let mut show_list = false;
    let mut show_all = false;
    let mut fmt_str: Option<String> = None;
    let mut at_val: Option<(String, String)> = None;

    for opt in split_option_tokens(opts_str) {
        let low = opt.trim().to_ascii_lowercase();
        if "covariance".starts_with(&low) && low.len() >= 3 {
            show_cov = true;
        } else if low == "list" {
            show_list = true;
        } else if low == "all" {
            show_all = true;
        } else if let Some(f) = parse_paren_option(&opt, &["format", "fmt"]) {
            fmt_str = Some(f.trim().to_string());
        } else if let Some(a) = parse_paren_option(&opt, &["at"]) {
            if let Some((k, v)) = a.split_once('=') {
                at_val = Some((k.trim().to_string(), v.trim().to_string()));
            }
        }
    }

    let cache = m
        .mixed_cache
        .as_ref()
        .ok_or_else(|| rc_err(321, "estat wcorrelation requires a preceding mixed model"))?;

    let target_indices: Vec<usize> = if show_all {
        (0..cache.clusters.len()).collect()
    } else if let Some((_, ref val_s)) = at_val {
        let pos = cache
            .clusters
            .iter()
            .position(|cl| {
                cl.id_label == *val_s
                    || cl.id_num.is_some_and(|n| {
                        val_s
                            .parse::<f64>()
                            .is_ok_and(|tv| (n - tv).abs() < 1e-9)
                    })
            })
            .ok_or_else(|| rc_err(198, format!("group {val_s} not found")))?;
        vec![pos]
    } else {
        vec![0]
    };

    let mut out = String::new();
    let mut r_mats = HashMap::new();
    let lvl_name = &cache.top_level_var;

    for ci in target_indices {
        let (id_lbl, ds_rows, cov) = compute_cluster_wcov(m, ci)
            .ok_or_else(|| rc_err(321, "could not compute within-cluster covariance"))?;
        let n = cov.len();
        let sds: Vec<f64> = (0..n).map(|i| cov[i][i].max(0.0).sqrt()).collect();
        let mut corr = vec![0.0; n * n];
        let mut cov_flat = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                cov_flat[i * n + j] = cov[i][j];
                let d = sds[i] * sds[j];
                corr[i * n + j] = if d > 0.0 {
                    cov[i][j] / d
                } else if i == j {
                    1.0
                } else {
                    0.0
                };
            }
        }

        if show_cov {
            out.push_str(&format!("\nCovariances for {lvl_name} = {id_lbl}:\n\n"));
        } else {
            out.push_str(&format!(
                "\nStandard deviations and correlations for {lvl_name} = {id_lbl}:\n\n"
            ));
            out.push_str(&format!("{:>6}", "sd"));
            for &sd in &sds {
                out.push_str(&format!(" {}", fmt_with_stata_fmt(sd, fmt_str.as_deref())));
            }
            out.push_str("\n\n");
        }

        for i in 0..n {
            out.push_str(&format!("{:>6}", i + 1));
            for j in 0..=i {
                let val = if show_cov {
                    cov[i][j]
                } else {
                    corr[i * n + j]
                };
                out.push_str(&format!(" {}", fmt_with_stata_fmt(val, fmt_str.as_deref())));
            }
            out.push('\n');
        }

        if show_list {
            out.push_str("\nData:\n");
            let dep_col = m.depvar_cols[0];
            out.push_str(&format!("{:>6} {:>10} {:>10}\n", "obs", lvl_name, m.depvars[0]));
            for (k, &dr) in ds_rows.iter().enumerate() {
                let yv = dataset.rows[dr][dep_col].as_number().unwrap_or(f64::NAN);
                out.push_str(&format!("{:>6} {:>10} {:>10.4}\n", k + 1, id_lbl, yv));
            }
        }

        let obs_names: Vec<String> = (1..=n).map(|i| format!("c{i}")).collect();
        r_mats.insert(
            "sd".to_string(),
            Matrix::from_vec_row(sds, vec![String::new(); n], obs_names.clone()),
        );
        r_mats.insert(
            "Cov".to_string(),
            Matrix {
                rows: n,
                cols: n,
                data: cov_flat,
                row_names: obs_names.clone(),
                col_names: obs_names.clone(),
                row_eqs: vec![String::new(); n],
                col_eqs: vec![String::new(); n],
            },
        );
        r_mats.insert(
            "Corr".to_string(),
            Matrix {
                rows: n,
                cols: n,
                data: corr,
                row_names: obs_names.clone(),
                col_names: obs_names,
                row_eqs: vec![String::new(); n],
                col_eqs: vec![String::new(); n],
            },
        );
    }

    Ok((out, HashMap::new(), r_mats))
}
