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
use super::mixed::{compute_cluster_g, compute_cluster_wcov, compute_df_for_method};
use super::{
    DfMethod, MeCommand, MeFamily, MeFittedModel, MeLink, MeVce, ReCovResult, ReCovType,
    ResidualCovType,
};

fn lookup_re_diag_b_idx(
    m: &MeFittedModel,
    blk_idx: usize,
    blk: &ReCovResult,
    diag_pos: usize,
) -> Option<usize> {
    match &blk.cov_type {
        ReCovType::Identity | ReCovType::Exchangeable => blk.b_indices.first().copied(),
        ReCovType::Independent | ReCovType::Unstructured => blk.b_indices.get(diag_pos).copied(),
        ReCovType::Fixed(_) | ReCovType::Pattern(_) => {
            let lay = m.mixed_cache.as_ref()?.re_layouts.get(blk_idx)?;
            let code = lay.pattern_mat.as_ref()?.get(diag_pos)?.get(diag_pos).copied()?;
            let pi = lay.pattern_map.iter().position(|&c| c == code)?;
            blk.b_indices.get(pi).copied()
        }
    }
}

fn lookup_re_pattern_cov_b_idx(
    m: &MeFittedModel,
    blk_idx: usize,
    blk: &ReCovResult,
    r: usize,
    c: usize,
) -> Option<(usize, bool)> {
    let lay = m.mixed_cache.as_ref()?.re_layouts.get(blk_idx)?;
    let pm = lay.pattern_mat.as_ref()?;
    let code = pm.get(r)?.get(c).copied()?;
    if code == 0 {
        return None;
    }
    let pi = lay.pattern_map.iter().position(|&cd| cd == code)?;
    let bi = blk.b_indices.get(pi).copied()?;
    let is_diag = code > 0 && (0..pm.len()).any(|d| pm[d][d] == code);
    Some((bi, is_diag))
}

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
    opts_str: &str,
    quiet: bool,
) -> Result<(String, HashMap<String, Cell>, HashMap<String, Matrix>), String> {
    if !opts_str.trim().is_empty() {
        return Err(rc_err(198, format!("option {} not allowed", opts_str.trim())));
    }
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
    Ok((out, r_scalars, r_mats))
}

/// `estat icc [, level(#)]`
pub fn exec_estat_icc(
    m: &MeFittedModel,
    opts_str: &str,
) -> Result<(String, HashMap<String, Cell>, HashMap<String, Matrix>), String> {
    let mut level = m.level;
    for opt in split_option_tokens(opts_str) {
        if let Some(v) = parse_paren_option(&opt, &["level", "l"]) {
            let lv = v
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid level({v})")))?;
            if !(10.0..=99.99).contains(&lv) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            level = lv;
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    if m.cmd == MeCommand::Menl {
        return Err(rc_err(321, "estat icc not allowed after menl"));
    }
    if m.is_crossed {
        return Err(rc_err(321, "estat icc not allowed after crossed-effects models"));
    }
    if let Some(ref res) = m.resid {
        if res.spec.cov_type != ResidualCovType::Independent || res.spec.by_var.is_some() {
            return Err(rc_err(
                321,
                "estat icc not allowed with correlated or heteroskedastic residuals",
            ));
        }
    }
    if m.family == MeFamily::Binomial {
        let is_bern_trial = m.glmm_cache.as_ref().is_some_and(|c| {
            c.binomial_col.is_none() && c.binomial_const.is_some_and(|n| (n - 1.0).abs() < 1e-12)
        }) || (m.glmm_cache.is_none()
            && m.binomial_const.is_some_and(|n| (n - 1.0).abs() < 1e-12));
        if !is_bern_trial {
            return Err(rc_err(
                321,
                "estat icc not allowed after binomial models with n > 1",
            ));
        }
    }
    let alpha = (100.0 - level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let level_lbl = if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level:.1}")
    };

    let find_var_e_b_idx = |res: &crate::me::MeResidualResult| -> Option<usize> {
        res.param_labels
            .iter()
            .position(|l| l.starts_with("var("))
            .and_then(|i| res.b_indices.get(i).copied())
            .or_else(|| res.b_indices.first().copied())
    };

    // Level-1 variance depending on family/link
    let (var_e, var_e_b_idx) = match m.cmd {
        MeCommand::Mixed | MeCommand::Metobit | MeCommand::Meintreg => {
            let v = m
                .resid
                .as_ref()
                .and_then(|r| r.sigma2.first().copied())
                .ok_or_else(|| rc_err(321, "estat icc requires residual variance"))?;
            let bi = m.resid.as_ref().and_then(find_var_e_b_idx);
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
                let bi = m.resid.as_ref().and_then(find_var_e_b_idx);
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

    // Collect random-intercept variance at each hierarchy level (ordered topmost to bottommost)
    struct IccLevel {
        name: String,
        total_var: f64,
        has_intercept: bool,
        terms: Vec<(Option<usize>, f64)>,
    }
    let n_lvls = m.ivars.len();
    let mut levels: Vec<IccLevel> = m
        .ivars
        .iter()
        .map(|nm| IccLevel {
            name: nm.clone(),
            total_var: 0.0,
            has_intercept: false,
            terms: Vec::new(),
        })
        .collect();
    for (blk_idx, blk) in m.re_covs.iter().enumerate() {
        let lvl_idx = blk.hierarchy_idx;
        if let Some(pos) = blk.term_names.iter().position(|t| t == "_cons") {
            let v = blk.cov_mat[pos][pos];
            let bi = lookup_re_diag_b_idx(m, blk_idx, blk, pos);
            if let Some(lv) = levels.get_mut(lvl_idx) {
                lv.has_intercept = true;
                lv.total_var += v;
                lv.terms.push((bi, v));
            }
        } else if blk.is_r_factor {
            let v = blk.cov_mat[0][0];
            let bi = lookup_re_diag_b_idx(m, blk_idx, blk, 0);
            if let Some(lv) = levels.get_mut(lvl_idx) {
                lv.has_intercept = true;
                lv.total_var += v;
                lv.terms.push((bi, v));
            }
        }
    }
    if levels.is_empty() {
        return Err(rc_err(321, "estat icc requires at least one random intercept"));
    }
    for lv in &levels {
        if !lv.has_intercept {
            return Err(rc_err(
                321,
                format!("estat icc not allowed when level '{}' omits constant", lv.name),
            ));
        }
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

    let total_var: f64 = levels.iter().map(|lv| lv.total_var).sum::<f64>() + var_e;
    let k = levels.len();
    let mut r_scalars = HashMap::new();
    let mut r_mats = HashMap::new();
    r_scalars.insert("level".to_string(), Cell::Number(level));

    // Cumulative variance indices from topmost (0) down to level idx (inclusive)
    for idx in 0..k {
        let num: f64 = levels[..=idx].iter().map(|lv| lv.total_var).sum();
        let icc = if total_var > 0.0 { num / total_var } else { 0.0 };

        // Delta method wrt estimation-metric log-SD parameters (d(var)/d(lns) = 2*var)
        let mut grad = vec![0.0; m.b.len()];
        for (j, lv) in levels.iter().enumerate() {
            let d_icc_d_vj = if j <= idx {
                (total_var - num) / (total_var * total_var)
            } else {
                -num / (total_var * total_var)
            };
            for &(bi_opt, vj) in &lv.terms {
                if let Some(bi) = bi_opt {
                    grad[bi] += d_icc_d_vj * 2.0 * vj;
                }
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
            levels[0].name.clone()
        } else {
            let cond = levels[..idx]
                .iter()
                .rev()
                .map(|lv| lv.name.as_str())
                .collect::<Vec<_>>()
                .join(",");
            format!("{}|{cond}", levels[idx].name)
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
        r_mats.insert(
            format!("ci{stata_lvl}"),
            Matrix {
                rows: 1,
                cols: 2,
                data: vec![ci_lo, ci_hi],
                row_names: vec!["r1".to_string()],
                col_names: vec!["ll".to_string(), "ul".to_string()],
                row_eqs: vec![String::new()],
                col_eqs: vec![String::new(); 2],
            },
        );
        if idx == 0 {
            r_scalars.insert("icc".to_string(), Cell::Number(icc));
        }
    }
    let _ = n_lvls;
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
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }

    let mut out = String::new();
    let mut r_scalars = HashMap::new();
    let mut r_mats = HashMap::new();
    let mut matched = 0usize;

    // Group same-level RE blocks (same hierarchy_idx and label) into block-diagonal matrices
    struct GroupedCov<'a> {
        label: String,
        level_var: String,
        blocks: Vec<&'a ReCovResult>,
    }
    let mut groups: Vec<GroupedCov<'_>> = Vec::new();
    for blk in &m.re_covs {
        if let Some(existing) = groups
            .iter_mut()
            .find(|g| g.blocks[0].hierarchy_idx == blk.hierarchy_idx && g.label == blk.label)
        {
            existing.blocks.push(blk);
        } else {
            groups.push(GroupedCov {
                label: blk.label.clone(),
                level_var: blk.level_var.clone(),
                blocks: vec![blk],
            });
        }
    }
    let k_total = groups.len();

    for (idx, grp) in groups.iter().enumerate() {
        if let Some(ref rl) = relevel {
            if !grp.level_var.eq_ignore_ascii_case(rl) && !grp.label.eq_ignore_ascii_case(rl) {
                continue;
            }
        }
        matched += 1;
        let q: usize = grp.blocks.iter().map(|b| b.cov_mat.len()).sum();
        let mut disp_names: Vec<String> = Vec::with_capacity(q);
        let mut full_cov = vec![vec![0.0; q]; q];
        let mut off = 0usize;
        for blk in &grp.blocks {
            let qb = blk.cov_mat.len();
            if blk.term_names.len() == qb {
                disp_names.extend(blk.term_names.iter().cloned());
            } else {
                let base = blk.term_names.first().map(|s| s.as_str()).unwrap_or("r");
                for k in 1..=qb {
                    disp_names.push(format!("{base}_{k}"));
                }
            }
            for i in 0..qb {
                for j in 0..qb {
                    full_cov[off + i][off + j] = blk.cov_mat[i][j];
                }
            }
            off += qb;
        }
        let mut mat_data = vec![0.0; q * q];
        let kind_lbl = if show_corr {
            "correlation"
        } else {
            "covariance"
        };
        out.push('\n');
        out.push_str(&format!(
            "Random-effects {kind_lbl} matrix for level {}\n\n",
            grp.label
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
                    let denom = (full_cov[i][i] * full_cov[j][j]).max(0.0).sqrt();
                    if denom > 0.0 {
                        full_cov[i][j] / denom
                    } else if i == j {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    full_cov[i][j]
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

/// `estat sd [, variance level(#) verbose post coeflegend]`
pub fn exec_estat_sd(
    m: &MeFittedModel,
    opts_str: &str,
) -> Result<
    (
        String,
        HashMap<String, Cell>,
        HashMap<String, Matrix>,
        Option<(Matrix, Matrix)>,
    ),
    String,
> {
    let mut show_var = false;
    let mut do_post = false;
    let mut coeflegend = false;
    let mut level = m.level;
    for opt in split_option_tokens(opts_str) {
        let low = opt.trim().to_ascii_lowercase();
        if "variance".starts_with(&low) && low.len() >= 3 {
            show_var = true;
        } else if low == "post" {
            do_post = true;
        } else if low == "coeflegend" || low == "coefl" {
            coeflegend = true;
        } else if let Some(v) = parse_paren_option(&opt, &["level", "lev", "l"]) {
            let lv = v
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid level({v})")))?;
            if !lv.is_finite() || !(10.0..=99.99).contains(&lv) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            level = lv;
        } else if "verbose".starts_with(&low) && low.len() >= 4 {
            // accepted
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }

    let alpha = (100.0 - level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let level_lbl = if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level:.1}")
    };

    let mut out = String::new();
    out.push('\n');
    if coeflegend {
        out.push_str("  Random-effects parameters  |   Estimate  Legend\n");
    } else {
        out.push_str(&format!(
            "  Random-effects parameters  |   Estimate   Std. err.     [{}% conf. interval]\n",
            level_lbl
        ));
    }
    out.push_str("-----------------------------+--------------------------------------------------\n");

    let push_sd_row = |out: &mut String, eq: &str, lbl: &str, est: f64, se: f64, lo: f64, hi: f64| {
        if coeflegend {
            out.push_str(&format!(
                "{:>28} | {}  _b[{eq}:{lbl}]\n",
                lbl,
                fmt_stata_num(est, 11),
            ));
        } else {
            out.push_str(&format!(
                "{:>28} | {} {}   {} {}\n",
                lbl,
                fmt_stata_num(est, 11),
                fmt_stata_num(se, 10),
                fmt_stata_num(lo, 11),
                fmt_stata_num(hi, 11),
            ));
        }
    };

    let mut b_vals = Vec::new();
    let mut b_eqs = Vec::new();
    let mut b_names = Vec::new();
    let mut j_rows: Vec<Vec<f64>> = Vec::new();
    let nb = m.b.len();

    for (blk_idx, blk) in m.re_covs.iter().enumerate() {
        out.push_str(&format!("{}: {}\n", blk.label, blk.cov_type.label()));
        let q = blk.cov_mat.len();
        if show_var {
            for i in 0..blk.param_labels.len() {
                let lbl = &blk.param_labels[i];
                let est = blk.param_ests[i];
                let se = blk.param_ses[i];
                let (lo, hi) = if !se.is_finite() {
                    (blk.param_ci_lo[i], blk.param_ci_hi[i])
                } else if let Some(&bi) = blk.b_indices.get(i) {
                    let bv = m.b[bi];
                    let se_b = m.vcov[bi][bi].max(0.0).sqrt();
                    let ll = lbl.to_ascii_lowercase();
                    if ll.starts_with("var(") && se_b > 0.0 {
                        ((2.0 * (bv - z_crit * se_b)).exp(), (2.0 * (bv + z_crit * se_b)).exp())
                    } else {
                        (est - z_crit * se, est + z_crit * se)
                    }
                } else {
                    (est - z_crit * se, est + z_crit * se)
                };
                push_sd_row(&mut out, &blk.label, lbl, est, se, lo, hi);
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
                    ReCovType::Fixed(_) | ReCovType::Pattern(_) => {
                        if let Some(j) = lbl
                            .strip_prefix("var(")
                            .and_then(|s| s.strip_suffix(')'))
                            .and_then(|tn| blk.term_names.iter().position(|t| t == tn))
                        {
                            if let Some(bi) = lookup_re_diag_b_idx(m, blk_idx, blk, j) {
                                g[bi] = 2.0 * est;
                            }
                        } else if let Some(inner) = lbl
                            .strip_prefix("cov(")
                            .and_then(|s| s.strip_suffix(')'))
                        {
                            if let Some((t1, t2)) = inner.split_once(',') {
                                if let (Some(ri), Some(ci)) = (
                                    blk.term_names.iter().position(|t| t == t1),
                                    blk.term_names.iter().position(|t| t == t2),
                                ) {
                                    if let Some((bi, is_diag)) =
                                        lookup_re_pattern_cov_b_idx(m, blk_idx, blk, ri, ci)
                                    {
                                        g[bi] = if is_diag { 2.0 * est } else { 1.0 };
                                    }
                                }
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
                        push_sd_row(&mut out, &blk.label, &lbl, sd, sd_se, lo, hi);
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
                            push_sd_row(&mut out, &blk.label, &lbl, sd, sd_se, lo, hi);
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
                            push_sd_row(&mut out, &blk.label, &c_lbl, rho, rho_se, c_lo, c_hi);
                            b_vals.push(rho);
                            b_eqs.push(blk.label.clone());
                            b_names.push(c_lbl);
                            let mut g2 = vec![0.0; nb];
                            g2[bi_atr] = 1.0 - rho * rho;
                            j_rows.push(g2);
                        } else {
                            for tn in &blk.term_names {
                                let lbl = format!("sd({tn})");
                                push_sd_row(&mut out, &blk.label, &lbl, sd, sd_se, lo, hi);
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
                                    push_sd_row(&mut out, &blk.label, &lbl, rho, rho_se, c_lo, c_hi);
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
                            push_sd_row(&mut out, &blk.label, &lbl, sd, sd_se, lo, hi);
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
                            push_sd_row(&mut out, &blk.label, &lbl, sd, sd_se, lo, hi);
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
                        push_sd_row(&mut out, &blk.label, &lbl, sd, sd_se, lo, hi);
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
                            push_sd_row(&mut out, &blk.label, &lbl, rho, rho_se, lo, hi);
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
                        let (sd_se, lo, hi) = if let Some(bi) = lookup_re_diag_b_idx(m, blk_idx, blk, j) {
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
                        push_sd_row(&mut out, &blk.label, &lbl, sd, sd_se, lo, hi);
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
                                push_sd_row(&mut out, &blk.label, &lbl, rho, 0.0, rho, rho);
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
            if !show_var && (lbl.starts_with("var(") || lbl == "sigma2") {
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
                let sd_lbl = if lbl == "sigma2" {
                    "sigma".to_string()
                } else {
                    lbl.replacen("var(", "sd(", 1)
                };
                push_sd_row(&mut out, "Residual", &sd_lbl, sd, sd_se, sd_lo, sd_hi);
                b_vals.push(sd);
                b_eqs.push("Residual".to_string());
                b_names.push(sd_lbl);
                let mut g = vec![0.0; nb];
                if let Some(b_i) = bi {
                    g[b_i] = sd;
                }
                j_rows.push(g);
            } else {
                let bi_opt = res.b_indices.get(i).copied();
                let (r_lo, r_hi) = if !se.is_finite() {
                    (lo, hi)
                } else if let Some(b_i) = bi_opt {
                    let bv = m.b[b_i];
                    let se_b = m.vcov[b_i][b_i].max(0.0).sqrt();
                    let bn = m.b_names.get(b_i).map(|s| s.as_str()).unwrap_or("").to_ascii_lowercase();
                    let ll = lbl.to_ascii_lowercase();
                    if se_b > 0.0 {
                        if ll.starts_with("var(") || ll == "sigma2" {
                            ((2.0 * (bv - z_crit * se_b)).exp(), (2.0 * (bv + z_crit * se_b)).exp())
                        } else if ll == "const" || ll == "phi" || ll == "range" || bn.starts_with("ln") {
                            ((bv - z_crit * se_b).exp(), (bv + z_crit * se_b).exp())
                        } else if bn == "logitrho" || bn == "logit" || (ll == "rho" && m.cmd == MeCommand::Mixed && matches!(res.spec.cov_type, ResidualCovType::Exponential | ResidualCovType::SpPower)) {
                            (1.0 / (1.0 + (-(bv - z_crit * se_b)).exp()), 1.0 / (1.0 + (-(bv + z_crit * se_b)).exp()))
                        } else if bn.starts_with("ath") || ll == "rho" || ll == "corr" {
                            ((bv - z_crit * se_b).tanh(), (bv + z_crit * se_b).tanh())
                        } else {
                            (bv - z_crit * se_b, bv + z_crit * se_b)
                        }
                    } else {
                        (est - z_crit * se, est + z_crit * se)
                    }
                } else {
                    (est - z_crit * se, est + z_crit * se)
                };
                push_sd_row(&mut out, "Residual", lbl, est, se, r_lo, r_hi);
                b_vals.push(est);
                b_eqs.push("Residual".to_string());
                b_names.push(lbl.clone());
                let mut g = vec![0.0; nb];
                if let Some(&b_i) = res.b_indices.get(i) {
                    if lbl.starts_with("var(") || lbl == "sigma2" {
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
    Ok((out, HashMap::new(), r_mats, post_opt))
}

/// `estat df [, method(methods) post eim oim]`
pub fn exec_estat_df(
    m: &mut MeFittedModel,
    opts_str: &str,
) -> Result<(String, HashMap<String, Cell>, HashMap<String, Matrix>, bool), String> {
    if m.cmd != MeCommand::Mixed || !m.reml {
        return Err(rc_err(321, "estat df requires REML estimation after mixed"));
    }
    if m.wtype.is_some() || !m.higher_weights.is_empty() || m.vce != MeVce::Oim {
        return Err(rc_err(
            321,
            "estat df not allowed with weights or vce(robust)/vce(cluster)",
        ));
    }
    let mut methods: Vec<DfMethod> = Vec::new();
    let mut do_post = false;
    let mut req_eim = false;
    let mut req_oim = false;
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
        } else if low == "eim" {
            req_eim = true;
        } else if low == "oim" {
            req_oim = true;
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    if req_eim && req_oim {
        return Err(rc_err(198, "may not specify both eim and oim"));
    }
    if methods.is_empty() {
        methods.push(m.df_method.unwrap_or(DfMethod::Residual));
    }
    if do_post && methods.len() > 1 {
        return Err(rc_err(198, "post may only be used with a single DF method"));
    }

    let prev_use_oim = m.df_use_oim;
    if req_oim {
        m.df_use_oim = true;
    } else if req_eim {
        m.df_use_oim = false;
    }

    let p = m.k_f;
    let mut cols: Vec<(DfMethod, Vec<f64>, Option<Vec<Vec<f64>>>, Option<f64>, Option<f64>)> =
        Vec::new();
    for dm in &methods {
        if *dm == DfMethod::Repeated {
            let n_named = m.ivars.iter().filter(|v| v.as_str() != "_all").count();
            if m.is_crossed || n_named != 1 {
                m.df_use_oim = prev_use_oim;
                return Err(rc_err(
                    198,
                    "dfmethod(repeated) is only allowed for two-level nested models",
                ));
            }
        }
        let Some(res) = compute_df_for_method(m, *dm) else {
            m.df_use_oim = prev_use_oim;
            return Err(rc_err(301, "could not compute degrees of freedom"));
        };
        cols.push((*dm, res.0, res.1, res.2, res.3));
    }
    if !do_post {
        m.df_use_oim = prev_use_oim;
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
        m.df_method = Some(dm);
        if !dfv.is_empty() {
            let dmin = dfv.iter().copied().fold(f64::INFINITY, f64::min);
            let dmax = dfv.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let davg = dfv.iter().sum::<f64>() / dfv.len() as f64;
            m.df_vec = Some(dfv);
            m.df_min = Some(dmin);
            m.df_avg = Some(davg);
            m.df_max = Some(dmax);
        } else {
            m.df_vec = None;
            m.df_min = None;
            m.df_avg = None;
            m.df_max = None;
        }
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
    if m.wtype.is_some() || !m.higher_weights.is_empty() || m.is_svy {
        return Err(rc_err(
            321,
            "estat wcorrelation not allowed with weights",
        ));
    }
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
        } else if low == "nosort" || low == "nosor" || low == "noso" || low == "nos" {
            // Observation order within clusters already follows cluster storage order.
        } else if let Some(f) = parse_paren_option(&opt, &["format", "fmt"]) {
            fmt_str = Some(f.trim().to_string());
        } else if let Some(a) = parse_paren_option(&opt, &["at"]) {
            if let Some((k, v)) = a.split_once('=') {
                at_val = Some((k.trim().to_string(), v.trim().to_string()));
            } else {
                return Err(rc_err(198, format!("invalid at({a})")));
            }
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }

    let cache = m
        .mixed_cache
        .as_ref()
        .ok_or_else(|| rc_err(321, "estat wcorrelation requires a preceding mixed model"))?;

    let target_indices: Vec<usize> = if show_all {
        (0..cache.clusters.len()).collect()
    } else if let Some((ref var_s, ref val_s)) = at_val {
        if !var_s.eq_ignore_ascii_case(&cache.top_level_var) {
            return Err(rc_err(
                198,
                format!("level variable '{var_s}' does not match '{}'", cache.top_level_var),
            ));
        }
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
        let (id_lbl, _ds_rows, cov) = compute_cluster_wcov(m, ci)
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
            let _ = dataset;
            out.push_str(&format!("{:>6} {:>10} {:>10}\n", "obs", lvl_name, m.depvars[0]));
            for (k, &yv) in cache.clusters[ci].y.iter().enumerate() {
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
        if let Some(g_mat) = compute_cluster_g(m, ci) {
            if g_mat.rows > 0 {
                r_mats.insert("G".to_string(), g_mat);
            }
        }
    }

    Ok((out, HashMap::new(), r_mats))
}
