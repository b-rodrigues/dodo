use std::collections::{BTreeSet, HashMap};

use crate::dataset::Dataset;
use crate::errors::rc_err;
use crate::regression::chi2_sf;
use crate::rng::Mt64;

use super::selection::{assign_folds, ensure_postselection_for_entry, fit_sub_lasso};
use super::solver::{
    filter_collinear_always, fit_postselection, invlogit, invert_matrix, normalize_weights,
    solve_linear_system,
};
use super::{
    dataset_depvar_checksum, InferenceMeta, LassoCmdKind, LassoFitConfig, LassoModel, LassoState,
    LassoTermSpec, PluginType, SubLasso,
};

type FitVceResult = (Vec<f64>, Vec<Vec<f64>>, Vec<f64>);

fn symmetrize_lower(mat: &mut [Vec<f64>]) {
    for a in 1..mat.len() {
        let (upper, lower) = mat.split_at_mut(a);
        let row_a = &mut lower[0];
        for (b, row_b) in upper.iter().enumerate() {
            row_a[b] = row_b[a];
        }
    }
}

/// Convert Stata factor term name like `1.q41` into sub-lasso label `1bn.q41`.
pub fn voi_sublasso_label(name: &str) -> String {
    if name.contains('#') {
        return name
            .split('#')
            .map(voi_sublasso_label)
            .collect::<Vec<_>>()
            .join("#");
    }
    if let Some((pfx, rest)) = name.split_once('.') {
        if pfx.parse::<f64>().is_ok() && !pfx.ends_with("bn") {
            return format!("{pfx}bn.{rest}");
        }
    }
    name.to_string()
}

fn strip_bn_level(term: &str) -> String {
    if term.contains('#') {
        return term
            .split('#')
            .map(strip_bn_level)
            .collect::<Vec<_>>()
            .join("#");
    }
    if let Some((pfx, rest)) = term.split_once('.') {
        if let Some(num) = pfx.strip_suffix("bn") {
            if num.parse::<f64>().is_ok() {
                return format!("{num}.{rest}");
            }
        }
    }
    term.to_string()
}

/// Return match specificity for a `lasso()`/`sqrtlasso()` pattern against a sub-lasso `(label, raw_var)`.
/// Higher is more specific: 3 = exact label or raw var, 2 = factor stem (`q41`/`i.q41`), 1 = wildcard.
pub fn pattern_specificity(pat: &str, label: &str, raw_var: &str) -> Option<u8> {
    let pl = pat.trim().to_ascii_lowercase();
    let ll = label.to_ascii_lowercase();
    let rl = raw_var.to_ascii_lowercase();
    if pl == "*" || pl == "all" {
        return Some(1);
    }
    if pl == ll || pl == rl {
        return Some(3);
    }
    if !rl.starts_with("pred(") {
        if pl == voi_sublasso_label(&rl).to_ascii_lowercase() {
            return Some(3);
        }
        // Match factor stem (`q41` or `i.q41`) for factor level VOIs and exogenous IV `pred(lvl.var)`
        // (never matching endogenous `pred(...)` where `raw_var` itself starts with `pred(`).
        if !rl.contains('#') {
            if let Some((pfx, stem)) = rl.split_once('.') {
                if pfx.parse::<f64>().is_ok() && (pl == stem || pl == format!("i.{stem}")) {
                    return Some(2);
                }
            }
        }
    }
    if let (Some(p_inner), Some(l_inner)) = (
        pl.strip_prefix("pred(").and_then(|s| s.strip_suffix(')')),
        ll.strip_prefix("pred(").and_then(|s| s.strip_suffix(')')),
    ) {
        let p_in = p_inner.trim();
        let l_in = l_inner.trim();
        let l_plain = strip_bn_level(l_in);
        if p_in == l_in || p_in == rl || p_in == l_plain {
            return Some(3);
        }
        if !l_plain.contains('#') {
            if let Some((pfx, stem)) = l_plain.split_once('.') {
                if pfx.parse::<f64>().is_ok() && (p_in == stem || p_in == format!("i.{stem}")) {
                    return Some(2);
                }
            }
        }
    }
    None
}

/// Filter selected controls collinear with `[1, voi_cols]` before unregularized GLM refits.
/// Returns `(x_glm, kept_ctrl_indices)` where `x_glm` starts with `voi_cols`.
fn filter_glm_controls(
    voi_cols: &[Vec<f64>],
    ctrl_cols: &[Vec<f64>],
    n: usize,
) -> (Vec<Vec<f64>>, Vec<usize>) {
    let mut x_glm = voi_cols.to_vec();
    let mut check = voi_cols.to_vec();
    let base_len = check.len();
    check.extend(ctrl_cols.iter().cloned());
    let (keep, _) = filter_collinear_always(&check, n, false);
    let mut kept_ctrl_indices = Vec::new();
    for ki in keep {
        if ki >= base_len {
            let orig = ki - base_len;
            x_glm.push(check[ki].clone());
            kept_ctrl_indices.push(orig);
        }
    }
    (x_glm, kept_ctrl_indices)
}

fn find_cfg_for(
    label: &str,
    raw_var: &str,
    global: &LassoFitConfig,
    per_var: &[(String, LassoFitConfig)],
) -> LassoFitConfig {
    let mut best: Option<(u8, &LassoFitConfig)> = None;
    for (pat, cfg) in per_var {
        if let Some(spec) = pattern_specificity(pat, label, raw_var) {
            if best.is_none_or(|(bs, _)| spec >= bs) {
                best = Some((spec, cfg));
            }
        }
    }
    best.map(|(_, c)| c.clone()).unwrap_or_else(|| global.clone())
}

fn parse_cluster_ids_local(
    ds: &Dataset,
    rows: &[usize],
    clustvar: &str,
) -> Result<(Vec<usize>, usize), String> {
    let col = ds.column_index(clustvar)?;
    let mut map: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    let mut out = Vec::with_capacity(rows.len());
    for &r in rows {
        let key = match &ds.rows[r][col] {
            crate::dataset::Cell::Number(v) => {
                let norm = if *v == 0.0 { 0.0 } else { *v };
                format!("N:{:016x}", norm.to_bits())
            }
            crate::dataset::Cell::String(s) => format!("S:{s}"),
            _ => return Err(rc_err(498, "missing cluster value in estimation sample")),
        };
        let next = map.len();
        out.push(*map.entry(key).or_insert(next));
    }
    Ok((out, map.len()))
}

fn build_missingok_rows(
    ds: &Dataset,
    base_rows: &[usize],
    ctrl_sel: &[String],
    inst_sel: &[String],
    ctrl_specs: &[LassoTermSpec],
    ctrl_name_to_idx: &HashMap<String, usize>,
    inst_specs: &[LassoTermSpec],
    inst_name_to_idx: &HashMap<String, usize>,
) -> Vec<usize> {
    let sel_c_specs: Vec<&LassoTermSpec> = ctrl_sel
        .iter()
        .filter_map(|nm| ctrl_name_to_idx.get(nm).map(|&i| &ctrl_specs[i]))
        .collect();
    let sel_i_specs: Vec<&LassoTermSpec> = inst_sel
        .iter()
        .filter_map(|nm| inst_name_to_idx.get(nm).map(|&i| &inst_specs[i]))
        .collect();
    base_rows
        .iter()
        .copied()
        .filter(|&r| {
            sel_c_specs.iter().all(|sp| sp.eval_on_dataset(ds, r).is_some())
                && sel_i_specs.iter().all(|sp| sp.eval_on_dataset(ds, r).is_some())
        })
        .collect()
}

fn map_folds_to_final_rows(
    ds: &Dataset,
    lasso_rows: &[usize],
    lasso_folds: &[usize],
    final_rows: &[usize],
    kf: usize,
    clustvar: Option<&str>,
) -> Vec<usize> {
    let mut row_to_fold: HashMap<usize, usize> = HashMap::with_capacity(lasso_rows.len());
    for (&r, &f) in lasso_rows.iter().zip(lasso_folds.iter()) {
        row_to_fold.insert(r, f);
    }
    let mut extra_clust_fold: HashMap<String, usize> = HashMap::new();
    let cl_col = clustvar.and_then(|cv| ds.variable_index(cv));
    if let Some(cc) = cl_col {
        for (&r, &f) in lasso_rows.iter().zip(lasso_folds.iter()) {
            let key = match &ds.rows[r][cc] {
                crate::dataset::Cell::Number(v) => {
                    format!("N:{:016x}", (if *v == 0.0 { 0.0 } else { *v }).to_bits())
                }
                crate::dataset::Cell::String(s) => format!("S:{s}"),
                _ => continue,
            };
            extra_clust_fold.entry(key).or_insert(f);
        }
    }
    let mut rr = 0usize;
    final_rows
        .iter()
        .map(|&r| {
            if let Some(&f) = row_to_fold.get(&r) {
                return f;
            }
            if let Some(cc) = cl_col {
                let key = match &ds.rows[r][cc] {
                    crate::dataset::Cell::Number(v) => {
                        format!("N:{:016x}", (if *v == 0.0 { 0.0 } else { *v }).to_bits())
                    }
                    crate::dataset::Cell::String(s) => format!("S:{s}"),
                    _ => String::new(),
                };
                if let Some(&f) = extra_clust_fold.get(&key) {
                    return f;
                }
                let f = rr % kf.max(2);
                rr += 1;
                extra_clust_fold.insert(key, f);
                return f;
            }
            let f = rr % kf.max(2);
            rr += 1;
            f
        })
        .collect()
}

fn eval_spec_cols(ds: &Dataset, specs: &[LassoTermSpec], rows: &[usize]) -> Vec<Vec<f64>> {
    specs
        .iter()
        .map(|s| {
            rows.iter()
                .map(|&r| s.eval_on_dataset(ds, r).unwrap_or(0.0))
                .collect()
        })
        .collect()
}

fn ols_fit_and_vce(
    y: &[f64],
    x_cols: &[Vec<f64>],
    vce_type: &str,
    cluster_ids: Option<&[usize]>,
    include_const: bool,
) -> Result<FitVceResult, String> {
    let n = y.len();
    let k_x = x_cols.len();
    let p = k_x + usize::from(include_const);
    if n <= p {
        return Err(rc_err(2001, "insufficient observations for OLS refit"));
    }
    // Build design matrix rows (x_cols, then optional constant at end)
    let mut xtx = vec![vec![0.0; p]; p];
    let mut xty = vec![0.0; p];
    for i in 0..n {
        let mut row = Vec::with_capacity(p);
        for c in x_cols {
            row.push(c[i]);
        }
        if include_const {
            row.push(1.0);
        }
        for a in 0..p {
            xty[a] += row[a] * y[i];
            for b in a..p {
                xtx[a][b] += row[a] * row[b];
            }
        }
    }
    symmetrize_lower(&mut xtx);
    // Handle mild near-collinearity among union controls via tiny ridge fallback only if singular
    let xtx_inv = invert_matrix(&xtx).ok_or_else(|| rc_err(498, "singular design matrix"))?;
    let mut beta = vec![0.0; p];
    for a in 0..p {
        for b in 0..p {
            beta[a] += xtx_inv[a][b] * xty[b];
        }
    }
    let mut resid = vec![0.0; n];
    for i in 0..n {
        let mut pred = if include_const { beta[k_x] } else { 0.0 };
        for j in 0..k_x {
            pred += beta[j] * x_cols[j][i];
        }
        resid[i] = y[i] - pred;
    }
    let df_r = (n - p) as f64;
    let vcov = match vce_type {
        "ols" => {
            let s2 = resid.iter().map(|r| r * r).sum::<f64>() / df_r;
            xtx_inv
                .iter()
                .map(|row| row.iter().map(|&v| v * s2).collect())
                .collect()
        }
        "cluster" => {
            let cids = cluster_ids.ok_or_else(|| rc_err(198, "cluster variable missing"))?;
            let g = cids.iter().copied().max().map(|m| m + 1).unwrap_or(1);
            let mut sums = vec![vec![0.0; p]; g];
            for i in 0..n {
                let c = cids[i];
                let ri = resid[i];
                for j in 0..k_x {
                    sums[c][j] += x_cols[j][i] * ri;
                }
                if include_const {
                    sums[c][k_x] += ri;
                }
            }
            let mut meat = vec![vec![0.0; p]; p];
            for sg in &sums {
                for a in 0..p {
                    for b in a..p {
                        meat[a][b] += sg[a] * sg[b];
                    }
                }
            }
            symmetrize_lower(&mut meat);
            let scale = (g as f64 / (g as f64 - 1.0).max(1.0)) * ((n as f64 - 1.0) / df_r);
            sandwich_scale(&xtx_inv, &meat, scale)
        }
        "hc2" | "hc3" => {
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let mut row = Vec::with_capacity(p);
                for c in x_cols {
                    row.push(c[i]);
                }
                if include_const {
                    row.push(1.0);
                }
                let mut h_ii = 0.0;
                for a in 0..p {
                    let mut tmp = 0.0;
                    for b in 0..p {
                        tmp += xtx_inv[a][b] * row[b];
                    }
                    h_ii += row[a] * tmp;
                }
                let denom = (1.0 - h_ii).max(1e-8);
                let w = if vce_type == "hc2" {
                    resid[i] * resid[i] / denom
                } else {
                    resid[i] * resid[i] / (denom * denom)
                };
                for a in 0..p {
                    for b in a..p {
                        meat[a][b] += row[a] * row[b] * w;
                    }
                }
            }
            symmetrize_lower(&mut meat);
            sandwich_scale(&xtx_inv, &meat, 1.0)
        }
        _ => {
            // robust (HC1)
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let r2 = resid[i] * resid[i];
                let mut row = Vec::with_capacity(p);
                for c in x_cols {
                    row.push(c[i]);
                }
                if include_const {
                    row.push(1.0);
                }
                for a in 0..p {
                    for b in a..p {
                        meat[a][b] += row[a] * row[b] * r2;
                    }
                }
            }
            symmetrize_lower(&mut meat);
            sandwich_scale(&xtx_inv, &meat, n as f64 / df_r)
        }
    };
    Ok((beta, vcov, resid))
}

fn sandwich_scale(bread: &[Vec<f64>], meat: &[Vec<f64>], scale: f64) -> Vec<Vec<f64>> {
    let p = bread.len();
    let mut tmp = vec![vec![0.0; p]; p];
    for a in 0..p {
        for b in 0..p {
            let mut s = 0.0;
            for c in 0..p {
                s += bread[a][c] * meat[c][b];
            }
            tmp[a][b] = s;
        }
    }
    let mut out = vec![vec![0.0; p]; p];
    for a in 0..p {
        for b in 0..p {
            let mut s = 0.0;
            for c in 0..p {
                s += tmp[a][c] * bread[c][b];
            }
            out[a][b] = s * scale;
        }
    }
    out
}

/// Fit GLM (logit or poisson) via IRLS on dense covariates `[x_cols, 1]` and compute OIM/robust/cluster VCE.
fn glm_fit_and_vce(
    model: LassoModel,
    y: &[f64],
    offset: &[f64],
    x_cols: &[Vec<f64>],
    vce_type: &str,
    cluster_ids: Option<&[usize]>,
) -> Result<FitVceResult, String> {
    let n = y.len();
    let k_x = x_cols.len();
    let p = k_x + 1; // always includes intercept
    let mut beta = vec![0.0; p];
    let ybar = (y.iter().sum::<f64>() / n as f64).clamp(1e-4, 1.0 - 1e-4);
    beta[k_x] = match model {
        LassoModel::Logit => (ybar / (1.0 - ybar)).ln(),
        LassoModel::Poisson => (y.iter().sum::<f64>() / n as f64).max(1e-4).ln(),
        _ => 0.0,
    };

    let mut converged = false;
    let mut eta = vec![0.0; n];
    for _iter in 0..50 {
        let mut info = vec![vec![0.0; p]; p];
        let mut score = vec![0.0; p];
        for i in 0..n {
            let mut ei = offset[i] + beta[k_x];
            for j in 0..k_x {
                ei += beta[j] * x_cols[j][i];
            }
            eta[i] = ei;
            let (mu, w) = match model {
                LassoModel::Logit => {
                    let pr = invlogit(ei);
                    (pr, (pr * (1.0 - pr)).max(1e-10))
                }
                LassoModel::Poisson => {
                    let mu = ei.clamp(-25.0, 25.0).exp();
                    (mu, mu.max(1e-10))
                }
                _ => (ei, 1.0),
            };
            let diff = y[i] - mu;
            let mut row = Vec::with_capacity(p);
            for c in x_cols {
                row.push(c[i]);
            }
            row.push(1.0);
            for a in 0..p {
                score[a] += row[a] * diff;
                for b in a..p {
                    info[a][b] += row[a] * row[b] * w;
                }
            }
        }
        symmetrize_lower(&mut info);
        for (a, row) in info.iter_mut().enumerate().take(p) {
            row[a] += 1e-10;
        }
        let step = solve_linear_system(&info, &score)
            .ok_or_else(|| rc_err(498, "convergence not achieved\n     gmm step failed to converge"))?;
        let mut max_s = 0.0_f64;
        for j in 0..p {
            let clamped = step[j].clamp(-5.0, 5.0);
            beta[j] += clamped;
            max_s = max_s.max(clamped.abs() / (1.0 + beta[j].abs()));
        }
        if max_s < 1e-9 {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err(rc_err(
            498,
            "convergence not achieved\n     gmm step failed to converge",
        ));
    }

    let mut info = vec![vec![0.0; p]; p];
    let mut mu_out = vec![0.0; n];
    for i in 0..n {
        let mut ei = offset[i] + beta[k_x];
        for j in 0..k_x {
            ei += beta[j] * x_cols[j][i];
        }
        eta[i] = ei;
        let (mu, w) = match model {
            LassoModel::Logit => {
                let pr = invlogit(ei);
                (pr, (pr * (1.0 - pr)).max(1e-10))
            }
            LassoModel::Poisson => {
                let mu = ei.clamp(-25.0, 25.0).exp();
                (mu, mu.max(1e-10))
            }
            _ => (ei, 1.0),
        };
        mu_out[i] = mu;
        let mut row = Vec::with_capacity(p);
        for c in x_cols {
            row.push(c[i]);
        }
        row.push(1.0);
        for a in 0..p {
            for b in a..p {
                info[a][b] += row[a] * row[b] * w;
            }
        }
    }
    symmetrize_lower(&mut info);
    let bread = invert_matrix(&info).ok_or_else(|| rc_err(498, "singular information matrix"))?;
    let vcov = match vce_type {
        "oim" => bread,
        "cluster" => {
            let cids = cluster_ids.ok_or_else(|| rc_err(198, "cluster variable missing"))?;
            let g = cids.iter().copied().max().map(|m| m + 1).unwrap_or(1);
            let mut sums = vec![vec![0.0; p]; g];
            for i in 0..n {
                let c = cids[i];
                let ri = y[i] - mu_out[i];
                for j in 0..k_x {
                    sums[c][j] += x_cols[j][i] * ri;
                }
                sums[c][k_x] += ri;
            }
            let mut meat = vec![vec![0.0; p]; p];
            for sg in &sums {
                for a in 0..p {
                    for b in a..p {
                        meat[a][b] += sg[a] * sg[b];
                    }
                }
            }
            symmetrize_lower(&mut meat);
            let scale = g as f64 / (g as f64 - 1.0).max(1.0);
            sandwich_scale(&bread, &meat, scale)
        }
        _ => {
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let r2 = (y[i] - mu_out[i]).powi(2);
                let mut row = Vec::with_capacity(p);
                for c in x_cols {
                    row.push(c[i]);
                }
                row.push(1.0);
                for a in 0..p {
                    for b in a..p {
                        meat[a][b] += row[a] * row[b] * r2;
                    }
                }
            }
            symmetrize_lower(&mut meat);
            sandwich_scale(&bread, &meat, n as f64 / (n as f64 - 1.0).max(1.0))
        }
    };
    Ok((beta, vcov, eta))
}

/// Solve orthogonal-score GMM equation `sum_i (y_i - g(eta_ctrl_i + d_i' alpha)) * z_tilde_i = 0`.
fn solve_glm_orthogonal_root(
    model: LassoModel,
    y: &[f64],
    d_cols: &[Vec<f64>],
    z_cols: &[Vec<f64>],
    eta_ctrl: &[f64],
    alpha_init: &[f64],
) -> Result<Vec<f64>, String> {
    let n = y.len();
    let j = d_cols.len();
    let mut alpha = if alpha_init.len() == j && alpha_init.iter().all(|x| x.is_finite()) {
        alpha_init.to_vec()
    } else {
        vec![0.0; j]
    };
    let d_scale: Vec<f64> = (0..j)
        .map(|a| {
            d_cols[a]
                .iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max)
                .max(1.0)
        })
        .collect();
    let eval_g = |a_vec: &[f64]| -> (Vec<f64>, Vec<Vec<f64>>) {
        let mut jac = vec![vec![0.0; j]; j];
        let mut g = vec![0.0; j];
        for i in 0..n {
            let mut ei = eta_ctrl[i];
            for a in 0..j {
                ei += d_cols[a][i] * a_vec[a];
            }
            let (mu, w) = match model {
                LassoModel::Logit => {
                    let pr = invlogit(ei);
                    (pr, (pr * (1.0 - pr)).max(1e-10))
                }
                LassoModel::Poisson => {
                    let mu = ei.clamp(-25.0, 25.0).exp();
                    (mu, mu.max(1e-10))
                }
                _ => (ei, 1.0),
            };
            let resid = y[i] - mu;
            for a in 0..j {
                let za = z_cols[a][i];
                g[a] += za * resid;
                for b in 0..j {
                    jac[a][b] += za * w * d_cols[b][i];
                }
            }
        }
        (g, jac)
    };
    let vec_norm = |v: &[f64]| -> f64 { v.iter().map(|x| x * x).sum::<f64>().sqrt() };
    let try_step = |cur: &[f64], cur_norm: f64, step: &[f64]| -> Option<(Vec<f64>, f64)> {
        if step.iter().any(|x| !x.is_finite()) {
            return None;
        }
        let max_eta_step = (0..j)
            .map(|a| (step[a] * d_scale[a]).abs())
            .fold(0.0_f64, f64::max);
        let trust_scale = if max_eta_step > 1.0 {
            1.0 / max_eta_step
        } else {
            1.0
        };
        let mut scale = trust_scale;
        let mut cand = vec![0.0; j];
        for _ in 0..25 {
            for a in 0..j {
                cand[a] = cur[a] + step[a] * scale;
            }
            let (gn, _) = eval_g(&cand);
            let gn_norm = vec_norm(&gn);
            if gn_norm.is_finite() && gn_norm < cur_norm {
                return Some((cand, gn_norm));
            }
            scale *= 0.5;
        }
        None
    };

    let tol_tight = 1e-8 * (n as f64).max(1.0);
    let tol_loose = 1e-5 * (n as f64).max(1.0);
    let mut converged = false;

    for _iter in 0..80 {
        let (g, jac) = eval_g(&alpha);
        let g_norm = vec_norm(&g);
        if g_norm.is_finite() && g_norm < tol_tight && alpha.iter().all(|x| x.is_finite()) {
            converged = true;
            break;
        }

        // First try pure Newton step `jac * step = g`, strictly decreasing ||g||.
        let mut next_opt = solve_linear_system(&jac, &g)
            .and_then(|step| try_step(&alpha, g_norm, &step));

        // If Newton fails or cannot decrease ||g||, try Levenberg-Marquardt `(J'J + damp*I) step = J' g`.
        if next_opt.is_none() {
            let mut jtj = vec![vec![0.0; j]; j];
            let mut jtg = vec![0.0; j];
            for a in 0..j {
                for c in 0..j {
                    jtg[a] += jac[c][a] * g[c];
                    for b in 0..j {
                        jtj[a][b] += jac[c][a] * jac[c][b];
                    }
                }
            }
            let max_diag = (0..j).map(|a| jtj[a][a].abs()).fold(1.0_f64, f64::max);
            for &damp in &[1e-6, 1e-4, 1e-2, 1.0, 1e2] {
                let mut a_mat = jtj.clone();
                for (a, row) in a_mat.iter_mut().enumerate().take(j) {
                    row[a] += damp * max_diag;
                }
                if let Some(step) = solve_linear_system(&a_mat, &jtg) {
                    if let Some(found) = try_step(&alpha, g_norm, &step) {
                        next_opt = Some(found);
                        break;
                    }
                }
            }
        }

        let Some((next_alpha, next_norm)) = next_opt else {
            break;
        };
        let mut max_s = 0.0_f64;
        for a in 0..j {
            max_s = max_s.max((next_alpha[a] - alpha[a]).abs() / (1.0 + alpha[a].abs()));
            alpha[a] = next_alpha[a];
        }
        if next_norm < tol_tight || (max_s < 1e-9 && next_norm < tol_loose) {
            converged = true;
            break;
        }
    }

    // 1D bracketed bisection fallback when Newton/LM stall near saturation
    if !converged && j == 1 {
        let base = if alpha_init.first().is_some_and(|x| x.is_finite()) {
            alpha_init[0]
        } else {
            0.0
        };
        let inv_scale = 1.0 / d_scale[0];
        let offsets = [
            -5.0, -3.0, -2.0, -1.0, -0.5, -0.25, -0.1, 0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 5.0,
        ];
        let pts: Vec<(f64, f64)> = offsets
            .iter()
            .map(|&k| {
                let a = base + k * inv_scale;
                let (gv, _) = eval_g(&[a]);
                (a, gv[0])
            })
            .filter(|(_, g)| g.is_finite())
            .collect();
        let mut best_bracket: Option<(f64, f64, f64)> = None;
        for w in pts.windows(2) {
            let (a0, g0) = w[0];
            let (a1, g1) = w[1];
            if g0 == 0.0 {
                alpha[0] = a0;
                converged = true;
                break;
            }
            if g1 == 0.0 {
                alpha[0] = a1;
                converged = true;
                break;
            }
            if (g0 < 0.0 && g1 > 0.0) || (g0 > 0.0 && g1 < 0.0) {
                let mid = 0.5 * (a0 + a1);
                let dist = (mid - base).abs();
                if best_bracket.is_none_or(|(_, _, bd)| dist < bd) {
                    best_bracket = Some((a0, a1, dist));
                }
            }
        }
        if !converged {
            if let Some((mut lo, mut hi, _)) = best_bracket {
                let mut glo = eval_g(&[lo]).0[0];
                for _ in 0..64 {
                    let mid = 0.5 * (lo + hi);
                    let gmid = eval_g(&[mid]).0[0];
                    if !gmid.is_finite() {
                        break;
                    }
                    if gmid.abs() < tol_tight || (hi - lo).abs() <= 1e-12 * (1.0 + mid.abs()) {
                        alpha[0] = mid;
                        converged = true;
                        break;
                    }
                    if (glo < 0.0 && gmid < 0.0) || (glo > 0.0 && gmid > 0.0) {
                        lo = mid;
                        glo = gmid;
                    } else {
                        hi = mid;
                    }
                }
                if !converged {
                    let mid = 0.5 * (lo + hi);
                    let gmid = eval_g(&[mid]).0[0];
                    if gmid.is_finite() && gmid.abs() < tol_loose {
                        alpha[0] = mid;
                        converged = true;
                    }
                }
            }
        }
    }

    if !converged || alpha.iter().any(|x| !x.is_finite()) {
        return Err(rc_err(
            498,
            "convergence not achieved\n     gmm step failed to converge",
        ));
    }
    Ok(alpha)
}

#[allow(clippy::too_many_arguments)]
fn glm_orthogonal_vce(
    model: LassoModel,
    y: &[f64],
    d_cols: &[Vec<f64>],
    z_cols: &[Vec<f64>],
    eta_ctrl: &[f64],
    alpha: &[f64],
    vce_type: &str,
    cluster_ids: Option<&[usize]>,
) -> Result<Vec<Vec<f64>>, String> {
    let n = y.len();
    let j = d_cols.len();
    let mut jac = vec![vec![0.0; j]; j];
    let mut scores = vec![vec![0.0; j]; n];
    for i in 0..n {
        let mut ei = eta_ctrl[i];
        for a in 0..j {
            ei += d_cols[a][i] * alpha[a];
        }
        let (mu, w) = match model {
            LassoModel::Logit => {
                let pr = invlogit(ei);
                (pr, (pr * (1.0 - pr)).max(1e-10))
            }
            LassoModel::Poisson => {
                let mu = ei.clamp(-25.0, 25.0).exp();
                (mu, mu.max(1e-10))
            }
            _ => (ei, 1.0),
        };
        let resid = y[i] - mu;
        for a in 0..j {
            let za = z_cols[a][i];
            scores[i][a] = za * resid;
            for b in 0..j {
                jac[a][b] += za * w * d_cols[b][i] / n as f64;
            }
        }
    }
    let j_inv = invert_matrix(&jac)
        .ok_or_else(|| rc_err(498, "singular Jacobian in GMM variance"))?;
    let mut omega = vec![vec![0.0; j]; j];
    if vce_type == "cluster" {
        let cids = cluster_ids.ok_or_else(|| rc_err(198, "cluster variable missing"))?;
        let ng = cids.iter().copied().max().map(|m| m + 1).unwrap_or(1);
        let mut csum = vec![vec![0.0; j]; ng];
        for i in 0..n {
            for a in 0..j {
                csum[cids[i]][a] += scores[i][a];
            }
        }
        let cl_scale = ng as f64 / (ng as f64 - 1.0).max(1.0);
        for s in &csum {
            for a in 0..j {
                for b in a..j {
                    omega[a][b] += cl_scale * s[a] * s[b] / (n as f64 * n as f64);
                }
            }
        }
    } else {
        for s in &scores {
            for a in 0..j {
                for b in a..j {
                    omega[a][b] += s[a] * s[b] / (n as f64 * n as f64);
                }
            }
        }
    }
    symmetrize_lower(&mut omega);
    // J^-1 * Omega * J^-T
    let mut tmp = vec![vec![0.0; j]; j];
    for a in 0..j {
        for b in 0..j {
            for c in 0..j {
                tmp[a][b] += j_inv[a][c] * omega[c][b];
            }
        }
    }
    let mut vcov = vec![vec![0.0; j]; j];
    for a in 0..j {
        for b in 0..j {
            for c in 0..j {
                vcov[a][b] += tmp[a][c] * j_inv[b][c];
            }
        }
    }
    Ok(vcov)
}

#[allow(clippy::too_many_arguments)]
fn solve_glm_orthogonal_gmm(
    model: LassoModel,
    y: &[f64],
    d_cols: &[Vec<f64>],
    z_cols: &[Vec<f64>],
    eta_ctrl: &[f64],
    alpha_init: &[f64],
    vce_type: &str,
    cluster_ids: Option<&[usize]>,
) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    let alpha = solve_glm_orthogonal_root(model, y, d_cols, z_cols, eta_ctrl, alpha_init)?;
    let vcov = glm_orthogonal_vce(
        model,
        y,
        d_cols,
        z_cols,
        eta_ctrl,
        &alpha,
        vce_type,
        cluster_ids,
    )?;
    Ok((alpha, vcov))
}

/// Linear GMM / IV estimator solving `(W' V) alpha = W' y` with robust or cluster sandwich VCE.
fn linear_gmm_solve(
    y: &[f64],
    v_cols: &[Vec<f64>],
    w_cols: &[Vec<f64>],
    vce_type: &str,
    cluster_ids: Option<&[usize]>,
) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    let n = y.len();
    let j = v_cols.len();
    let mut wv = vec![vec![0.0; j]; j];
    let mut wy = vec![0.0; j];
    for i in 0..n {
        for a in 0..j {
            let wa = w_cols[a][i];
            wy[a] += wa * y[i];
            for b in 0..j {
                wv[a][b] += wa * v_cols[b][i];
            }
        }
    }
    let alpha = solve_linear_system(&wv, &wy)
        .ok_or_else(|| rc_err(498, "singular moment matrix in partialing-out estimation"))?;
    let j_inv = invert_matrix(&wv)
        .ok_or_else(|| rc_err(498, "singular moment matrix in variance computation"))?;
    let mut resid = vec![0.0; n];
    for i in 0..n {
        let mut pred = 0.0;
        for b in 0..j {
            pred += v_cols[b][i] * alpha[b];
        }
        resid[i] = y[i] - pred;
    }
    let mut meat = vec![vec![0.0; j]; j];
    if vce_type == "cluster" {
        let cids = cluster_ids.ok_or_else(|| rc_err(198, "cluster variable missing"))?;
        let ng = cids.iter().copied().max().map(|m| m + 1).unwrap_or(1);
        let mut csum = vec![vec![0.0; j]; ng];
        for i in 0..n {
            let r = resid[i];
            for a in 0..j {
                csum[cids[i]][a] += w_cols[a][i] * r;
            }
        }
        let cl_scale = ng as f64 / (ng as f64 - 1.0).max(1.0);
        for s in &csum {
            for a in 0..j {
                for b in a..j {
                    meat[a][b] += cl_scale * s[a] * s[b];
                }
            }
        }
    } else {
        for i in 0..n {
            let r2 = resid[i] * resid[i];
            for a in 0..j {
                for b in a..j {
                    meat[a][b] += w_cols[a][i] * w_cols[b][i] * r2;
                }
            }
        }
    }
    symmetrize_lower(&mut meat);
    let mut tmp = vec![vec![0.0; j]; j];
    for a in 0..j {
        for b in 0..j {
            for c in 0..j {
                tmp[a][b] += j_inv[a][c] * meat[c][b];
            }
        }
    }
    let mut vcov = vec![vec![0.0; j]; j];
    for a in 0..j {
        for b in 0..j {
            for c in 0..j {
                vcov[a][b] += tmp[a][c] * j_inv[b][c];
            }
        }
    }
    Ok((alpha, vcov))
}

fn wald_joint_test(b: &[f64], v: &[Vec<f64>]) -> (f64, usize, f64) {
    let df = b.len();
    if df == 0 {
        return (0.0, 0, f64::NAN);
    }
    let Some(v_inv) = invert_matrix(v) else {
        return (f64::NAN, df, f64::NAN);
    };
    let mut chi2 = 0.0;
    for a in 0..df {
        for c in 0..df {
            chi2 += b[a] * v_inv[a][c] * b[c];
        }
    }
    let chi2 = chi2.max(0.0);
    let p = chi2_sf(chi2, df as f64);
    (chi2, df, p)
}

fn residualize_linear(target: &[f64], ctrl_cols: &[Vec<f64>], weights: Option<&[f64]>) -> Vec<f64> {
    let n = target.len();
    let w_norm = normalize_weights(weights, None, n);
    let act: Vec<usize> = (0..ctrl_cols.len()).collect();
    let (beta, b0) = fit_postselection(
        LassoModel::Linear,
        ctrl_cols,
        &act,
        target,
        &vec![0.0; n],
        &w_norm,
        false,
        None,
    );
    let mut res = vec![0.0; n];
    for i in 0..n {
        let mut pred = b0;
        for (j, &b) in beta.iter().enumerate() {
            pred += b * ctrl_cols[j][i];
        }
        res[i] = target[i] - pred;
    }
    res
}

fn predict_out_of_fold_linear(
    y_tr: &[f64],
    x_tr: &[Vec<f64>],
    x_val: &[Vec<f64>],
    y_val: &[f64],
    weights_tr: Option<&[f64]>,
) -> Vec<f64> {
    let n_tr = y_tr.len();
    let n_val = y_val.len();
    let w_norm = normalize_weights(weights_tr, None, n_tr);
    let act: Vec<usize> = (0..x_tr.len()).collect();
    let (beta, b0) = fit_postselection(
        LassoModel::Linear,
        x_tr,
        &act,
        y_tr,
        &vec![0.0; n_tr],
        &w_norm,
        false,
        None,
    );
    let mut res = vec![0.0; n_val];
    for i in 0..n_val {
        let mut pred = b0;
        for (j, &b) in beta.iter().enumerate() {
            pred += b * x_val[j][i];
        }
        res[i] = y_val[i] - pred;
    }
    res
}

fn selected_cols_for_sub(sub: &SubLasso, all_ctrl_cols: &[Vec<f64>], name_to_idx: &HashMap<String, usize>) -> Vec<Vec<f64>> {
    let mut out = Vec::new();
    for vname in sub.selected_var_names() {
        if let Some(&idx) = name_to_idx.get(&vname) {
            out.push(all_ctrl_cols[idx].clone());
        }
    }
    out
}

fn selected_names_set(subs: &[SubLasso], allowed: &HashMap<String, usize>) -> Vec<String> {
    let mut seen = BTreeSet::new();
    for s in subs {
        for vn in s.selected_var_names() {
            if allowed.contains_key(&vn) {
                seen.insert(vn);
            }
        }
    }
    seen.into_iter().collect()
}

fn selected_names_set_with_omitted(
    subs: &[SubLasso],
    allowed: &HashMap<String, usize>,
) -> Vec<String> {
    let mut seen = BTreeSet::new();
    for s in subs {
        for vn in s.selected_var_names() {
            if allowed.contains_key(&vn) {
                seen.insert(vn);
            }
        }
        for vn in &s.omitted_names {
            if allowed.contains_key(vn) {
                seen.insert(vn.clone());
            }
        }
    }
    seen.into_iter().collect()
}

/// Fit any of the 11 lasso inferential commands (`ds*`, `po*`, `xpo*`).
#[allow(clippy::too_many_arguments)]
pub fn run_inference(
    cmd: LassoCmdKind,
    cmdline: String,
    depvar: String,
    ds: &Dataset,
    meta: &mut InferenceMeta,
    cluster_ids: Option<&[usize]>,
    rng: &mut Mt64,
    existing_subs: Option<Vec<SubLasso>>,
) -> Result<LassoState, String> {
    let lasso_rows_buf = if meta.lasso_rows.is_empty() {
        meta.est_rows.clone()
    } else {
        meta.lasso_rows.clone()
    };
    let rows = lasso_rows_buf.as_slice();
    let n = rows.len();
    if n < 5 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    if rows.iter().any(|&r| r >= ds.row_count())
        || meta.base_rows.iter().any(|&r| r >= ds.row_count())
        || (existing_subs.as_ref().is_some_and(|s| !s.is_empty())
            && meta.fit_n_rows > 0
            && (ds.row_count() != meta.fit_n_rows
                || dataset_depvar_checksum(ds, &depvar, rows) != meta.fit_depvar_checksum))
    {
        return Err(rc_err(
            498,
            "cannot reestimate because estimation dataset has changed",
        ));
    }
    let ds_fp = |dv: &str, rws: &[usize]| (ds.row_count(), dataset_depvar_checksum(ds, dv, rws));
    let y_col = ds.column_index(&depvar)?;
    let y: Vec<f64> = rows.iter().map(|&r| ds.rows[r][y_col].as_number().unwrap_or(0.0)).collect();
    let offset: Vec<f64> = if let Some(ref ov) = meta.offset_var {
        let oc = ds.column_index(ov)?;
        rows.iter().map(|&r| ds.rows[r][oc].as_number().unwrap_or(0.0)).collect()
    } else if let Some(ref ev) = meta.exposure_var {
        let ec = ds.column_index(ev)?;
        rows.iter()
            .map(|&r| ds.rows[r][ec].as_number().unwrap_or(1.0).max(1e-300).ln())
            .collect()
    } else {
        vec![0.0; n]
    };

    let ctrl_cols = eval_spec_cols(ds, &meta.controls_specs, rows);
    let inst_cols = eval_spec_cols(ds, &meta.inst_specs, rows);
    let voi_cols = eval_spec_cols(ds, &meta.voi_specs, rows);
    let n_ctrl = meta.controls_names.len();
    let n_always = meta.controls_always_count.min(n_ctrl);
    let n_voi = meta.voi_names.len();
    let n_endog = meta.endog_vars.len();
    let n_exog = meta.exog_vars.len();
    let model = cmd.model();

    let ctrl_name_to_idx: HashMap<String, usize> = meta
        .controls_names
        .iter()
        .enumerate()
        .map(|(i, nm)| (nm.clone(), i))
        .collect();
    let inst_name_to_idx: HashMap<String, usize> = meta
        .inst_names
        .iter()
        .enumerate()
        .map(|(i, nm)| (nm.clone(), i))
        .collect();

    let always_names = meta.controls_names[..n_always].to_vec();
    let always_specs = meta.controls_specs[..n_always].to_vec();
    let always_cols = ctrl_cols[..n_always].to_vec();
    let other_names = meta.controls_names[n_always..].to_vec();
    let other_specs = meta.controls_specs[n_always..].to_vec();
    let other_cols = ctrl_cols[n_always..].to_vec();

    // Helper: subset rows for cross-fitting
    let slice_vec = |v: &[f64], idxs: &[usize]| -> Vec<f64> { idxs.iter().map(|&i| v[i]).collect() };
    let slice_cols = |cols: &[Vec<f64>], idxs: &[usize]| -> Vec<Vec<f64>> {
        cols.iter().map(|c| slice_vec(c, idxs)).collect()
    };
    let slice_cids = |idxs: &[usize]| -> Option<Vec<usize>> {
        cluster_ids.map(|c| idxs.iter().map(|&i| c[i]).collect())
    };

    let mut sub_lassos = existing_subs.unwrap_or_default();
    let reusing = !sub_lassos.is_empty();

    let (alpha_vec, v_mat) = if !cmd.is_xpo() {
        // ---- DS or PO (single-sample) ----
        if !reusing {
            sub_lassos.clear();
            let mut dep_cfg = find_cfg_for(&depvar, &depvar, &meta.global_cfg, &meta.per_var_cfgs);
            dep_cfg.model = model;
            dep_cfg.offset_var = meta.offset_var.clone();
            dep_cfg.exposure_var = meta.exposure_var.clone();
            dep_cfg.nolog = true;
            if cmd == LassoCmdKind::Dslogit || cmd == LassoCmdKind::Dspoisson {
                dep_cfg.is_sqrtlasso = false;
            }
            if !meta.global_cfg.nolog {
                println!(
                    "Estimating lasso for {} using {}",
                    depvar,
                    dep_cfg.selection.as_str()
                );
            }
            let (fnr, fck) = ds_fp(&depvar, rows);
            let s_dep = fit_sub_lasso(
                depvar.clone(),
                depvar.clone(),
                always_names.clone(),
                always_specs.clone(),
                always_cols.clone(),
                other_names.clone(),
                other_specs.clone(),
                other_cols.clone(),
                &y,
                &offset,
                None,
                None,
                None,
                cluster_ids,
                meta.n_clust,
                None,
                rows.to_vec(),
                &dep_cfg,
                rng,
                None,
                None,
                false,
                fnr,
                fck,
            )?;
            sub_lassos.push(s_dep);

            if cmd.is_iv() {
                // Exogenous vars: pred(exovar)
                for (ex_i, ex_name) in meta.exog_vars.iter().enumerate() {
                    let lbl = format!("pred({})", voi_sublasso_label(ex_name));
                    let mut cfg = find_cfg_for(&lbl, ex_name, &meta.global_cfg, &meta.per_var_cfgs);
                    cfg.model = LassoModel::Linear;
                    if cfg.plugin_type != PluginType::Homoskedastic {
                        cfg.plugin_type = PluginType::Heteroskedastic;
                    }
                    cfg.offset_var = None;
                    cfg.exposure_var = None;
                    cfg.nolog = true;
                    if !meta.global_cfg.nolog {
                        println!("Estimating lasso for {lbl} using {}", cfg.selection.as_str());
                    }
                    let (fnr, fck) = ds_fp(ex_name, rows);
                    let s = fit_sub_lasso(
                        lbl,
                        ex_name.clone(),
                        always_names.clone(),
                        always_specs.clone(),
                        always_cols.clone(),
                        other_names.clone(),
                        other_specs.clone(),
                        other_cols.clone(),
                        &voi_cols[ex_i],
                        &vec![0.0; n],
                        None,
                        None,
                        None,
                        cluster_ids,
                        meta.n_clust,
                        None,
                        rows.to_vec(),
                        &cfg,
                        rng,
                        None,
                        None,
                        false,
                        fnr,
                        fck,
                    )?;
                    sub_lassos.push(s);
                }
                // Endogenous vars: e_k (controls + instruments) and pred(e_k) (controls)
                for (en_i, en_name) in meta.endog_vars.iter().enumerate() {
                    let col_idx = n_exog + en_i;
                    let en_lbl = voi_sublasso_label(en_name);
                    let mut cfg = find_cfg_for(&en_lbl, en_name, &meta.global_cfg, &meta.per_var_cfgs);
                    cfg.model = LassoModel::Linear;
                    if cfg.plugin_type != PluginType::Homoskedastic {
                        cfg.plugin_type = PluginType::Heteroskedastic;
                    }
                    cfg.offset_var = None;
                    cfg.exposure_var = None;
                    cfg.nolog = true;
                    if !meta.global_cfg.nolog {
                        println!("Estimating lasso for {en_lbl} using {}", cfg.selection.as_str());
                    }
                    let mut other_ci_names = other_names.clone();
                    let mut other_ci_specs = other_specs.clone();
                    let mut other_ci_cols = other_cols.clone();
                    other_ci_names.extend(meta.inst_names.clone());
                    other_ci_specs.extend(meta.inst_specs.clone());
                    other_ci_cols.extend(inst_cols.clone());
                    let (fnr, fck) = ds_fp(en_name, rows);
                    let s_e = fit_sub_lasso(
                        en_lbl.clone(),
                        en_name.clone(),
                        always_names.clone(),
                        always_specs.clone(),
                        always_cols.clone(),
                        other_ci_names,
                        other_ci_specs,
                        other_ci_cols,
                        &voi_cols[col_idx],
                        &vec![0.0; n],
                        None,
                        None,
                        None,
                        cluster_ids,
                        meta.n_clust,
                        None,
                        rows.to_vec(),
                        &cfg,
                        rng,
                        None,
                        None,
                        false,
                        fnr,
                        fck,
                    )?;
                    // Build fitted e_hat on selected controls+instruments for pred(e)
                    let mut sel_ci_cols = Vec::new();
                    for vn in s_e.selected_var_names() {
                        if let Some(&idx) = ctrl_name_to_idx.get(&vn) {
                            sel_ci_cols.push(ctrl_cols[idx].clone());
                        } else if let Some(&idx) = inst_name_to_idx.get(&vn) {
                            sel_ci_cols.push(inst_cols[idx].clone());
                        }
                    }
                    let e_res_ci = residualize_linear(&voi_cols[col_idx], &sel_ci_cols, None);
                    let e_hat: Vec<f64> = (0..n).map(|i| voi_cols[col_idx][i] - e_res_ci[i]).collect();
                    let pred_lbl = format!("pred({en_lbl})");
                    let mut pred_cfg = find_cfg_for(&pred_lbl, &pred_lbl, &meta.global_cfg, &meta.per_var_cfgs);
                    pred_cfg.model = LassoModel::Linear;
                    if pred_cfg.plugin_type != PluginType::Homoskedastic {
                        pred_cfg.plugin_type = PluginType::Heteroskedastic;
                    }
                    pred_cfg.offset_var = None;
                    pred_cfg.exposure_var = None;
                    pred_cfg.nolog = true;
                    if !meta.global_cfg.nolog {
                        println!("Estimating lasso for {pred_lbl} using {}", pred_cfg.selection.as_str());
                    }
                    let s_pe = fit_sub_lasso(
                        pred_lbl,
                        en_name.clone(),
                        always_names.clone(),
                        always_specs.clone(),
                        always_cols.clone(),
                        other_names.clone(),
                        other_specs.clone(),
                        other_cols.clone(),
                        &e_hat,
                        &vec![0.0; n],
                        None,
                        None,
                        None,
                        cluster_ids,
                        meta.n_clust,
                        None,
                        rows.to_vec(),
                        &pred_cfg,
                        rng,
                        None,
                        None,
                        false,
                        fnr,
                        fck,
                    )?;
                    sub_lassos.push(s_e);
                    sub_lassos.push(s_pe);
                }
            } else {
                // Non-IV DS / PO: one linear lasso per VOI
                // For dslogit/dspoisson/pologit/popoisson, weight each d_j lasso by G'(eta_tilde) from post-selection GLM on y
                let glm_weights: Option<Vec<f64>> = if matches!(
                    cmd,
                    LassoCmdKind::Dslogit
                        | LassoCmdKind::Dspoisson
                        | LassoCmdKind::Pologit
                        | LassoCmdKind::Popoisson
                ) {
                    let sel_y_cols = selected_cols_for_sub(&sub_lassos[0], &ctrl_cols, &ctrl_name_to_idx);
                    let (x_all, _) = filter_glm_controls(&voi_cols, &sel_y_cols, n);
                    let (_b_glm, _, eta_glm) = glm_fit_and_vce(model, &y, &offset, &x_all, "robust", cluster_ids)?;
                    Some(
                        eta_glm
                            .iter()
                            .map(|&ei| match model {
                                LassoModel::Logit => {
                                    let p = invlogit(ei);
                                    (p * (1.0 - p)).max(1e-6)
                                }
                                LassoModel::Poisson => ei.clamp(-25.0, 25.0).exp().max(1e-6),
                                _ => 1.0,
                            })
                            .collect(),
                    )
                } else {
                    None
                };

                for (vi, vname) in meta.voi_names.iter().enumerate() {
                    let lbl = voi_sublasso_label(vname);
                    let mut cfg = find_cfg_for(&lbl, vname, &meta.global_cfg, &meta.per_var_cfgs);
                    cfg.model = LassoModel::Linear;
                    if cfg.plugin_type != PluginType::Homoskedastic {
                        cfg.plugin_type = PluginType::Heteroskedastic;
                    }
                    cfg.offset_var = None;
                    cfg.exposure_var = None;
                    cfg.nolog = true;
                    if !meta.global_cfg.nolog {
                        println!("Estimating lasso for {lbl} using {}", cfg.selection.as_str());
                    }
                    let (fnr, fck) = ds_fp(vname, rows);
                    let s_v = fit_sub_lasso(
                        lbl,
                        vname.clone(),
                        always_names.clone(),
                        always_specs.clone(),
                        always_cols.clone(),
                        other_names.clone(),
                        other_specs.clone(),
                        other_cols.clone(),
                        &voi_cols[vi],
                        &vec![0.0; n],
                        glm_weights.as_deref(),
                        None,
                        None,
                        cluster_ids,
                        meta.n_clust,
                        None,
                        rows.to_vec(),
                        &cfg,
                        rng,
                        None,
                        None,
                        false,
                        fnr,
                        fck,
                    )?;
                    sub_lassos.push(s_v);
                }
            }
        } else {
            // Reestimate path: ensure postselection computed if needed
            for s in &mut sub_lassos {
                if let Some(pos) = s.grid.iter().position(|g| g.id == s.id_sel) {
                    ensure_postselection_for_entry(s, ds, pos)?;
                }
            }
        }

        // Record selected controls and instruments (include omitted alwaysvars base levels for reporting)
        let ctrl_sel = selected_names_set(&sub_lassos, &ctrl_name_to_idx);
        let ctrl_sel_report = selected_names_set_with_omitted(&sub_lassos, &ctrl_name_to_idx);
        let inst_sel = selected_names_set(&sub_lassos, &inst_name_to_idx);
        meta.k_controls_sel = ctrl_sel_report.len();
        meta.k_inst_sel = inst_sel.len();
        meta.controls_sel_names = ctrl_sel_report;
        meta.inst_sel_names = inst_sel.clone();

        // For `missingok`, expand the final estimation sample to all `base_rows` non-missing on selected controls/instruments.
        let final_rows_owned: Vec<usize>;
        let (y_f, offset_f, ctrl_f, inst_f, voi_f, cids_f_owned): (
            Vec<f64>,
            Vec<f64>,
            Vec<Vec<f64>>,
            Vec<Vec<f64>>,
            Vec<Vec<f64>>,
            Option<Vec<usize>>,
        );
        let (nf, y_ref, offset_ref, ctrl_ref, inst_ref, voi_ref, cids_ref) = if meta.missingok
            && !meta.base_rows.is_empty()
        {
            final_rows_owned = build_missingok_rows(
                ds,
                &meta.base_rows,
                &ctrl_sel,
                &inst_sel,
                &meta.controls_specs,
                &ctrl_name_to_idx,
                &meta.inst_specs,
                &inst_name_to_idx,
            );
            let fr = final_rows_owned.as_slice();
            y_f = fr.iter().map(|&r| ds.rows[r][y_col].as_number().unwrap_or(0.0)).collect();
            offset_f = if let Some(ref ov) = meta.offset_var {
                let oc = ds.column_index(ov)?;
                fr.iter().map(|&r| ds.rows[r][oc].as_number().unwrap_or(0.0)).collect()
            } else if let Some(ref ev) = meta.exposure_var {
                let ec = ds.column_index(ev)?;
                fr.iter()
                    .map(|&r| ds.rows[r][ec].as_number().unwrap_or(1.0).max(1e-300).ln())
                    .collect()
            } else {
                vec![0.0; fr.len()]
            };
            ctrl_f = eval_spec_cols(ds, &meta.controls_specs, fr);
            inst_f = eval_spec_cols(ds, &meta.inst_specs, fr);
            voi_f = eval_spec_cols(ds, &meta.voi_specs, fr);
            cids_f_owned = if let Some(ref cv) = meta.clustvar {
                let (c, nc) = parse_cluster_ids_local(ds, fr, cv)?;
                meta.n_clust = Some(nc);
                Some(c)
            } else {
                None
            };
            meta.est_rows = final_rows_owned.clone();
            meta.n_obs = fr.len();
            (
                fr.len(),
                y_f.as_slice(),
                offset_f.as_slice(),
                ctrl_f.as_slice(),
                inst_f.as_slice(),
                voi_f.as_slice(),
                cids_f_owned.as_deref(),
            )
        } else {
            meta.est_rows = rows.to_vec();
            meta.n_obs = n;
            (
                n,
                y.as_slice(),
                offset.as_slice(),
                ctrl_cols.as_slice(),
                inst_cols.as_slice(),
                voi_cols.as_slice(),
                cluster_ids,
            )
        };

        // Final inference step
        match cmd {
            LassoCmdKind::Dsregress => {
                let mut x_final = voi_ref.to_vec();
                let mut sel_ctrl_cols: Vec<Vec<f64>> = ctrl_sel
                    .iter()
                    .filter_map(|nm| ctrl_name_to_idx.get(nm).map(|&i| ctrl_ref[i].clone()))
                    .collect();
                // Drop collinear controls relative to [1, d]
                let mut check = voi_ref.to_vec();
                let base_len = check.len();
                check.append(&mut sel_ctrl_cols);
                let (keep, _) = filter_collinear_always(&check, nf, false);
                for ki in keep {
                    if ki >= base_len {
                        x_final.push(check[ki].clone());
                    }
                }
                let (beta, vcov, _) =
                    ols_fit_and_vce(y_ref, &x_final, &meta.vce_type, cids_ref, true)?;
                let b_sub = beta[..n_voi].to_vec();
                let v_sub: Vec<Vec<f64>> = (0..n_voi)
                    .map(|a| vcov[a][..n_voi].to_vec())
                    .collect();
                (b_sub, v_sub)
            }
            LassoCmdKind::Dslogit | LassoCmdKind::Dspoisson => {
                let sel_ctrl_cols: Vec<Vec<f64>> = ctrl_sel
                    .iter()
                    .filter_map(|nm| ctrl_name_to_idx.get(nm).map(|&i| ctrl_ref[i].clone()))
                    .collect();
                let (x_final, _) = filter_glm_controls(voi_ref, &sel_ctrl_cols, nf);
                let (beta, vcov, _) =
                    glm_fit_and_vce(model, y_ref, offset_ref, &x_final, &meta.vce_type, cids_ref)?;
                let b_sub = beta[..n_voi].to_vec();
                let v_sub: Vec<Vec<f64>> = (0..n_voi)
                    .map(|a| vcov[a][..n_voi].to_vec())
                    .collect();
                (b_sub, v_sub)
            }
            LassoCmdKind::Poregress => {
                let y_sel = selected_cols_for_sub(&sub_lassos[0], ctrl_ref, &ctrl_name_to_idx);
                let y_tilde = residualize_linear(y_ref, &y_sel, None);
                let mut d_tildes = Vec::with_capacity(n_voi);
                for vi in 0..n_voi {
                    let d_sel = selected_cols_for_sub(&sub_lassos[1 + vi], ctrl_ref, &ctrl_name_to_idx);
                    d_tildes.push(residualize_linear(&voi_ref[vi], &d_sel, None));
                }
                let v_cols = if meta.semi { voi_ref } else { d_tildes.as_slice() };
                linear_gmm_solve(&y_tilde, v_cols, &d_tildes, &meta.vce_type, cids_ref)?
            }
            LassoCmdKind::Pologit | LassoCmdKind::Popoisson => {
                let y_sel = selected_cols_for_sub(&sub_lassos[0], ctrl_ref, &ctrl_name_to_idx);
                let (x_glm, kept_y_idx) = filter_glm_controls(voi_ref, &y_sel, nf);
                let (b_glm, _, eta_full) =
                    glm_fit_and_vce(model, y_ref, offset_ref, &x_glm, &meta.vce_type, cids_ref)?;
                let d_bar: Vec<f64> = (0..n_voi)
                    .map(|a| voi_ref[a].iter().sum::<f64>() / (nf.max(1) as f64))
                    .collect();
                let voi_c: Vec<Vec<f64>> = (0..n_voi)
                    .map(|a| voi_ref[a].iter().map(|&v| v - d_bar[a]).collect())
                    .collect();
                let shift: f64 = (0..n_voi).map(|a| d_bar[a] * b_glm[a]).sum();
                // eta_ctrl = offset + intercept + d_bar' b_glm + X_sel_y * beta_ctrl
                let mut eta_ctrl = vec![0.0; nf];
                let b0 = *b_glm.last().unwrap_or(&0.0);
                for i in 0..nf {
                    let mut e = offset_ref[i] + b0 + shift;
                    for (k, &orig_idx) in kept_y_idx.iter().enumerate() {
                        e += b_glm[n_voi + k] * y_sel[orig_idx][i];
                    }
                    eta_ctrl[i] = e;
                }
                let glm_w: Vec<f64> = eta_full
                    .iter()
                    .map(|&ei| match model {
                        LassoModel::Logit => {
                            let p = invlogit(ei);
                            (p * (1.0 - p)).max(1e-6)
                        }
                        LassoModel::Poisson => ei.clamp(-25.0, 25.0).exp().max(1e-6),
                        _ => 1.0,
                    })
                    .collect();
                let mut z_tildes = Vec::with_capacity(n_voi);
                for vi in 0..n_voi {
                    let d_sel = selected_cols_for_sub(&sub_lassos[1 + vi], ctrl_ref, &ctrl_name_to_idx);
                    z_tildes.push(residualize_linear(&voi_ref[vi], &d_sel, Some(&glm_w)));
                }
                solve_glm_orthogonal_gmm(
                    model,
                    y_ref,
                    &voi_c,
                    &z_tildes,
                    &eta_ctrl,
                    &b_glm[..n_voi],
                    &meta.vce_type,
                    cids_ref,
                )?
            }
            LassoCmdKind::Poivregress => {
                // y_tilde uses controls selected by y
                let y_sel = selected_cols_for_sub(&sub_lassos[0], ctrl_ref, &ctrl_name_to_idx);
                let y_tilde = residualize_linear(y_ref, &y_sel, None);
                let mut v_tildes = Vec::with_capacity(n_exog + n_endog);
                let mut w_tildes = Vec::with_capacity(n_exog + n_endog);
                for ex_i in 0..n_exog {
                    let s_ex = &sub_lassos[1 + ex_i];
                    let sel = selected_cols_for_sub(s_ex, ctrl_ref, &ctrl_name_to_idx);
                    let dt = residualize_linear(&voi_ref[ex_i], &sel, None);
                    v_tildes.push(dt.clone());
                    w_tildes.push(dt);
                }
                for en_i in 0..n_endog {
                    let s_e = &sub_lassos[1 + n_exog + 2 * en_i];
                    let s_pe = &sub_lassos[1 + n_exog + 2 * en_i + 1];
                    let mut sel_ci = Vec::new();
                    for vn in s_e.selected_var_names() {
                        if let Some(&idx) = ctrl_name_to_idx.get(&vn) {
                            sel_ci.push(ctrl_ref[idx].clone());
                        } else if let Some(&idx) = inst_name_to_idx.get(&vn) {
                            sel_ci.push(inst_ref[idx].clone());
                        }
                    }
                    let e_raw = &voi_ref[n_exog + en_i];
                    let e_res_ci = residualize_linear(e_raw, &sel_ci, None);
                    let e_hat: Vec<f64> = (0..nf).map(|i| e_raw[i] - e_res_ci[i]).collect();
                    let sel_pe = selected_cols_for_sub(s_pe, ctrl_ref, &ctrl_name_to_idx);
                    let z_e = residualize_linear(&e_hat, &sel_pe, None);
                    let e_tilde = residualize_linear(e_raw, &sel_pe, None);
                    v_tildes.push(e_tilde);
                    w_tildes.push(z_e);
                }
                linear_gmm_solve(&y_tilde, &v_tildes, &w_tildes, &meta.vce_type, cids_ref)?
            }
            _ => unreachable!(),
        }
    } else {
        // ---- XPO (Cross-fit partialing out / DML) ----
        let kf = meta.k_folds.max(2).min(n);
        let nr = meta.k_resample.max(1);
        let use_dml1 = meta.technique.eq_ignore_ascii_case("dml1");

        let find_existing = |subs: &[SubLasso], lbl: &str, k: usize, r: usize| -> Result<SubLasso, String> {
            subs.iter()
                .find(|s| s.label.eq_ignore_ascii_case(lbl) && s.xfold == Some(k) && s.resample == Some(r))
                .cloned()
                .ok_or_else(|| rc_err(498, format!("sub-lasso {lbl} (resample {r}, fold {k}) not found")))
        };

        let existing_xpo = if reusing { sub_lassos.clone() } else { Vec::new() };
        let saved_folds = meta.xpo_folds.clone();
        if !reusing {
            sub_lassos.clear();
            meta.xpo_folds.clear();
        }

        // Phase 1: obtain (fit or reuse) all fold sub-lassos on `lasso_rows`
        let mut per_r_folds: Vec<Vec<usize>> = Vec::with_capacity(nr);
        if !reusing {
            for r in 1..=nr {
                let folds = assign_folds(n, kf, cluster_ids, rng);
                meta.xpo_folds.push(folds.clone());
                per_r_folds.push(folds);
                for k in 1..=kf {
                    if !meta.global_cfg.nolog {
                        println!("Resample {r} of {nr} ...");
                        println!("Cross-fit fold {k} of {kf} ...");
                    }
                    let tr_idx: Vec<usize> = (0..n).filter(|&i| per_r_folds[r - 1][i] != k - 1).collect();
                    let va_idx: Vec<usize> = (0..n).filter(|&i| per_r_folds[r - 1][i] == k - 1).collect();
                    if tr_idx.len() < 4 || va_idx.is_empty() {
                        continue;
                    }
                    let y_tr = slice_vec(&y, &tr_idx);
                    let off_tr = slice_vec(&offset, &tr_idx);
                    let cids_tr = slice_cids(&tr_idx);
                    let n_cl_tr = cids_tr
                        .as_ref()
                        .map(|c| c.iter().copied().collect::<BTreeSet<_>>().len());
                    let tr_rows_ds: Vec<usize> = tr_idx.iter().map(|&i| rows[i]).collect();

                    let always_tr = slice_cols(&always_cols, &tr_idx);
                    let other_tr = slice_cols(&other_cols, &tr_idx);
                    let ctrl_tr = slice_cols(&ctrl_cols, &tr_idx);
                    let inst_tr = slice_cols(&inst_cols, &tr_idx);
                    let voi_tr = slice_cols(&voi_cols, &tr_idx);

                    let mut dep_cfg = find_cfg_for(&depvar, &depvar, &meta.global_cfg, &meta.per_var_cfgs);
                    dep_cfg.model = model;
                    dep_cfg.offset_var = meta.offset_var.clone();
                    dep_cfg.exposure_var = meta.exposure_var.clone();
                    dep_cfg.nolog = true;
                    let (fnr, fck) = ds_fp(&depvar, &tr_rows_ds);
                    let s_dep = fit_sub_lasso(
                        depvar.clone(),
                        depvar.clone(),
                        always_names.clone(),
                        always_specs.clone(),
                        always_tr.clone(),
                        other_names.clone(),
                        other_specs.clone(),
                        other_tr.clone(),
                        &y_tr,
                        &off_tr,
                        None,
                        None,
                        None,
                        cids_tr.as_deref(),
                        n_cl_tr,
                        None,
                        tr_rows_ds.clone(),
                        &dep_cfg,
                        rng,
                        Some(k),
                        Some(r),
                        false,
                        fnr,
                        fck,
                    )?;
                    let glm_w_tr: Option<Vec<f64>> = if matches!(cmd, LassoCmdKind::Xpologit | LassoCmdKind::Xpopoisson) {
                        let sel_y_tr = selected_cols_for_sub(&s_dep, &ctrl_tr, &ctrl_name_to_idx);
                        let (x_glm_tr, _) = filter_glm_controls(&voi_tr, &sel_y_tr, tr_idx.len());
                        let (_b_glm, _, eta_tr) = glm_fit_and_vce(
                            model,
                            &y_tr,
                            &off_tr,
                            &x_glm_tr,
                            "robust",
                            cids_tr.as_deref(),
                        )?;
                        Some(
                            eta_tr
                                .iter()
                                .map(|&ei| match model {
                                    LassoModel::Logit => {
                                        let p = invlogit(ei);
                                        (p * (1.0 - p)).max(1e-6)
                                    }
                                    LassoModel::Poisson => ei.clamp(-25.0, 25.0).exp().max(1e-6),
                                    _ => 1.0,
                                })
                                .collect(),
                        )
                    } else {
                        None
                    };
                    sub_lassos.push(s_dep);

                    if cmd.is_iv() {
                        for (ex_i, ex_name) in meta.exog_vars.iter().enumerate() {
                            let lbl = format!("pred({})", voi_sublasso_label(ex_name));
                            let mut cfg = find_cfg_for(&lbl, ex_name, &meta.global_cfg, &meta.per_var_cfgs);
                            cfg.model = LassoModel::Linear;
                            if cfg.plugin_type != PluginType::Homoskedastic {
                                cfg.plugin_type = PluginType::Heteroskedastic;
                            }
                            cfg.offset_var = None;
                            cfg.exposure_var = None;
                            cfg.nolog = true;
                            let (fnr, fck) = ds_fp(ex_name, &tr_rows_ds);
                            let s_ex = fit_sub_lasso(
                                lbl,
                                ex_name.clone(),
                                always_names.clone(),
                                always_specs.clone(),
                                always_tr.clone(),
                                other_names.clone(),
                                other_specs.clone(),
                                other_tr.clone(),
                                &voi_tr[ex_i],
                                &vec![0.0; tr_idx.len()],
                                None,
                                None,
                                None,
                                cids_tr.as_deref(),
                                n_cl_tr,
                                None,
                                tr_rows_ds.clone(),
                                &cfg,
                                rng,
                                Some(k),
                                Some(r),
                                false,
                                fnr,
                                fck,
                            )?;
                            sub_lassos.push(s_ex);
                        }
                        for (en_i, en_name) in meta.endog_vars.iter().enumerate() {
                            let col_idx = n_exog + en_i;
                            let en_lbl = voi_sublasso_label(en_name);
                            let mut cfg = find_cfg_for(&en_lbl, en_name, &meta.global_cfg, &meta.per_var_cfgs);
                            cfg.model = LassoModel::Linear;
                            if cfg.plugin_type != PluginType::Homoskedastic {
                                cfg.plugin_type = PluginType::Heteroskedastic;
                            }
                            cfg.offset_var = None;
                            cfg.exposure_var = None;
                            cfg.nolog = true;
                            let mut other_ci_names = other_names.clone();
                            let mut other_ci_specs = other_specs.clone();
                            let mut other_ci_tr = other_tr.clone();
                            other_ci_names.extend(meta.inst_names.clone());
                            other_ci_specs.extend(meta.inst_specs.clone());
                            other_ci_tr.extend(inst_tr.clone());
                            let (fnr, fck) = ds_fp(en_name, &tr_rows_ds);
                            let s_e = fit_sub_lasso(
                                en_lbl.clone(),
                                en_name.clone(),
                                always_names.clone(),
                                always_specs.clone(),
                                always_tr.clone(),
                                other_ci_names,
                                other_ci_specs,
                                other_ci_tr,
                                &voi_tr[col_idx],
                                &vec![0.0; tr_idx.len()],
                                None,
                                None,
                                None,
                                cids_tr.as_deref(),
                                n_cl_tr,
                                None,
                                tr_rows_ds.clone(),
                                &cfg,
                                rng,
                                Some(k),
                                Some(r),
                                false,
                                fnr,
                                fck,
                            )?;
                            let mut sel_ci_tr = Vec::new();
                            for vn in s_e.selected_var_names() {
                                if let Some(&idx) = ctrl_name_to_idx.get(&vn) {
                                    sel_ci_tr.push(ctrl_tr[idx].clone());
                                } else if let Some(&idx) = inst_name_to_idx.get(&vn) {
                                    sel_ci_tr.push(inst_tr[idx].clone());
                                }
                            }
                            let e_res_tr = residualize_linear(&voi_tr[col_idx], &sel_ci_tr, None);
                            let e_hat_tr: Vec<f64> = (0..tr_idx.len()).map(|i| voi_tr[col_idx][i] - e_res_tr[i]).collect();

                            let pred_lbl = format!("pred({en_lbl})");
                            let mut pred_cfg = find_cfg_for(&pred_lbl, &pred_lbl, &meta.global_cfg, &meta.per_var_cfgs);
                            pred_cfg.model = LassoModel::Linear;
                            if pred_cfg.plugin_type != PluginType::Homoskedastic {
                                pred_cfg.plugin_type = PluginType::Heteroskedastic;
                            }
                            pred_cfg.offset_var = None;
                            pred_cfg.exposure_var = None;
                            pred_cfg.nolog = true;
                            let s_pe = fit_sub_lasso(
                                pred_lbl,
                                en_name.clone(),
                                always_names.clone(),
                                always_specs.clone(),
                                always_tr.clone(),
                                other_names.clone(),
                                other_specs.clone(),
                                other_tr.clone(),
                                &e_hat_tr,
                                &vec![0.0; tr_idx.len()],
                                None,
                                None,
                                None,
                                cids_tr.as_deref(),
                                n_cl_tr,
                                None,
                                tr_rows_ds.clone(),
                                &pred_cfg,
                                rng,
                                Some(k),
                                Some(r),
                                false,
                                fnr,
                                fck,
                            )?;
                            sub_lassos.push(s_e);
                            sub_lassos.push(s_pe);
                        }
                    } else {
                        for (vi, vname) in meta.voi_names.iter().enumerate() {
                            let lbl = voi_sublasso_label(vname);
                            let mut cfg = find_cfg_for(&lbl, vname, &meta.global_cfg, &meta.per_var_cfgs);
                            cfg.model = LassoModel::Linear;
                            if cfg.plugin_type != PluginType::Homoskedastic {
                                cfg.plugin_type = PluginType::Heteroskedastic;
                            }
                            cfg.offset_var = None;
                            cfg.exposure_var = None;
                            cfg.nolog = true;
                            let (fnr, fck) = ds_fp(vname, &tr_rows_ds);
                            let s_v = fit_sub_lasso(
                                lbl,
                                vname.clone(),
                                always_names.clone(),
                                always_specs.clone(),
                                always_tr.clone(),
                                other_names.clone(),
                                other_specs.clone(),
                                other_tr.clone(),
                                &voi_tr[vi],
                                &vec![0.0; tr_idx.len()],
                                glm_w_tr.as_deref(),
                                None,
                                None,
                                cids_tr.as_deref(),
                                n_cl_tr,
                                None,
                                tr_rows_ds.clone(),
                                &cfg,
                                rng,
                                Some(k),
                                Some(r),
                                false,
                                fnr,
                                fck,
                            )?;
                            sub_lassos.push(s_v);
                        }
                    }
                }
            }
        } else {
            sub_lassos = existing_xpo;
            for r in 1..=nr {
                let folds = saved_folds
                    .get(r - 1)
                    .filter(|f| f.len() == n)
                    .cloned()
                    .unwrap_or_else(|| assign_folds(n, kf, cluster_ids, rng));
                per_r_folds.push(folds);
            }
            if meta.xpo_folds.len() != nr {
                meta.xpo_folds = per_r_folds.clone();
            }
        }

        let ctrl_sel_plain = selected_names_set(&sub_lassos, &ctrl_name_to_idx);
        let ctrl_sel = selected_names_set_with_omitted(&sub_lassos, &ctrl_name_to_idx);
        let inst_sel = selected_names_set(&sub_lassos, &inst_name_to_idx);
        meta.k_controls_sel = ctrl_sel.len();
        meta.k_inst_sel = inst_sel.len();
        meta.controls_sel_names = ctrl_sel;
        meta.inst_sel_names = inst_sel.clone();

        // Determine final evaluation sample (expanded under `missingok` to include rows non-missing on selected controls/instruments).
        let final_rows_owned: Vec<usize>;
        let (y_f, offset_f, ctrl_f, inst_f, voi_f, cids_f_owned): (
            Vec<f64>,
            Vec<f64>,
            Vec<Vec<f64>>,
            Vec<Vec<f64>>,
            Vec<Vec<f64>>,
            Option<Vec<usize>>,
        );
        let (nf, y_ref, offset_ref, ctrl_ref, inst_ref, voi_ref, cids_ref, final_folds_all) =
            if meta.missingok && !meta.base_rows.is_empty() {
                final_rows_owned = build_missingok_rows(
                    ds,
                    &meta.base_rows,
                    &ctrl_sel_plain,
                    &inst_sel,
                    &meta.controls_specs,
                    &ctrl_name_to_idx,
                    &meta.inst_specs,
                    &inst_name_to_idx,
                );
                let fr = final_rows_owned.as_slice();
                y_f = fr.iter().map(|&r| ds.rows[r][y_col].as_number().unwrap_or(0.0)).collect();
                offset_f = if let Some(ref ov) = meta.offset_var {
                    let oc = ds.column_index(ov)?;
                    fr.iter().map(|&r| ds.rows[r][oc].as_number().unwrap_or(0.0)).collect()
                } else if let Some(ref ev) = meta.exposure_var {
                    let ec = ds.column_index(ev)?;
                    fr.iter()
                        .map(|&r| ds.rows[r][ec].as_number().unwrap_or(1.0).max(1e-300).ln())
                        .collect()
                } else {
                    vec![0.0; fr.len()]
                };
                ctrl_f = eval_spec_cols(ds, &meta.controls_specs, fr);
                inst_f = eval_spec_cols(ds, &meta.inst_specs, fr);
                voi_f = eval_spec_cols(ds, &meta.voi_specs, fr);
                cids_f_owned = if let Some(ref cv) = meta.clustvar {
                    let (c, nc) = parse_cluster_ids_local(ds, fr, cv)?;
                    meta.n_clust = Some(nc);
                    Some(c)
                } else {
                    None
                };
                let mapped: Vec<Vec<usize>> = per_r_folds
                    .iter()
                    .map(|lf| {
                        map_folds_to_final_rows(ds, rows, lf, fr, kf, meta.clustvar.as_deref())
                    })
                    .collect();
                meta.est_rows = final_rows_owned.clone();
                meta.n_obs = fr.len();
                (
                    fr.len(),
                    y_f.as_slice(),
                    offset_f.as_slice(),
                    ctrl_f.as_slice(),
                    inst_f.as_slice(),
                    voi_f.as_slice(),
                    cids_f_owned.as_deref(),
                    mapped,
                )
            } else {
                meta.est_rows = rows.to_vec();
                meta.n_obs = n;
                (
                    n,
                    y.as_slice(),
                    offset.as_slice(),
                    ctrl_cols.as_slice(),
                    inst_cols.as_slice(),
                    voi_cols.as_slice(),
                    cluster_ids,
                    per_r_folds,
                )
            };

        let slice_cids_f = |idxs: &[usize]| -> Option<Vec<usize>> {
            cids_ref.map(|c| idxs.iter().map(|&i| c[i]).collect())
        };

        // Phase 2: compute out-of-fold nuisance predictions & DML1/DML2 estimates using `sub_lassos`
        let mut res_alphas: Vec<Vec<f64>> = Vec::with_capacity(nr);
        let mut res_vcovs: Vec<Vec<Vec<f64>>> = Vec::with_capacity(nr);
        for (r_idx, folds) in final_folds_all.iter().enumerate() {
            let r = r_idx + 1;
            let mut y_tilde = vec![0.0; nf];
            let mut eta_ctrl = vec![0.0; nf];
            let mut voi_c: Vec<Vec<f64>> = vec![vec![0.0; nf]; n_voi];
            let mut d_tildes: Vec<Vec<f64>> = vec![vec![0.0; nf]; n_voi];
            let mut v_tildes: Vec<Vec<f64>> = vec![vec![0.0; nf]; n_voi];

            let mut fold_alphas: Vec<Vec<f64>> = Vec::new();
            let mut fold_vcovs: Vec<Vec<Vec<f64>>> = Vec::new();
            let mut sum_b_glm = vec![0.0; n_voi];
            let mut n_b_glm = 0usize;

            for k in 1..=kf {
                let tr_idx: Vec<usize> = (0..nf).filter(|&i| folds[i] != k - 1).collect();
                let va_idx: Vec<usize> = (0..nf).filter(|&i| folds[i] == k - 1).collect();
                if tr_idx.len() < 4 || va_idx.is_empty() {
                    continue;
                }
                let Ok(s_dep) = find_existing(&sub_lassos, &depvar, k, r) else {
                    continue;
                };
                let y_tr = slice_vec(y_ref, &tr_idx);
                let y_va = slice_vec(y_ref, &va_idx);
                let off_tr = slice_vec(offset_ref, &tr_idx);
                let off_va = slice_vec(offset_ref, &va_idx);
                let cids_tr = slice_cids_f(&tr_idx);
                let ctrl_tr = slice_cols(ctrl_ref, &tr_idx);
                let ctrl_va = slice_cols(ctrl_ref, &va_idx);
                let inst_tr = slice_cols(inst_ref, &tr_idx);
                let inst_va = slice_cols(inst_ref, &va_idx);
                let voi_tr = slice_cols(voi_ref, &tr_idx);
                let voi_va = slice_cols(voi_ref, &va_idx);

                let sel_y_tr = selected_cols_for_sub(&s_dep, &ctrl_tr, &ctrl_name_to_idx);
                let sel_y_va = selected_cols_for_sub(&s_dep, &ctrl_va, &ctrl_name_to_idx);

                let mut glm_w_tr: Option<Vec<f64>> = None;
                let mut fold_b_glm = vec![0.0; n_voi];
                if matches!(cmd, LassoCmdKind::Xpologit | LassoCmdKind::Xpopoisson) {
                    let (x_glm_tr, kept_y_idx) =
                        filter_glm_controls(&voi_tr, &sel_y_tr, tr_idx.len());
                    let (b_glm, _, eta_tr) = glm_fit_and_vce(
                        model,
                        &y_tr,
                        &off_tr,
                        &x_glm_tr,
                        "robust",
                        cids_tr.as_deref(),
                    )?;
                    fold_b_glm = b_glm[..n_voi].to_vec();
                    for a in 0..n_voi {
                        sum_b_glm[a] += fold_b_glm[a];
                    }
                    n_b_glm += 1;
                    let d_bar_k: Vec<f64> = (0..n_voi)
                        .map(|a| voi_tr[a].iter().sum::<f64>() / (tr_idx.len().max(1) as f64))
                        .collect();
                    let shift_k: f64 = (0..n_voi).map(|a| d_bar_k[a] * fold_b_glm[a]).sum();
                    let b0 = *b_glm.last().unwrap_or(&0.0);
                    for (pos, &gi) in va_idx.iter().enumerate() {
                        let mut e = off_va[pos] + b0 + shift_k;
                        for (c_idx, &orig_idx) in kept_y_idx.iter().enumerate() {
                            e += b_glm[n_voi + c_idx] * sel_y_va[orig_idx][pos];
                        }
                        eta_ctrl[gi] = e;
                        for a in 0..n_voi {
                            voi_c[a][gi] = voi_va[a][pos] - d_bar_k[a];
                        }
                    }
                    glm_w_tr = Some(
                        eta_tr
                            .iter()
                            .map(|&ei| match model {
                                LassoModel::Logit => {
                                    let p = invlogit(ei);
                                    (p * (1.0 - p)).max(1e-6)
                                }
                                LassoModel::Poisson => ei.clamp(-25.0, 25.0).exp().max(1e-6),
                                _ => 1.0,
                            })
                            .collect(),
                    );
                } else {
                    let yr = predict_out_of_fold_linear(&y_tr, &sel_y_tr, &sel_y_va, &y_va, None);
                    for (pos, &gi) in va_idx.iter().enumerate() {
                        y_tilde[gi] = yr[pos];
                    }
                }

                if cmd.is_iv() {
                    for (ex_i, ex_name) in meta.exog_vars.iter().enumerate() {
                        let lbl = format!("pred({})", voi_sublasso_label(ex_name));
                        let s_ex = find_existing(&sub_lassos, &lbl, k, r)?;
                        let sel_tr = selected_cols_for_sub(&s_ex, &ctrl_tr, &ctrl_name_to_idx);
                        let sel_va = selected_cols_for_sub(&s_ex, &ctrl_va, &ctrl_name_to_idx);
                        let dt = predict_out_of_fold_linear(&voi_tr[ex_i], &sel_tr, &sel_va, &voi_va[ex_i], None);
                        for (pos, &gi) in va_idx.iter().enumerate() {
                            v_tildes[ex_i][gi] = dt[pos];
                            d_tildes[ex_i][gi] = dt[pos];
                        }
                    }
                    for (en_i, en_name) in meta.endog_vars.iter().enumerate() {
                        let col_idx = n_exog + en_i;
                        let en_lbl = voi_sublasso_label(en_name);
                        let pred_lbl = format!("pred({en_lbl})");
                        let s_e = find_existing(&sub_lassos, &en_lbl, k, r)?;
                        let s_pe = find_existing(&sub_lassos, &pred_lbl, k, r)?;
                        let mut sel_ci_tr = Vec::new();
                        let mut sel_ci_va = Vec::new();
                        for vn in s_e.selected_var_names() {
                            if let Some(&idx) = ctrl_name_to_idx.get(&vn) {
                                sel_ci_tr.push(ctrl_tr[idx].clone());
                                sel_ci_va.push(ctrl_va[idx].clone());
                            } else if let Some(&idx) = inst_name_to_idx.get(&vn) {
                                sel_ci_tr.push(inst_tr[idx].clone());
                                sel_ci_va.push(inst_va[idx].clone());
                            }
                        }
                        let e_res_tr = residualize_linear(&voi_tr[col_idx], &sel_ci_tr, None);
                        let e_hat_tr: Vec<f64> = (0..tr_idx.len()).map(|i| voi_tr[col_idx][i] - e_res_tr[i]).collect();
                        let e_res_va = predict_out_of_fold_linear(&voi_tr[col_idx], &sel_ci_tr, &sel_ci_va, &voi_va[col_idx], None);
                        let e_hat_va: Vec<f64> = (0..va_idx.len()).map(|i| voi_va[col_idx][i] - e_res_va[i]).collect();

                        let sel_pe_tr = selected_cols_for_sub(&s_pe, &ctrl_tr, &ctrl_name_to_idx);
                        let sel_pe_va = selected_cols_for_sub(&s_pe, &ctrl_va, &ctrl_name_to_idx);
                        let z_e = predict_out_of_fold_linear(&e_hat_tr, &sel_pe_tr, &sel_pe_va, &e_hat_va, None);
                        let e_t = predict_out_of_fold_linear(&voi_tr[col_idx], &sel_pe_tr, &sel_pe_va, &voi_va[col_idx], None);
                        for (pos, &gi) in va_idx.iter().enumerate() {
                            v_tildes[col_idx][gi] = e_t[pos];
                            d_tildes[col_idx][gi] = z_e[pos];
                        }
                    }
                } else {
                    for (vi, vname) in meta.voi_names.iter().enumerate() {
                        let lbl = voi_sublasso_label(vname);
                        let s_v = find_existing(&sub_lassos, &lbl, k, r)?;
                        let sel_v_tr = selected_cols_for_sub(&s_v, &ctrl_tr, &ctrl_name_to_idx);
                        let sel_v_va = selected_cols_for_sub(&s_v, &ctrl_va, &ctrl_name_to_idx);
                        let dt = predict_out_of_fold_linear(
                            &voi_tr[vi],
                            &sel_v_tr,
                            &sel_v_va,
                            &voi_va[vi],
                            glm_w_tr.as_deref(),
                        );
                        for (pos, &gi) in va_idx.iter().enumerate() {
                            d_tildes[vi][gi] = dt[pos];
                            v_tildes[vi][gi] = if meta.semi { voi_va[vi][pos] } else { dt[pos] };
                        }
                    }
                }

                if use_dml1 {
                    let cids_va = slice_cids_f(&va_idx);
                    match cmd {
                        LassoCmdKind::Xporegress | LassoCmdKind::Xpoivregress => {
                            let yv = slice_vec(&y_tilde, &va_idx);
                            let vv = slice_cols(&v_tildes, &va_idx);
                            let dv = slice_cols(&d_tildes, &va_idx);
                            let (a_k, v_k) =
                                linear_gmm_solve(&yv, &vv, &dv, &meta.vce_type, cids_va.as_deref())?;
                            fold_alphas.push(a_k);
                            fold_vcovs.push(v_k);
                        }
                        LassoCmdKind::Xpologit | LassoCmdKind::Xpopoisson => {
                            let ec = slice_vec(&eta_ctrl, &va_idx);
                            let vc_va = slice_cols(&voi_c, &va_idx);
                            let dv = slice_cols(&d_tildes, &va_idx);
                            let a_k = solve_glm_orthogonal_root(
                                model,
                                &y_va,
                                &vc_va,
                                &dv,
                                &ec,
                                &fold_b_glm,
                            )?;
                            fold_alphas.push(a_k);
                        }
                        _ => unreachable!(),
                    };
                }
            }

            let avg_b_glm: Vec<f64> = if n_b_glm > 0 {
                sum_b_glm.iter().map(|&v| v / n_b_glm as f64).collect()
            } else {
                vec![0.0; n_voi]
            };
            let (a_r, v_r) = if use_dml1 && !fold_alphas.is_empty() {
                let m = fold_alphas.len() as f64;
                let mut am = vec![0.0; n_voi];
                for a_k in &fold_alphas {
                    for a in 0..n_voi {
                        am[a] += a_k[a] / m;
                    }
                }
                let vm = match cmd {
                    LassoCmdKind::Xpologit | LassoCmdKind::Xpopoisson => glm_orthogonal_vce(
                        model,
                        y_ref,
                        &voi_c,
                        &d_tildes,
                        &eta_ctrl,
                        &am,
                        &meta.vce_type,
                        cids_ref,
                    )?,
                    _ => {
                        let mut vm = vec![vec![0.0; n_voi]; n_voi];
                        for v_k in &fold_vcovs {
                            for a in 0..n_voi {
                                for b in 0..n_voi {
                                    vm[a][b] += v_k[a][b] / (m * m);
                                }
                            }
                        }
                        vm
                    }
                };
                (am, vm)
            } else {
                match cmd {
                    LassoCmdKind::Xporegress | LassoCmdKind::Xpoivregress => {
                        linear_gmm_solve(&y_tilde, &v_tildes, &d_tildes, &meta.vce_type, cids_ref)?
                    }
                    LassoCmdKind::Xpologit | LassoCmdKind::Xpopoisson => solve_glm_orthogonal_gmm(
                        model,
                        y_ref,
                        &voi_c,
                        &d_tildes,
                        &eta_ctrl,
                        &avg_b_glm,
                        &meta.vce_type,
                        cids_ref,
                    )?,
                    _ => unreachable!(),
                }
            };
            res_alphas.push(a_r);
            res_vcovs.push(v_r);
        }

        if res_alphas.len() == 1 {
            (res_alphas.pop().unwrap(), res_vcovs.pop().unwrap())
        } else {
            // Median aggregation across resamples (Chernozhukov et al. 2018)
            let mut a_med = vec![0.0; n_voi];
            for j in 0..n_voi {
                let mut vals: Vec<f64> = res_alphas.iter().map(|a| a[j]).collect();
                vals.sort_by(|x, y| x.total_cmp(y));
                let mid = vals.len() / 2;
                a_med[j] = if vals.len() % 2 == 1 {
                    vals[mid]
                } else {
                    0.5 * (vals[mid - 1] + vals[mid])
                };
            }
            let mut v_med = vec![vec![0.0; n_voi]; n_voi];
            for i in 0..n_voi {
                for j in 0..n_voi {
                    let mut vals: Vec<f64> = res_alphas
                        .iter()
                        .zip(res_vcovs.iter())
                        .map(|(a, v)| v[i][j] + (a[i] - a_med[i]) * (a[j] - a_med[j]))
                        .collect();
                    vals.sort_by(|x, y| x.total_cmp(y));
                    let mid = vals.len() / 2;
                    v_med[i][j] = if vals.len() % 2 == 1 {
                        vals[mid]
                    } else {
                        0.5 * (vals[mid - 1] + vals[mid])
                    };
                }
            }
            (a_med, v_med)
        }
    };

    let (chi2, df, pval) = wald_joint_test(&alpha_vec, &v_mat);
    meta.e_b = alpha_vec;
    meta.e_v = v_mat;
    meta.wald_chi2 = chi2;
    meta.wald_df = df;
    meta.wald_p = pval;

    Ok(LassoState {
        cmd,
        cmdline,
        depvar,
        main: None,
        sub_lassos,
        inference: Some(meta.clone()),
    })
}
