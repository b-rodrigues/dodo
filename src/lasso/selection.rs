use crate::dataset::Dataset;
use crate::errors::rc_err;
use crate::output::println;
use crate::rng::Mt64;

use super::solver::{
    compute_deviance, compute_lambda_gmax, compute_null_deviance, filter_collinear_always,
    fit_null_intercept_glm, fit_postselection, norm_inv, normalize_weights,
    solve_glm_or_cox_cd, solve_linear_cd, solve_sqrtlasso_cd, unwind_standardization, CoxData,
    StdDesign,
};
use super::{
    dataset_depvar_checksum, AdaptiveInit, CrossGridMode, GridEntry, LassoFitConfig, LassoModel,
    LassoTermSpec, NoMinPolicy, PluginType, SelectionMethod, SubLasso,
};

/// Build deterministic k-fold assignment using MT19937-64 (cluster-aware if `cluster_ids` given).
pub fn assign_folds(
    n: usize,
    folds: usize,
    cluster_ids: Option<&[usize]>,
    rng: &mut Mt64,
) -> Vec<usize> {
    let k = folds.max(2).min(n.max(2));
    if let Some(cids) = cluster_ids {
        let n_clust = cids.iter().copied().max().map(|m| m + 1).unwrap_or(0);
        let kc = k.min(n_clust.max(1));
        let mut order: Vec<usize> = (0..n_clust).collect();
        for i in (1..order.len()).rev() {
            let j = (rng.next_u64() as usize) % (i + 1);
            order.swap(i, j);
        }
        let mut cfold = vec![0usize; n_clust];
        for (pos, &c) in order.iter().enumerate() {
            cfold[c] = pos % kc;
        }
        return cids.iter().map(|&c| cfold[c]).collect();
    }
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        order.swap(i, j);
    }
    let mut fold = vec![0usize; n];
    for (pos, &idx) in order.iter().enumerate() {
        fold[idx] = pos % k;
    }
    fold
}

/// Evaluate a linear predictor on a raw column-major design (`x_cols[j][i]`).
fn eval_eta_raw(
    x_cols: &[Vec<f64>],
    beta_raw: &[f64],
    intercept_raw: f64,
    offset: &[f64],
    rows: &[usize],
    is_cox: bool,
) -> Vec<f64> {
    let mut eta: Vec<f64> = rows
        .iter()
        .map(|&i| offset[i] + if is_cox { 0.0 } else { intercept_raw })
        .collect();
    for (j, &b) in beta_raw.iter().enumerate() {
        if b != 0.0 {
            let col = &x_cols[j];
            for (pos, &i) in rows.iter().enumerate() {
                eta[pos] += b * col[i];
            }
        }
    }
    eta
}

#[allow(clippy::too_many_arguments)]
fn eval_single_point(
    model: LassoModel,
    is_sqrtlasso: bool,
    design: &StdDesign,
    y: &[f64],
    offset: &[f64],
    kappa: &[f64],
    alpha: f64,
    lambda: f64,
    beta_std: &mut Vec<f64>,
    b0_std: &mut f64,
    tol: f64,
    dtol: Option<f64>,
    cox: Option<&CoxData>,
    n_eff: f64,
) -> f64 {
    if model == LassoModel::Linear {
        if is_sqrtlasso {
            let (b0, _) = solve_sqrtlasso_cd(
                design, offset, kappa, lambda, beta_std, b0_std, tol, 1000, n_eff,
            );
            *b0_std = b0;
            b0
        } else {
            let (b0, _) =
                solve_linear_cd(design, offset, kappa, alpha, lambda, beta_std, b0_std, tol, dtol, 1000);
            *b0_std = b0;
            b0
        }
    } else {
        let (b0, _) = solve_glm_or_cox_cd(
            model, design, y, offset, kappa, alpha, lambda, beta_std, b0_std, tol, dtol, cox, 100,
        );
        *b0_std = b0;
        b0
    }
}

fn build_single_grid(
    lam_max_1: f64,
    alpha: f64,
    n_obs: usize,
    p: usize,
    cfg: &LassoFitConfig,
) -> (Vec<f64>, f64, f64) {
    let default_ratio = if p < n_obs { 1e-4 } else { 1e-2 };
    let ratio = cfg.ratio.unwrap_or(default_ratio);
    let n_grid = cfg.n_grid.max(1);
    let is_ridge = alpha == 0.0;

    let lam_gmax = if is_ridge {
        1000.0 * lam_max_1
    } else if alpha > 0.0 && alpha < 1.0 && cfg.is_elasticnet {
        lam_max_1 / alpha
    } else {
        lam_max_1
    };
    let lam_gmin = cfg.min_lambda.unwrap_or(lam_gmax * ratio).max(1e-12);
    if n_grid == 1 {
        let single = cfg.min_lambda.unwrap_or(lam_gmax);
        return (vec![single], single, single);
    }
    let log_hi = lam_gmax.ln();
    let log_lo = lam_gmin.ln();
    let mut grid = Vec::with_capacity(n_grid);
    for i in 0..n_grid {
        let frac = i as f64 / (n_grid - 1) as f64;
        grid.push((log_hi + frac * (log_lo - log_hi)).exp());
    }
    (grid, lam_gmax, lam_gmin)
}

fn build_augmented_grid(
    lam_max_1: f64,
    alphas: &[f64],
    n_obs: usize,
    p: usize,
    cfg: &LassoFitConfig,
) -> (Vec<f64>, f64, f64) {
    let default_ratio = if p < n_obs { 1e-4 } else { 1e-2 };
    let ratio = cfg.ratio.unwrap_or(default_ratio);
    let n_grid = cfg.n_grid.max(1);
    if n_grid == 1 {
        let single = cfg.min_lambda.unwrap_or(lam_max_1);
        return (vec![single], single, single);
    }
    let min_pos_alpha = alphas
        .iter()
        .copied()
        .filter(|&a| a > 0.0)
        .fold(1.0_f64, f64::min);
    let lam_target_top = lam_max_1 / min_pos_alpha;
    let step = ratio.powf(1.0 / (n_grid - 1) as f64);
    let mut extra_top = Vec::new();
    let mut cur = lam_target_top;
    while cur > lam_max_1 * (1.0 + 1e-6) && extra_top.len() < 200 {
        extra_top.push(cur);
        cur *= step;
    }
    let lam_gmax = extra_top.first().copied().unwrap_or(lam_max_1);
    let lam_gmin = cfg.min_lambda.unwrap_or(lam_max_1 * ratio).max(1e-12);
    let mut grid = extra_top;
    let log_hi = lam_max_1.ln();
    let log_lo = lam_gmin.ln();
    for i in 0..n_grid {
        let frac = i as f64 / (n_grid - 1) as f64;
        grid.push((log_hi + frac * (log_lo - log_hi)).exp());
    }
    (grid, lam_gmax, lam_gmin)
}

fn build_union_grid(
    lam_max_1: f64,
    alphas: &[f64],
    n_obs: usize,
    p: usize,
    cfg: &LassoFitConfig,
) -> (Vec<f64>, f64, f64) {
    let mut combined: Vec<f64> = Vec::new();
    for &a in alphas {
        if a > 0.0 {
            let (g, _, _) = build_single_grid(lam_max_1, a, n_obs, p, cfg);
            combined.extend(g);
        }
    }
    if combined.is_empty() {
        return build_single_grid(lam_max_1, 1.0, n_obs, p, cfg);
    }
    combined.sort_by(|a, b| b.total_cmp(a));
    let mut deduped: Vec<f64> = Vec::with_capacity(combined.len());
    for v in combined {
        let keep = deduped
            .last()
            .is_none_or(|&prev| (prev - v).abs() > 1e-10 * prev.abs().max(1e-12));
        if keep {
            deduped.push(v);
        }
    }
    let gmax = deduped.first().copied().unwrap_or(lam_max_1);
    let gmin = deduped.last().copied().unwrap_or(lam_max_1);
    (deduped, gmax, gmin)
}

type CoxBaselines = (
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
);

fn compute_cox_baselines(
    cd: &CoxData,
    x_cols: &[Vec<f64>],
    entry: &GridEntry,
    offset: &[f64],
    w_norm: &[f64],
    n: usize,
) -> CoxBaselines {
    let all_rows: Vec<usize> = (0..n).collect();
    let w_s = cd.reorder_vec(w_norm);
    let eta_pen = eval_eta_raw(x_cols, &entry.beta_raw, 0.0, offset, &all_rows, true);
    let (h0, cum, s0) = cd.baseline_hazard(&cd.reorder_vec(&eta_pen), &w_s);
    let (ph0, pcum, ps0) = if let (Some(ref pb), Some(ref pact)) =
        (&entry.post_beta_raw, &entry.post_active_indices)
    {
        let mut full_b = vec![0.0; x_cols.len()];
        for (pos, &idx) in pact.iter().enumerate() {
            if idx < full_b.len() {
                full_b[idx] = pb[pos];
            }
        }
        let eta_post = eval_eta_raw(x_cols, &full_b, 0.0, offset, &all_rows, true);
        cd.baseline_hazard(&cd.reorder_vec(&eta_post), &w_s)
    } else {
        (h0.clone(), cum.clone(), s0.clone())
    };
    (cd.fail_times.clone(), h0, cum, s0, ph0, pcum, ps0)
}

/// Recompute Cox Breslow baseline hazard/survival for the currently selected grid entry.
pub fn recompute_cox_baseline(sub: &mut SubLasso, ds: &Dataset) -> Result<(), String> {
    if sub.model != LassoModel::Cox {
        return Ok(());
    }
    let rows = &sub.est_rows;
    let n = rows.len();
    if n == 0 {
        return Ok(());
    }
    if rows.iter().any(|&r| r >= ds.row_count())
        || (sub.fit_n_rows > 0
            && (ds.row_count() != sub.fit_n_rows
                || dataset_depvar_checksum(ds, &sub.depvar, rows) != sub.fit_depvar_checksum))
    {
        return Err(rc_err(
            498,
            "cannot recompute Cox baseline hazard because estimation dataset has changed",
        ));
    }
    let Some(entry) = sub.selected_entry().cloned() else {
        return Ok(());
    };
    let x_cols: Vec<Vec<f64>> = sub
        .term_specs
        .iter()
        .map(|sp| {
            rows.iter()
                .map(|&r| sp.eval_on_dataset(ds, r).unwrap_or(0.0))
                .collect()
        })
        .collect();
    let offset: Vec<f64> = if let Some(ref ov) = sub.offset_var {
        let oc = ds.column_index(ov)?;
        rows.iter().map(|&r| ds.rows[r][oc].as_number().unwrap_or(0.0)).collect()
    } else if let Some(ref ev) = sub.exposure_var {
        let ec = ds.column_index(ev)?;
        rows.iter()
            .map(|&r| ds.rows[r][ec].as_number().unwrap_or(1.0).max(1e-300).ln())
            .collect()
    } else {
        vec![0.0; n]
    };
    let w_norm = normalize_weights(None, None, n);
    let tc = ds.column_index("_t")?;
    let dc = ds.column_index("_d")?;
    let t0c = ds.variable_index("_t0");
    let t: Vec<f64> = rows.iter().map(|&r| ds.rows[r][tc].as_number().unwrap_or(0.0)).collect();
    let d: Vec<f64> = rows.iter().map(|&r| ds.rows[r][dc].as_number().unwrap_or(0.0)).collect();
    let t0: Vec<f64> = match t0c {
        Some(c) => rows.iter().map(|&r| ds.rows[r][c].as_number().unwrap_or(0.0)).collect(),
        None => vec![0.0; n],
    };
    let cd = CoxData::build(&t, &t0, &d, &w_norm);
    let (ct, ch0, ccum, cs0, cph0, cpcum, cps0) =
        compute_cox_baselines(&cd, &x_cols, &entry, &offset, &w_norm, n);
    sub.cox_base_times = ct;
    sub.cox_base_h0 = ch0;
    sub.cox_base_cum_h0 = ccum;
    sub.cox_base_s0 = cs0;
    sub.cox_post_h0 = cph0;
    sub.cox_post_cum_h0 = cpcum;
    sub.cox_post_s0 = cps0;
    Ok(())
}

/// Compute the Stata 19 plugin penalty constant `lambda*`.
pub fn compute_plugin_lambda(
    model: LassoModel,
    is_sqrtlasso: bool,
    plugin_type: PluginType,
    n: usize,
    p: usize,
    p_pen: usize,
) -> f64 {
    let n_f = n as f64;
    let p_pen_f = p_pen.max(1) as f64;
    let q_dim = n_f.max(p as f64);
    let gamma = 0.1 / q_dim.ln().max(1e-6);
    let c0 = 1.1;
    let ptype = match model {
        LassoModel::Logit => PluginType::Logit,
        LassoModel::Poisson => PluginType::Poisson,
        LassoModel::Linear => match plugin_type {
            PluginType::Homoskedastic => PluginType::Homoskedastic,
            _ => PluginType::Heteroskedastic,
        },
        _ => plugin_type,
    };
    let z_crit = if ptype == PluginType::Logit {
        let denom = 2.0 * n_f.max(p_pen_f * n_f.ln());
        norm_inv(1.0 - 1.1 / denom)
    } else {
        norm_inv(1.0 - gamma / (2.0 * p_pen_f))
    };
    if is_sqrtlasso {
        c0 * n_f.sqrt() * z_crit
    } else if ptype == PluginType::Logit {
        (c0 / (2.0 * n_f.sqrt())) * z_crit
    } else {
        (c0 / n_f.sqrt()) * z_crit
    }
}

/// Compute Stata 19 BIC for linear (Gaussian) and GLM/Cox lasso models.
pub fn compute_bic(model: LassoModel, n: usize, dev: f64, k_params: usize) -> f64 {
    let n_f = n as f64;
    if model == LassoModel::Linear {
        let mse = dev.max(1e-300);
        n_f * ((2.0 * std::f64::consts::PI * mse).ln() + 1.0) + k_params as f64 * n_f.ln()
    } else {
        n_f * dev + k_params as f64 * n_f.ln()
    }
}

#[allow(clippy::too_many_arguments)]
fn make_grid_entry(
    id: usize,
    step: usize,
    alpha: f64,
    lambda: f64,
    design: &StdDesign,
    x_cols: &[Vec<f64>],
    y: &[f64],
    offset: &[f64],
    beta_std: &[f64],
    b0_std: f64,
    dev_null: f64,
    model: LassoModel,
    cox: Option<&CoxData>,
    compute_post: bool,
    cvm: Option<f64>,
    cv_se: Option<f64>,
    n_obs_bic: usize,
) -> GridEntry {
    let (beta_raw, intercept_raw) = unwind_standardization(beta_std, b0_std, design);
    let mut active_indices = Vec::new();
    let mut l1_norm = 0.0;
    let mut l1_norm_raw = 0.0;
    let mut l2_sq = 0.0;
    for j in 0..design.p {
        if beta_std[j] != 0.0 {
            active_indices.push(j);
            l1_norm += beta_std[j].abs();
            l1_norm_raw += beta_raw[j].abs();
            l2_sq += beta_raw[j] * beta_raw[j];
        }
    }
    let n_nonzero = active_indices.len();
    let all_rows: Vec<usize> = (0..design.n).collect();
    let eta = eval_eta_raw(
        x_cols,
        &beta_raw,
        intercept_raw,
        offset,
        &all_rows,
        model == LassoModel::Cox,
    );
    let dev = compute_deviance(model, y, &eta, &design.w_norm, cox);
    let dev_ratio = if dev_null > 1e-14 {
        1.0 - dev / dev_null
    } else {
        0.0
    };
    let r2_os = cvm.map(|cv| {
        if dev_null > 1e-14 {
            1.0 - cv / dev_null
        } else {
            0.0
        }
    });

    let (post_beta_raw, post_intercept, post_active_indices) = if compute_post {
        let (pb, pi) = fit_postselection(
            model,
            x_cols,
            &active_indices,
            y,
            offset,
            &design.w_norm,
            design.noconstant,
            cox,
        );
        (Some(pb), Some(pi), Some(active_indices.clone()))
    } else {
        (None, None, None)
    };

    let k_params = n_nonzero + if design.noconstant || model == LassoModel::Cox { 0 } else { 1 };
    let bic_dev = if let (true, Some(ref pb), Some(pi)) =
        (compute_post, &post_beta_raw, post_intercept)
    {
        let mut p_eta: Vec<f64> = offset
            .iter()
            .map(|&o| o + if model == LassoModel::Cox { 0.0 } else { pi })
            .collect();
        for (pos, &idx) in active_indices.iter().enumerate() {
            let b = pb[pos];
            if b != 0.0 {
                for i in 0..design.n {
                    p_eta[i] += b * x_cols[idx][i];
                }
            }
        }
        compute_deviance(model, y, &p_eta, &design.w_norm, cox)
    } else {
        dev
    };
    let bic = compute_bic(model, n_obs_bic, bic_dev, k_params);

    GridEntry {
        id,
        step,
        alpha,
        lambda,
        display_lambda: lambda,
        n_nonzero,
        r2_in: dev_ratio,
        r2_os,
        cvm,
        cv_se,
        bic: Some(bic),
        dev,
        dev_ratio,
        l1_norm,
        l1_norm_raw,
        l2_norm: l2_sq.sqrt(),
        beta_std: beta_std.to_vec(),
        beta_raw,
        intercept_raw,
        active_indices,
        post_beta_raw,
        post_intercept,
        post_active_indices,
    }
}

/// Ensure postselection coefficients are populated for a chosen grid entry.
pub fn ensure_postselection_for_entry(
    sub: &mut SubLasso,
    ds: &Dataset,
    entry_pos: usize,
) -> Result<(), String> {
    if sub.grid[entry_pos].post_beta_raw.is_some() {
        return Ok(());
    }
    let rows = &sub.est_rows;
    let n = rows.len();
    if n == 0 {
        return Ok(());
    }
    if rows.iter().any(|&r| r >= ds.row_count())
        || (sub.fit_n_rows > 0
            && (ds.row_count() != sub.fit_n_rows
                || dataset_depvar_checksum(ds, &sub.depvar, rows) != sub.fit_depvar_checksum))
    {
        return Err(rc_err(
            498,
            "postselection coefficients unavailable because estimation dataset has changed",
        ));
    }
    let active = sub.grid[entry_pos].active_indices.clone();
    let x_cols: Vec<Vec<f64>> = active
        .iter()
        .map(|&j| {
            rows.iter()
                .map(|&r| sub.term_specs[j].eval_on_dataset(ds, r).unwrap_or(0.0))
                .collect()
        })
        .collect();
    let y: Vec<f64> = if sub.model == LassoModel::Cox {
        vec![0.0; n]
    } else {
        let yc = ds.column_index(&sub.depvar)?;
        rows.iter().map(|&r| ds.rows[r][yc].as_number().unwrap_or(0.0)).collect()
    };
    let offset: Vec<f64> = if let Some(ref ov) = sub.offset_var {
        let oc = ds.column_index(ov)?;
        rows.iter().map(|&r| ds.rows[r][oc].as_number().unwrap_or(0.0)).collect()
    } else if let Some(ref ev) = sub.exposure_var {
        let ec = ds.column_index(ev)?;
        rows.iter()
            .map(|&r| ds.rows[r][ec].as_number().unwrap_or(1.0).max(1e-300).ln())
            .collect()
    } else {
        vec![0.0; n]
    };
    let raw_w: Option<Vec<f64>> = if let Some(ref wv) = sub.weight_var {
        let wc = ds.column_index(wv)?;
        Some(rows.iter().map(|&r| ds.rows[r][wc].as_number().unwrap_or(1.0)).collect())
    } else {
        None
    };
    let cids: Option<Vec<usize>> = if let Some(ref cv) = sub.cluster_var {
        let cc = ds.column_index(cv)?;
        let mut map = std::collections::BTreeMap::new();
        let mut out = Vec::with_capacity(n);
        for &r in rows {
            let key = match &ds.rows[r][cc] {
                crate::dataset::Cell::Number(v) => {
                    format!("N:{:016x}", (if *v == 0.0 { 0.0 } else { *v }).to_bits())
                }
                crate::dataset::Cell::String(s) => format!("S:{s}"),
                _ => return Err(rc_err(498, "missing cluster value in estimation sample")),
            };
            let next = map.len();
            out.push(*map.entry(key).or_insert(next));
        }
        Some(out)
    } else {
        None
    };
    let w_norm = normalize_weights(raw_w.as_deref(), cids.as_deref(), n);
    let cox = if sub.model == LassoModel::Cox {
        let tc = ds.column_index("_t")?;
        let dc = ds.column_index("_d")?;
        let t0c = ds.variable_index("_t0");
        let t: Vec<f64> = rows.iter().map(|&r| ds.rows[r][tc].as_number().unwrap_or(0.0)).collect();
        let d: Vec<f64> = rows.iter().map(|&r| ds.rows[r][dc].as_number().unwrap_or(0.0)).collect();
        let t0: Vec<f64> = match t0c {
            Some(c) => rows.iter().map(|&r| ds.rows[r][c].as_number().unwrap_or(0.0)).collect(),
            None => vec![0.0; n],
        };
        Some(CoxData::build(&t, &t0, &d, &w_norm))
    } else {
        None
    };
    let local_active: Vec<usize> = (0..active.len()).collect();
    let (pb, pi) = fit_postselection(
        sub.model,
        &x_cols,
        &local_active,
        &y,
        &offset,
        &w_norm,
        sub.noconstant,
        cox.as_ref(),
    );
    let ge = &mut sub.grid[entry_pos];
    ge.post_beta_raw = Some(pb);
    ge.post_intercept = Some(pi);
    ge.post_active_indices = Some(active);
    Ok(())
}

/// Core entry point: fit a single prediction lasso/elasticnet/sqrtlasso model (or sub-lasso).
#[allow(clippy::too_many_arguments)]
pub fn fit_sub_lasso(
    label: String,
    depvar: String,
    always_names_in: Vec<String>,
    always_specs_in: Vec<LassoTermSpec>,
    always_cols_in: Vec<Vec<f64>>,
    other_names_in: Vec<String>,
    other_specs_in: Vec<LassoTermSpec>,
    other_cols_in: Vec<Vec<f64>>,
    y: &[f64],
    offset: &[f64],
    raw_weights: Option<&[f64]>,
    weight_var: Option<String>,
    weight_type: Option<String>,
    cluster_ids: Option<&[usize]>,
    n_clust: Option<usize>,
    cox_times: Option<(&[f64], &[f64], &[f64])>, // (t, t0, d)
    est_rows: Vec<usize>,
    cfg: &LassoFitConfig,
    rng: &mut Mt64,
    xfold: Option<usize>,
    resample: Option<usize>,
    print_log: bool,
    fit_n_rows: usize,
    fit_depvar_checksum: u64,
) -> Result<SubLasso, String> {
    let n = y.len();
    if n < 2 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let n_obs_eff: usize = if weight_type.as_deref() == Some("fweight") {
        raw_weights
            .map(|w| w.iter().map(|&v| v.round().max(0.0) as usize).sum::<usize>())
            .unwrap_or(n)
            .max(1)
    } else {
        n
    };
    let sqrt_n_eff: f64 = if cfg.is_sqrtlasso {
        n_clust.map(|nc| nc.max(1) as f64).unwrap_or(n_obs_eff as f64)
    } else {
        n_obs_eff as f64
    };

    // Filter collinear columns among alwaysvars only (per [LASSO] Collinear covariates)
    let (keep_a, omit_a) = filter_collinear_always(&always_cols_in, n, cfg.noconstant);
    let mut omitted_names = Vec::new();
    for oi in omit_a {
        omitted_names.push(always_names_in[oi].clone());
        if print_log {
            println!(
                "note: {} omitted because of collinearity with another variable.",
                always_names_in[oi]
            );
        }
    }
    let mut term_names = Vec::new();
    let mut term_specs = Vec::new();
    let mut x_cols = Vec::new();
    let mut always_names = Vec::new();
    for ki in keep_a {
        always_names.push(always_names_in[ki].clone());
        term_names.push(always_names_in[ki].clone());
        term_specs.push(always_specs_in[ki].clone());
        x_cols.push(always_cols_in[ki].clone());
    }
    let n_alwaysvars = term_names.len();
    for j in 0..other_names_in.len() {
        term_names.push(other_names_in[j].clone());
        term_specs.push(other_specs_in[j].clone());
        x_cols.push(other_cols_in[j].clone());
    }
    let p = x_cols.len();
    let w_norm = normalize_weights(raw_weights, cluster_ids, n);
    let cox = cox_times.map(|(t, t0, d)| CoxData::build(t, t0, d, &w_norm));
    let design = StdDesign::build(
        &x_cols,
        y,
        &w_norm,
        cfg.noconstant || cfg.model == LassoModel::Cox,
        cfg.model == LassoModel::Linear,
    );
    let dev_null = compute_null_deviance(
        cfg.model,
        y,
        offset,
        &design.w_norm,
        design.noconstant,
        cox.as_ref(),
    );

    let mut base_kappa = vec![1.0; p];
    for k in base_kappa.iter_mut().take(n_alwaysvars) {
        *k = 0.0;
    }
    if let Some(ref pw) = cfg.penalty_wt {
        for (oj, &v) in pw.iter().enumerate() {
            let j = n_alwaysvars + oj;
            if j < p {
                base_kappa[j] = v.max(0.0);
            }
        }
    }

    // Plugin selection path (single lambda, iterative penalty loadings matching Stata 19 Algorithms 1-3 & sqrtlasso Algorithm 1)
    if cfg.selection == SelectionMethod::Plugin {
        let p_pen = (n_alwaysvars..p)
            .filter(|&j| design.alive[j])
            .count()
            .max(1);
        let ptype = match cfg.model {
            LassoModel::Logit => PluginType::Logit,
            LassoModel::Poisson => PluginType::Poisson,
            LassoModel::Linear => match cfg.plugin_type {
                PluginType::Homoskedastic => PluginType::Homoskedastic,
                _ => PluginType::Heteroskedastic,
            },
            _ => cfg.plugin_type,
        };
        let plugin_n = if cfg.is_sqrtlasso {
            sqrt_n_eff.round() as usize
        } else {
            n_obs_eff
        };
        let lam_plugin =
            compute_plugin_lambda(cfg.model, cfg.is_sqrtlasso, ptype, plugin_n, p, p_pen);

        if print_log {
            println!("Computing plugin lambda ...");
        }
        let mut kappa = base_kappa.clone();
        let null_b0 = fit_null_intercept_glm(cfg.model, y, offset, &design.w_norm, design.noconstant);

        // Compute initial residuals from top-5 univariate correlated covariates + alwaysvars (BCCH 2012 / Stata Algorithm 1-3)
        let init_top_cols: Vec<usize> = {
            let mut corrs: Vec<(usize, f64)> = (n_alwaysvars..p)
                .filter(|&j| design.alive[j])
                .map(|j| {
                    let col = design.col(j);
                    let s: f64 = col
                        .iter()
                        .zip(design.w_norm.iter())
                        .zip(design.y_centered.iter())
                        .map(|((&c, &w), &yc)| w * c * yc)
                        .sum();
                    (j, s.abs())
                })
                .collect();
            corrs.sort_by(|a, b| b.1.total_cmp(&a.1));
            let mut sel: Vec<usize> = (0..n_alwaysvars).collect();
            for (j, _) in corrs.into_iter().take(5) {
                sel.push(j);
            }
            sel
        };
        let init_resid: Vec<f64> = if cfg.model == LassoModel::Logit {
            vec![0.0; n]
        } else {
            let (pb0, pi0) = fit_postselection(
                cfg.model,
                &x_cols,
                &init_top_cols,
                y,
                offset,
                &design.w_norm,
                design.noconstant,
                cox.as_ref(),
            );
            (0..n)
                .map(|i| {
                    let mut eta = offset[i] + pi0;
                    for (pos, &j) in init_top_cols.iter().enumerate() {
                        eta += pb0[pos] * x_cols[j][i];
                    }
                    match cfg.model {
                        LassoModel::Linear => y[i] - eta,
                        LassoModel::Poisson => y[i] - eta.clamp(-25.0, 25.0).exp(),
                        _ => y[i] - eta,
                    }
                })
                .collect()
        };

        let update_loadings = |kappa: &mut Vec<f64>, resid: &[f64], s_hat: usize, is_init: bool| {
            let denom_n = if !is_init && ptype == PluginType::Heteroskedastic && !cfg.is_sqrtlasso && cfg.model == LassoModel::Linear {
                (n_obs_eff.saturating_sub(s_hat)).max(1) as f64
            } else {
                n_obs_eff as f64
            };
            let w_scale = n_obs_eff as f64 / denom_n;
            let sig_homo = {
                let mse: f64 = resid
                    .iter()
                    .zip(design.w_norm.iter())
                    .map(|(r, w)| w * r * r)
                    .sum();
                mse.sqrt().max(1e-8)
            };
            for (j, kappa_j) in kappa.iter_mut().enumerate().take(p).skip(n_alwaysvars) {
                if !design.alive[j] {
                    *kappa_j = 1.0;
                    continue;
                }
                if ptype == PluginType::Logit {
                    *kappa_j = 1.0;
                } else if ptype == PluginType::Homoskedastic {
                    *kappa_j = if cfg.is_sqrtlasso { 1.0 } else { sig_homo };
                } else if cfg.is_sqrtlasso && is_init {
                    // Stata sqrtlasso Algorithm 1 step 2: kappa_{j,0} = max_i |z_{ij}|
                    let col = design.col(j);
                    *kappa_j = col
                        .iter()
                        .map(|v| v.abs())
                        .fold(0.0_f64, f64::max)
                        .max(1e-8);
                } else {
                    let col = design.col(j);
                    let ss: f64 = col
                        .iter()
                        .zip(resid.iter())
                        .zip(design.w_norm.iter())
                        .map(|((&c, &r), &w)| {
                            let v = c * r;
                            w * v * v
                        })
                        .sum();
                    let load = (ss * w_scale).sqrt().max(1e-8);
                    *kappa_j = if cfg.is_sqrtlasso {
                        (load / sig_homo).max(1.0)
                    } else {
                        load
                    };
                }
                if let Some(ref pw) = cfg.penalty_wt {
                    if let Some(&w) = pw.get(j - n_alwaysvars) {
                        *kappa_j *= w.max(0.0);
                    }
                }
            }
        };

        update_loadings(&mut kappa, &init_resid, init_top_cols.len(), true);

        let mut beta_std = vec![0.0; p];
        let mut b0_std = null_b0;
        let mut prev_active: Vec<usize> = vec![usize::MAX];
        for iter in 1..=15 {
            beta_std.fill(0.0);
            b0_std = null_b0;
            b0_std = eval_single_point(
                cfg.model,
                cfg.is_sqrtlasso,
                &design,
                y,
                offset,
                &kappa,
                1.0,
                lam_plugin,
                &mut beta_std,
                &mut b0_std,
                cfg.tol,
                cfg.dtol,
                cox.as_ref(),
                sqrt_n_eff,
            );
            let act: Vec<usize> = (0..p).filter(|&j| beta_std[j] != 0.0).collect();
            if print_log {
                println!(
                    "Iteration {iter}:     lambda = {:<10}  no. of nonzero coef. = {}",
                    format!("{:.7}", lam_plugin),
                    act.len()
                );
            }
            if ptype == PluginType::Logit || (act == prev_active && iter >= 2) {
                break;
            }
            prev_active = act.clone();
            let resid: Vec<f64> = if cfg.is_sqrtlasso {
                // sqrtlasso Algorithm 1 step 4 uses penalized residuals r_i = y_i - x_i' beta_hat
                let (b_raw, b0_raw) = unwind_standardization(&beta_std, b0_std, &design);
                (0..n)
                    .map(|i| {
                        let mut eta = offset[i] + b0_raw;
                        for &j in &act {
                            eta += b_raw[j] * x_cols[j][i];
                        }
                        y[i] - eta
                    })
                    .collect()
            } else {
                // Algorithms 1-3 use postlasso residuals
                let (pb, pi) = fit_postselection(
                    cfg.model,
                    &x_cols,
                    &act,
                    y,
                    offset,
                    &design.w_norm,
                    design.noconstant,
                    cox.as_ref(),
                );
                (0..n)
                    .map(|i| {
                        let mut eta = offset[i] + pi;
                        for (pos, &j) in act.iter().enumerate() {
                            eta += pb[pos] * x_cols[j][i];
                        }
                        match cfg.model {
                            LassoModel::Linear => y[i] - eta,
                            LassoModel::Poisson => y[i] - eta.clamp(-25.0, 25.0).exp(),
                            _ => y[i] - eta,
                        }
                    })
                    .collect()
            };
            update_loadings(&mut kappa, &resid, act.len(), false);
        }

        let mut entry = make_grid_entry(
            1,
            1,
            1.0,
            lam_plugin,
            &design,
            &x_cols,
            y,
            offset,
            &beta_std,
            b0_std,
            dev_null,
            cfg.model,
            cox.as_ref(),
            false,
            None,
            None,
            n_obs_eff,
        );
        // Eagerly compute postselection coefficients using estimation weights (leaving BIC penalized).
        let (pb, pi) = fit_postselection(
            cfg.model,
            &x_cols,
            &entry.active_indices,
            y,
            offset,
            &design.w_norm,
            design.noconstant,
            cox.as_ref(),
        );
        entry.post_beta_raw = Some(pb);
        entry.post_intercept = Some(pi);
        entry.post_active_indices = Some(entry.active_indices.clone());
        let (cox_t, cox_h0, cox_cum, cox_s0, cox_ph0, cox_pcum, cox_ps0) = if let Some(ref cd) = cox {
            compute_cox_baselines(cd, &x_cols, &entry, offset, &design.w_norm, n)
        } else {
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new())
        };
        return Ok(SubLasso {
            label,
            depvar,
            xfold,
            resample,
            model: cfg.model,
            is_sqrtlasso: cfg.is_sqrtlasso,
            is_elasticnet: false,
            selection: SelectionMethod::Plugin,
            plugin_type: Some(ptype),
            n_obs: n_obs_eff,
            n_clust,
            n_alwaysvars,
            always_names,
            term_names,
            term_specs,
            omitted_names,
            noconstant: design.noconstant,
            offset_var: cfg.offset_var.clone(),
            exposure_var: cfg.exposure_var.clone(),
            weight_var,
            weight_type,
            cluster_var: cfg.cluster_var.clone(),
            x_means: design.means,
            x_sds: design.sds,
            y_mean: design.y_mean,
            grid: vec![entry],
            id_sel: 1,
            id_cv: None,
            id_serule: None,
            id_bic: Some(1),
            alpha_sel: 1.0,
            alpha_cv: None,
            alphas: vec![1.0],
            lambda_gmax: lam_plugin,
            lambda_gmin: lam_plugin,
            lambda_last: lam_plugin,
            n_folds: 0,
            n_steps: 1,
            selection_criterion: "plugin".to_string(),
            stopped_early: false,
            cox_base_times: cox_t,
            cox_base_h0: cox_h0,
            cox_base_cum_h0: cox_cum,
            cox_base_s0: cox_s0,
            cox_post_h0: cox_ph0,
            cox_post_cum_h0: cox_pcum,
            cox_post_s0: cox_ps0,
            fit_n_rows,
            fit_depvar_checksum,
            stop: cfg.stop,
            crossgrid: crossgrid_str(cfg.crossgrid),
            est_rows,
        });
    }

    // Adaptive lasso (multi-step CV)
    if cfg.selection == SelectionMethod::Adaptive {
        let steps = cfg.adapt_steps.max(2);
        let mut active_mask: Vec<usize> = (0..p).collect();
        let mut cur_kappa = base_kappa.clone();
        let mut all_entries: Vec<GridEntry> = Vec::new();
        let mut next_id = 1usize;
        let mut last_sel_id = 1usize;
        let mut last_cv_id = None;
        let mut last_serule_id = None;
        let mut lam_gmax_out = 0.0;
        let mut lam_gmin_out = 0.0;
        let mut lam_last_out = 0.0;

        for step in 1..=steps {
            let mut step_cfg = cfg.clone();
            step_cfg.selection = SelectionMethod::Cv;
            step_cfg.is_elasticnet = false;
            step_cfg.alphas = vec![1.0];
            if step >= 2 {
                step_cfg.no_min_policy = NoMinPolicy::GridMinOk;
                step_cfg.alllambdas = false;
            } else if cfg.adapt_init == AdaptiveInit::Ridge {
                step_cfg.alphas = vec![0.0];
                step_cfg.no_min_policy = NoMinPolicy::GridMinOk;
            }
            let step_alpha = step_cfg.alphas[0];

            // Build sub-problem on active_mask
            let sub_x: Vec<Vec<f64>> = active_mask.iter().map(|&j| x_cols[j].clone()).collect();
            let sub_k: Vec<f64> = active_mask.iter().map(|&j| cur_kappa[j]).collect();
            let sub_always: usize = active_mask.iter().filter(|&&j| j < n_alwaysvars).count();

            let weights_from_beta: Vec<f64> = if step == 1 && cfg.adapt_init == AdaptiveInit::Unpenalized {
                let all_idx: Vec<usize> = (0..p).collect();
                let (b_raw, _) = fit_postselection(
                    cfg.model,
                    &x_cols,
                    &all_idx,
                    y,
                    offset,
                    &design.w_norm,
                    design.noconstant,
                    cox.as_ref(),
                );
                b_raw.iter().zip(design.sds.iter()).map(|(b, s)| b * s).collect()
            } else {
                let sub_res = fit_grid_path_single_alpha(
                    &sub_x,
                    y,
                    offset,
                    &design.w_norm,
                    &sub_k,
                    sub_always,
                    step_alpha,
                    &step_cfg,
                    cluster_ids,
                    cox.as_ref(),
                    rng,
                    step,
                    next_id,
                    print_log && step == steps,
                    n_obs_eff,
                    sqrt_n_eff,
                )?;
                let mut selected_full_beta = vec![0.0; p];
                let sel_pos = sub_res
                    .entries
                    .iter()
                    .position(|g| g.id == sub_res.id_sel)
                    .unwrap_or(sub_res.entries.len() - 1);
                for (loc, &orig_j) in active_mask.iter().enumerate() {
                    selected_full_beta[orig_j] = sub_res.entries[sel_pos].beta_std[loc];
                }
                lam_gmax_out = sub_res.lam_gmax;
                lam_gmin_out = sub_res.lam_gmin;
                lam_last_out = sub_res.lam_last;
                last_sel_id = sub_res.id_sel;
                last_cv_id = sub_res.id_cv;
                last_serule_id = sub_res.id_serule;
                for mut ge in sub_res.entries {
                    let mut full_bstd = vec![0.0; p];
                    let mut full_braw = vec![0.0; p];
                    let mut full_act = Vec::new();
                    for (loc, &orig_j) in active_mask.iter().enumerate() {
                        full_bstd[orig_j] = ge.beta_std[loc];
                        full_braw[orig_j] = ge.beta_raw[loc];
                        if ge.beta_std[loc] != 0.0 {
                            full_act.push(orig_j);
                        }
                    }
                    ge.beta_std = full_bstd;
                    ge.beta_raw = full_braw;
                    ge.active_indices = full_act;
                    ge.n_nonzero = ge.active_indices.len();
                    next_id = ge.id + 1;
                    all_entries.push(ge);
                }
                selected_full_beta
            };

            if step < steps {
                let mut new_mask = Vec::new();
                let mut new_kappa = vec![1.0; p];
                for j in 0..p {
                    if j < n_alwaysvars {
                        new_mask.push(j);
                        new_kappa[j] = 0.0;
                    } else if weights_from_beta[j].abs() > 1e-12 {
                        new_mask.push(j);
                        new_kappa[j] = 1.0 / weights_from_beta[j].abs().powf(cfg.adapt_power);
                    }
                }
                if new_mask.is_empty() {
                    break;
                }
                active_mask = new_mask;
                cur_kappa = new_kappa;
            }
        }

        let mut sub = SubLasso {
            label,
            depvar,
            xfold,
            resample,
            model: cfg.model,
            is_sqrtlasso: cfg.is_sqrtlasso,
            is_elasticnet: false,
            selection: SelectionMethod::Adaptive,
            plugin_type: None,
            n_obs: n_obs_eff,
            n_clust,
            n_alwaysvars,
            always_names,
            term_names,
            term_specs,
            omitted_names,
            noconstant: design.noconstant,
            offset_var: cfg.offset_var.clone(),
            exposure_var: cfg.exposure_var.clone(),
            weight_var,
            weight_type,
            cluster_var: cfg.cluster_var.clone(),
            x_means: design.means,
            x_sds: design.sds,
            y_mean: design.y_mean,
            grid: all_entries,
            id_sel: last_sel_id,
            id_cv: last_cv_id,
            id_serule: last_serule_id,
            id_bic: None,
            alpha_sel: 1.0,
            alpha_cv: Some(1.0),
            alphas: vec![1.0],
            lambda_gmax: lam_gmax_out,
            lambda_gmin: lam_gmin_out,
            lambda_last: lam_last_out,
            n_folds: cfg.folds,
            n_steps: steps,
            selection_criterion: if cfg.serule { "CV serule".to_string() } else { "CV min.".to_string() },
            stopped_early: false,
            cox_base_times: Vec::new(),
            cox_base_h0: Vec::new(),
            cox_base_cum_h0: Vec::new(),
            cox_base_s0: Vec::new(),
            cox_post_h0: Vec::new(),
            cox_post_cum_h0: Vec::new(),
            cox_post_s0: Vec::new(),
            fit_n_rows,
            fit_depvar_checksum,
            stop: cfg.stop,
            crossgrid: crossgrid_str(cfg.crossgrid),
            est_rows,
        };
        if let Some(pos) = sub.grid.iter().position(|g| g.id == sub.id_sel) {
            let (pb, pi) = fit_postselection(
                cfg.model,
                &x_cols,
                &sub.grid[pos].active_indices,
                y,
                offset,
                &design.w_norm,
                design.noconstant,
                cox.as_ref(),
            );
            sub.grid[pos].post_beta_raw = Some(pb);
            sub.grid[pos].post_intercept = Some(pi);
            sub.grid[pos].post_active_indices = Some(sub.grid[pos].active_indices.clone());
            if let Some(ref cd) = cox {
                let (ct, ch0, ccum, cs0, cph0, cpcum, cps0) =
                    compute_cox_baselines(cd, &x_cols, &sub.grid[pos], offset, &design.w_norm, n);
                sub.cox_base_times = ct;
                sub.cox_base_h0 = ch0;
                sub.cox_base_cum_h0 = ccum;
                sub.cox_base_s0 = cs0;
                sub.cox_post_h0 = cph0;
                sub.cox_post_cum_h0 = cpcum;
                sub.cox_post_s0 = cps0;
            }
        }
        return Ok(sub);
    }

    // Standard CV, BIC, or None (single or multi-alpha elastic net)
    let mut alphas = cfg.alphas.clone();
    if alphas.is_empty() {
        alphas.push(1.0);
    }
    // Sort alphas descending (matching Stata elasticnet output: 1.0, 0.75, 0.5)
    alphas.sort_by(|a, b| b.total_cmp(a));
    let lam_max_1 = compute_lambda_gmax(
        cfg.model,
        cfg.is_sqrtlasso,
        &design,
        y,
        offset,
        &base_kappa,
        1.0,
        cox.as_ref(),
        sqrt_n_eff,
    );

    let shared_folds = if cfg.selection == SelectionMethod::Cv {
        Some(assign_folds(n, cfg.folds, cluster_ids, rng))
    } else {
        None
    };

    let mut all_entries: Vec<GridEntry> = Vec::new();
    let mut next_id = 1usize;
    let mut best_alpha = alphas[0];
    let mut best_id = 1usize;
    let mut best_crit = f64::INFINITY;
    let mut best_cv_id = None;
    let mut best_cv_alpha = None;
    let mut best_serule_id = None;
    let mut best_bic_id = None;
    let mut overall_gmax = 0.0_f64;
    let mut overall_gmin = f64::INFINITY;
    let mut overall_last = 0.0_f64;
    let mut any_stopped_early = false;
    let mut criterion_label = "selected".to_string();

    let use_shared_grid = cfg.is_elasticnet
        && alphas.len() > 1
        && alphas.iter().any(|&a| a > 0.0);

    for (a_idx, &alpha) in alphas.iter().enumerate() {
        let (grid, gmax, gmin) = if use_shared_grid && alpha > 0.0 {
            match cfg.crossgrid {
                CrossGridMode::Augmented => build_augmented_grid(lam_max_1, &alphas, n, p, cfg),
                CrossGridMode::Union => build_union_grid(lam_max_1, &alphas, n, p, cfg),
                CrossGridMode::Different => build_single_grid(lam_max_1, alpha, n, p, cfg),
            }
        } else {
            build_single_grid(lam_max_1, alpha, n, p, cfg)
        };
        if a_idx == 0 || gmax > overall_gmax {
            overall_gmax = gmax;
        }
        if gmin < overall_gmin {
            overall_gmin = gmin;
        }
        let res = fit_grid_path_with_grid(
            &x_cols,
            y,
            offset,
            &design.w_norm,
            &base_kappa,
            n_alwaysvars,
            alpha,
            &grid,
            cfg,
            shared_folds.as_deref(),
            cox.as_ref(),
            1,
            next_id,
            print_log,
            n_obs_eff,
            sqrt_n_eff,
        )?;
        overall_last = res.lam_last;
        any_stopped_early |= res.stopped_early;
        next_id = res.entries.last().map(|g| g.id + 1).unwrap_or(next_id);

        match cfg.selection {
            SelectionMethod::Cv => {
                if let Some(id_cv) = res.id_cv {
                    if let Some(ge) = res.entries.iter().find(|g| g.id == id_cv) {
                        let val = ge.cvm.unwrap_or(f64::INFINITY);
                        if val < best_crit {
                            best_crit = val;
                            best_alpha = alpha;
                            best_id = if cfg.serule {
                                res.id_serule.unwrap_or(id_cv)
                            } else {
                                id_cv
                            };
                            best_cv_id = Some(id_cv);
                            best_cv_alpha = Some(alpha);
                            best_serule_id = res.id_serule;
                            criterion_label = if cfg.serule {
                                "CV serule".to_string()
                            } else {
                                "CV min.".to_string()
                            };
                        }
                    }
                } else if best_cv_id.is_none() {
                    best_alpha = alpha;
                    best_id = res.id_sel;
                    criterion_label = res.criterion.clone();
                }
            }
            SelectionMethod::Bic => {
                if let Some(id_b) = res.id_bic {
                    if let Some(ge) = res.entries.iter().find(|g| g.id == id_b) {
                        let val = ge.bic.unwrap_or(f64::INFINITY);
                        if val < best_crit {
                            best_crit = val;
                            best_alpha = alpha;
                            best_id = id_b;
                            best_bic_id = Some(id_b);
                            criterion_label = "BIC min.".to_string();
                        }
                    }
                } else if best_bic_id.is_none() {
                    best_alpha = alpha;
                    best_id = res.id_sel;
                    criterion_label = res.criterion.clone();
                }
            }
            _ => {
                best_alpha = alpha;
                best_id = res.entries.last().map(|g| g.id).unwrap_or(1);
                criterion_label = "selected".to_string();
            }
        }
        all_entries.extend(res.entries);
    }

    if all_entries.is_empty() {
        return Err(rc_err(498, "lasso failed to compute any grid entries"));
    }

    // Compute postselection coefs for the selected entry
    if let Some(pos) = all_entries.iter().position(|g| g.id == best_id) {
        if all_entries[pos].post_beta_raw.is_none() {
            let (pb, pi) = fit_postselection(
                cfg.model,
                &x_cols,
                &all_entries[pos].active_indices,
                y,
                offset,
                &design.w_norm,
                design.noconstant,
                cox.as_ref(),
            );
            all_entries[pos].post_beta_raw = Some(pb);
            all_entries[pos].post_intercept = Some(pi);
            all_entries[pos].post_active_indices = Some(all_entries[pos].active_indices.clone());
        }
    }

    let (cox_t, cox_h0, cox_cum, cox_s0, cox_ph0, cox_pcum, cox_ps0) = if let Some(ref cd) = cox {
        let sel = all_entries
            .iter()
            .find(|g| g.id == best_id)
            .unwrap_or_else(|| all_entries.last().unwrap());
        compute_cox_baselines(cd, &x_cols, sel, offset, &design.w_norm, n)
    } else {
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new())
    };

    Ok(SubLasso {
        label,
        depvar,
        xfold,
        resample,
        model: cfg.model,
        is_sqrtlasso: cfg.is_sqrtlasso,
        is_elasticnet: cfg.is_elasticnet,
        selection: cfg.selection,
        plugin_type: None,
        n_obs: n_obs_eff,
        n_clust,
        n_alwaysvars,
        always_names,
        term_names,
        term_specs,
        omitted_names,
        noconstant: design.noconstant,
        offset_var: cfg.offset_var.clone(),
        exposure_var: cfg.exposure_var.clone(),
        weight_var,
        weight_type,
        cluster_var: cfg.cluster_var.clone(),
        x_means: design.means,
        x_sds: design.sds,
        y_mean: design.y_mean,
        grid: all_entries,
        id_sel: best_id,
        id_cv: best_cv_id,
        id_serule: best_serule_id,
        id_bic: best_bic_id,
        alpha_sel: best_alpha,
        alpha_cv: best_cv_alpha,
        alphas,
        lambda_gmax: overall_gmax,
        lambda_gmin: overall_gmin,
        lambda_last: overall_last,
        n_folds: if cfg.selection == SelectionMethod::Cv {
            cfg.folds
        } else {
            0
        },
        n_steps: 1,
        selection_criterion: criterion_label,
        stopped_early: any_stopped_early,
        cox_base_times: cox_t,
        cox_base_h0: cox_h0,
        cox_base_cum_h0: cox_cum,
        cox_base_s0: cox_s0,
        cox_post_h0: cox_ph0,
        cox_post_cum_h0: cox_pcum,
        cox_post_s0: cox_ps0,
        fit_n_rows,
        fit_depvar_checksum,
        stop: cfg.stop,
        crossgrid: crossgrid_str(cfg.crossgrid),
        est_rows,
    })
}

fn crossgrid_str(mode: CrossGridMode) -> String {
    match mode {
        CrossGridMode::Augmented => "augmented",
        CrossGridMode::Union => "union",
        CrossGridMode::Different => "different",
    }
    .to_string()
}

struct GridPathOut {
    entries: Vec<GridEntry>,
    id_sel: usize,
    id_cv: Option<usize>,
    id_serule: Option<usize>,
    id_bic: Option<usize>,
    lam_gmax: f64,
    lam_gmin: f64,
    lam_last: f64,
    stopped_early: bool,
    criterion: String,
}

#[allow(clippy::too_many_arguments)]
fn fit_grid_path_single_alpha(
    x_cols: &[Vec<f64>],
    y: &[f64],
    offset: &[f64],
    w_norm: &[f64],
    kappa: &[f64],
    n_alwaysvars: usize,
    alpha: f64,
    cfg: &LassoFitConfig,
    cluster_ids: Option<&[usize]>,
    cox: Option<&CoxData>,
    rng: &mut Mt64,
    step: usize,
    start_id: usize,
    print_log: bool,
    n_obs_eff: usize,
    sqrt_n_eff: f64,
) -> Result<GridPathOut, String> {
    let n = y.len();
    let p = x_cols.len();
    let design = StdDesign::build(
        x_cols,
        y,
        w_norm,
        cfg.noconstant || cfg.model == LassoModel::Cox,
        cfg.model == LassoModel::Linear,
    );
    let _ = n_alwaysvars;
    let lam_max_1 = compute_lambda_gmax(
        cfg.model,
        cfg.is_sqrtlasso,
        &design,
        y,
        offset,
        kappa,
        1.0,
        cox,
        sqrt_n_eff,
    );
    let (grid, gmax, gmin) = build_single_grid(lam_max_1, alpha, n, p, cfg);
    let folds = if cfg.selection == SelectionMethod::Cv {
        Some(assign_folds(n, cfg.folds, cluster_ids, rng))
    } else {
        None
    };
    let mut out = fit_grid_path_with_grid(
        x_cols,
        y,
        offset,
        w_norm,
        kappa,
        n_alwaysvars,
        alpha,
        &grid,
        cfg,
        folds.as_deref(),
        cox,
        step,
        start_id,
        print_log,
        n_obs_eff,
        sqrt_n_eff,
    )?;
    out.lam_gmax = gmax;
    out.lam_gmin = gmin;
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn fit_grid_path_with_grid(
    x_cols: &[Vec<f64>],
    y: &[f64],
    offset: &[f64],
    w_norm: &[f64],
    kappa: &[f64],
    _n_alwaysvars: usize,
    alpha: f64,
    grid: &[f64],
    cfg: &LassoFitConfig,
    folds_opt: Option<&[usize]>,
    cox: Option<&CoxData>,
    step: usize,
    start_id: usize,
    print_log: bool,
    n_obs_eff: usize,
    sqrt_n_eff: f64,
) -> Result<GridPathOut, String> {
    let n = y.len();
    let p = x_cols.len();
    let noconst = cfg.noconstant || cfg.model == LassoModel::Cox;
    let design = StdDesign::build(x_cols, y, w_norm, noconst, cfg.model == LassoModel::Linear);
    let dev_null = compute_null_deviance(cfg.model, y, offset, w_norm, noconst, cox);
    let is_cox = cfg.model == LassoModel::Cox;
    let is_linear = cfg.model == LassoModel::Linear;

    // Pre-build per-fold training designs and warm-start coefficient vectors for fast CV
    struct FoldState {
        train_idx: Vec<usize>,
        val_idx: Vec<usize>,
        y_tr: Vec<f64>,
        off_tr: Vec<f64>,
        w_tr: Vec<f64>,
        x_tr: Vec<Vec<f64>>,
        design_tr: StdDesign,
        cox_tr: Option<CoxData>,
        beta_std: Vec<f64>,
        b0_std: f64,
    }

    let mut fold_states: Vec<FoldState> = Vec::new();
    let k_folds = if let Some(folds) = folds_opt {
        let kf = folds.iter().copied().max().map(|m| m + 1).unwrap_or(2);
        for f in 0..kf {
            let train_idx: Vec<usize> = (0..n).filter(|&i| folds[i] != f).collect();
            let val_idx: Vec<usize> = (0..n).filter(|&i| folds[i] == f).collect();
            if train_idx.is_empty() || val_idx.is_empty() {
                continue;
            }
            let y_tr: Vec<f64> = train_idx.iter().map(|&i| y[i]).collect();
            let off_tr: Vec<f64> = train_idx.iter().map(|&i| offset[i]).collect();
            let raw_w_tr: Vec<f64> = train_idx.iter().map(|&i| w_norm[i]).collect();
            let w_tr = normalize_weights(Some(&raw_w_tr), None, train_idx.len());
            let x_tr: Vec<Vec<f64>> = (0..p)
                .map(|j| train_idx.iter().map(|&i| x_cols[j][i]).collect())
                .collect();
            let design_tr = StdDesign::build(&x_tr, &y_tr, &w_tr, noconst, is_linear);
            let cox_tr = cox.map(|cd| {
                // Map original indices in train_idx back to t, t0, d
                let mut orig_t = vec![0.0; n];
                let mut orig_t0 = vec![0.0; n];
                let mut orig_d = vec![0.0; n];
                for (si, &oi) in cd.sorted_to_orig.iter().enumerate() {
                    orig_t[oi] = cd.t[si];
                    orig_t0[oi] = cd.t0[si];
                    orig_d[oi] = cd.d[si];
                }
                let t_tr: Vec<f64> = train_idx.iter().map(|&i| orig_t[i]).collect();
                let t0_tr: Vec<f64> = train_idx.iter().map(|&i| orig_t0[i]).collect();
                let d_tr: Vec<f64> = train_idx.iter().map(|&i| orig_d[i]).collect();
                CoxData::build(&t_tr, &t0_tr, &d_tr, &w_tr)
            });
            let b0_tr = fit_null_intercept_glm(cfg.model, &y_tr, &off_tr, &w_tr, noconst);
            fold_states.push(FoldState {
                train_idx,
                val_idx,
                y_tr,
                off_tr,
                w_tr,
                x_tr,
                design_tr,
                cox_tr,
                beta_std: vec![0.0; p],
                b0_std: b0_tr,
            });
        }
        fold_states.len()
    } else {
        0
    };

    let mut beta_std = vec![0.0; p];
    let mut b0_std = fit_null_intercept_glm(cfg.model, y, offset, w_norm, noconst);
    let mut entries: Vec<GridEntry> = Vec::with_capacity(grid.len());
    let mut prev_dev = f64::INFINITY;
    let mut best_cv = f64::INFINITY;
    let mut best_cv_pos: Option<usize> = None;
    let mut cv_rises = 0usize;
    let mut best_bic = f64::INFINITY;
    let mut best_bic_pos: Option<usize> = None;
    let mut bic_rises = 0usize;
    let mut stopped_by_tol = false;
    let mut found_cv_min = false;
    let mut found_bic_min = false;

    let cv_rise_need = if is_linear { 3 } else { 5 };
    if print_log && cfg.selection == SelectionMethod::Cv && !grid.is_empty() {
        println!("{k_folds}-fold cross-validation with {} lambdas ...", grid.len());
    }

    for (gi, &lam) in grid.iter().enumerate() {
        let id = start_id + gi;
        b0_std = eval_single_point(
            cfg.model,
            cfg.is_sqrtlasso,
            &design,
            y,
            offset,
            kappa,
            alpha,
            lam,
            &mut beta_std,
            &mut b0_std,
            cfg.tol,
            cfg.dtol,
            cox,
            sqrt_n_eff,
        );

        let (cvm_opt, cv_se_opt) = if !fold_states.is_empty() {
            let mut fold_errs = Vec::with_capacity(fold_states.len());
            let mut total_w = 0.0;
            let mut total_err = 0.0;
            for fs in &mut fold_states {
                fs.b0_std = eval_single_point(
                    cfg.model,
                    cfg.is_sqrtlasso,
                    &fs.design_tr,
                    &fs.y_tr,
                    &fs.off_tr,
                    kappa,
                    alpha,
                    lam,
                    &mut fs.beta_std,
                    &mut fs.b0_std,
                    cfg.tol,
                    cfg.dtol,
                    fs.cox_tr.as_ref(),
                    sqrt_n_eff,
                );
                let (b_raw, b0_raw) = unwind_standardization(&fs.beta_std, fs.b0_std, &fs.design_tr);
                let err = if is_cox {
                    // Verweij-van Houwelingen CV partial deviance contribution
                    let cd_full = cox.unwrap();
                    let cd_tr = fs.cox_tr.as_ref().unwrap();
                    let all_idx: Vec<usize> = (0..n).collect();
                    let eta_full = eval_eta_raw(x_cols, &b_raw, 0.0, offset, &all_idx, true);
                    let dev_full = compute_deviance(LassoModel::Cox, y, &eta_full, w_norm, Some(cd_full));
                    let eta_tr = eval_eta_raw(&fs.x_tr, &b_raw, 0.0, &fs.off_tr, &(0..fs.train_idx.len()).collect::<Vec<_>>(), true);
                    let dev_tr = compute_deviance(LassoModel::Cox, &fs.y_tr, &eta_tr, &fs.w_tr, Some(cd_tr));
                    let w_val: f64 = fs.val_idx.iter().map(|&i| w_norm[i]).sum();
                    ((dev_full - (1.0 - w_val) * dev_tr) / w_val.max(1e-12)).max(0.0)
                } else {
                    let eta_val = eval_eta_raw(x_cols, &b_raw, b0_raw, offset, &fs.val_idx, false);
                    let y_val: Vec<f64> = fs.val_idx.iter().map(|&i| y[i]).collect();
                    let raw_wv: Vec<f64> = fs.val_idx.iter().map(|&i| w_norm[i]).collect();
                    let w_val_norm = normalize_weights(Some(&raw_wv), None, fs.val_idx.len());
                    compute_deviance(cfg.model, &y_val, &eta_val, &w_val_norm, None)
                };
                let fw: f64 = fs.val_idx.iter().map(|&i| w_norm[i]).sum();
                fold_errs.push(err);
                total_err += fw * err;
                total_w += fw;
            }
            let mean = if total_w > 0.0 { total_err / total_w } else { 0.0 };
            let kf = fold_errs.len() as f64;
            let se = if fold_errs.len() > 1 {
                let var: f64 = fold_errs.iter().map(|e| (e - mean).powi(2)).sum::<f64>() / (kf - 1.0);
                (var / kf).sqrt()
            } else {
                0.0
            };
            (Some(mean), Some(se))
        } else {
            (None, None)
        };

        let compute_post = cfg.selection == SelectionMethod::Bic && cfg.bic_postselection;
        let entry = make_grid_entry(
            id,
            step,
            alpha,
            lam,
            &design,
            x_cols,
            y,
            offset,
            &beta_std,
            b0_std,
            dev_null,
            cfg.model,
            cox,
            compute_post,
            cvm_opt,
            cv_se_opt,
            n_obs_eff,
        );

        if print_log && gi == 0 {
            if alpha == 0.0 {
                println!(
                    "Grid value 1:     lambda = {:<10}  no. of nonzero coef. = {}",
                    format!("{:.2e}", lam),
                    entry.n_nonzero
                );
            } else {
                println!(
                    "Grid value 1:     lambda = {:<10}  no. of nonzero coef. = {}",
                    format!("{:.7}", lam),
                    entry.n_nonzero
                );
            }
        }

        // Update CV minimum tracking
        if let Some(cv) = cvm_opt {
            if cv < best_cv {
                best_cv = cv;
                best_cv_pos = Some(gi);
                cv_rises = 0;
            } else if best_cv_pos.is_some() {
                let rel = (cv - best_cv) / best_cv.abs().max(1e-12);
                if rel > cfg.cv_tol {
                    cv_rises += 1;
                    if cv_rises >= cv_rise_need {
                        found_cv_min = true;
                        if !cfg.alllambdas && cfg.selection == SelectionMethod::Cv {
                            entries.push(entry);
                            break;
                        }
                    }
                }
            }
        }

        // Update BIC minimum tracking
        if let Some(bv) = entry.bic {
            if bv < best_bic {
                best_bic = bv;
                best_bic_pos = Some(gi);
                bic_rises = 0;
            } else if best_bic_pos.is_some() {
                let rel = (bv - best_bic) / best_bic.abs().max(1e-12);
                if rel > cfg.bic_tol {
                    bic_rises += 1;
                    if bic_rises >= 2 {
                        found_bic_min = true;
                        if !cfg.alllambdas && cfg.selection == SelectionMethod::Bic {
                            entries.push(entry);
                            break;
                        }
                    }
                }
            }
        }

        let cur_dev = entry.dev;
        entries.push(entry);

        // Deviance early stopping rule `stop(#)` — only trigger after penalized vars enter (or ridge makes progress)!
        if cfg.stop > 0.0 && gi >= 1 && prev_dev.is_finite() {
            let rel_dev = (prev_dev - cur_dev).abs() / prev_dev.abs().max(1e-12);
            let ready = entries.last().is_some_and(|e| {
                if alpha == 0.0 {
                    e.dev_ratio > 1e-4
                } else {
                    e.n_nonzero > _n_alwaysvars
                }
            });
            if rel_dev < cfg.stop && ready {
                stopped_by_tol = true;
                break;
            }
        }
        prev_dev = cur_dev;
    }

    let lam_last = entries.last().map(|g| g.lambda).unwrap_or(grid[0]);
    let id_cv = best_cv_pos.map(|pos| entries[pos].id);
    let id_bic = best_bic_pos.map(|pos| entries[pos].id);

    // One-standard-error rule
    let id_serule = if let Some(bpos) = best_cv_pos {
        let thr = entries[bpos].cvm.unwrap_or(0.0) + entries[bpos].cv_se.unwrap_or(0.0);
        entries
            .iter()
            .take(bpos + 1)
            .find(|g| g.cvm.is_some_and(|c| c <= thr))
            .map(|g| g.id)
    } else {
        None
    };

    let (id_sel, criterion) = match cfg.selection {
        SelectionMethod::Cv => {
            if found_cv_min {
                let pick = if cfg.serule {
                    id_serule.or(id_cv).unwrap()
                } else {
                    id_cv.unwrap()
                };
                (
                    pick,
                    if cfg.serule { "CV serule" } else { "CV min." }.to_string(),
                )
            } else {
                // Strict requires an identified minimum (not monotonically falling at grid edge)
                let interior_min = best_cv_pos.is_some_and(|pos| pos > 0 && pos + 1 < entries.len());
                if interior_min {
                    let pick = if cfg.serule {
                        id_serule.or(id_cv).unwrap()
                    } else {
                        id_cv.unwrap()
                    };
                    (pick, "CV min.".to_string())
                } else {
                    match cfg.no_min_policy {
                        NoMinPolicy::Strict => {
                            return Err(rc_err(
                                498,
                                "CV function has no identified minimum (strict)",
                            ));
                        }
                        NoMinPolicy::StopOk => {
                            if stopped_by_tol {
                                (entries.last().unwrap().id, "stop tol.".to_string())
                            } else {
                                return Err(rc_err(
                                    498,
                                    "CV function has no identified minimum and stop() was not reached",
                                ));
                            }
                        }
                        NoMinPolicy::GridMinOk => {
                            (entries.last().unwrap().id, "grid min.".to_string())
                        }
                    }
                }
            }
        }
        SelectionMethod::Bic => {
            let interior_min =
                found_bic_min || best_bic_pos.is_some_and(|pos| pos > 0 && pos + 1 < entries.len());
            if interior_min {
                (id_bic.unwrap(), "BIC min.".to_string())
            } else {
                match cfg.no_min_policy {
                    NoMinPolicy::Strict => {
                        return Err(rc_err(
                            498,
                            "BIC function has no identified minimum (strict)",
                        ));
                    }
                    NoMinPolicy::StopOk => {
                        if stopped_by_tol {
                            (entries.last().unwrap().id, "stop tol.".to_string())
                        } else {
                            return Err(rc_err(
                                498,
                                "BIC function has no identified minimum and stop() was not reached",
                            ));
                        }
                    }
                    NoMinPolicy::GridMinOk => {
                        (entries.last().unwrap().id, "grid min.".to_string())
                    }
                }
            }
        }
        _ => (entries.last().unwrap().id, "selected".to_string()),
    };

    Ok(GridPathOut {
        entries,
        id_sel,
        id_cv,
        id_serule,
        id_bic,
        lam_gmax: grid.first().copied().unwrap_or(0.0),
        lam_gmin: grid.last().copied().unwrap_or(0.0),
        lam_last,
        stopped_early: stopped_by_tol,
        criterion,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plugin_lambda_constants_match_stata19() {
        let lam_lin = compute_plugin_lambda(
            LassoModel::Linear,
            false,
            PluginType::Heteroskedastic,
            914,
            277,
            277,
        );
        assert!(
            (lam_lin - 0.1470747).abs() < 1e-6,
            "expected 0.1470747, got {lam_lin}"
        );

        let lam_sqrt = compute_plugin_lambda(
            LassoModel::Linear,
            true,
            PluginType::Heteroskedastic,
            914,
            277,
            277,
        );
        assert!(
            (lam_sqrt - 134.42625).abs() < 1e-4,
            "expected 134.42625, got {lam_sqrt}"
        );

        let n = 1036.0_f64;
        let p = 32.0_f64;
        let expected_logit =
            (1.1 / (2.0 * n.sqrt())) * norm_inv(1.0 - 1.1 / (2.0 * n.max(p * n.ln())));
        let lam_logit = compute_plugin_lambda(
            LassoModel::Logit,
            false,
            PluginType::Logit,
            1036,
            32,
            32,
        );
        assert!(
            (lam_logit - expected_logit).abs() < 1e-12,
            "expected {expected_logit}, got {lam_logit}"
        );
    }

    #[test]
    fn linear_bic_formula_exact() {
        let n = 914usize;
        let mse = 15.0_f64;
        let k_params = 16usize; // 15 nonzero + intercept
        let expected =
            n as f64 * ((2.0 * std::f64::consts::PI * mse).ln() + 1.0) + k_params as f64 * (n as f64).ln();
        let got = compute_bic(LassoModel::Linear, n, mse, k_params);
        assert!((got - expected).abs() < 1e-10, "expected {expected}, got {got}");
    }
}
