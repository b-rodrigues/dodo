use super::*;


pub fn fit_xtreg_fe(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    panel_var: &str,
    mask: &[bool],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let eff_vce = match vce {
        VceMode::Robust => VceMode::Cluster(panel_var.to_string()),
        other => other,
    };
    fit_areg_inner(dataset, depvar, rhs_tokens, panel_var, mask, eff_vce, true, None)
}

/// Random-effects GLS panel regression (`xtreg ..., re`) following Stata's default
/// Swamy-Arora / Baltagi-Chang variance component estimator.
pub fn fit_xtreg_re(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    panel_var: &str,
    mask: &[bool],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let eff_vce = match vce {
        VceMode::Robust => VceMode::Cluster(panel_var.to_string()),
        other => other,
    };
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let panel_col = dataset.column_index(panel_var)?;
    let cluster_col = match &eff_vce {
        VceMode::Cluster(name) => Some(dataset.column_index(name)?),
        _ => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut g_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if cells[panel_col].is_missing() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(k);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        sample_mask[r] = true;
        est_rows.push(r);
        y_raw.push(yv);
        x_raw.push(xrow);
        g_keys.push(cell_key_string(&cells[panel_col]));
    }
    let n = est_rows.len();
    let p = k + 1;
    if n <= p {
        return Err("insufficient observations for xtreg, re".to_string());
    }

    // Group observations by panel
    let mut panel_map: HashMap<String, Vec<usize>> = HashMap::new();
    let mut panel_order: Vec<String> = Vec::new();
    for (i, gk) in g_keys.iter().enumerate() {
        if !panel_map.contains_key(gk) {
            panel_order.push(gk.clone());
        }
        panel_map.entry(gk.clone()).or_default().push(i);
    }
    let n_g = panel_order.len();

    // Panel means
    let mut y_bar_g: HashMap<String, f64> = HashMap::with_capacity(n_g);
    let mut x_bar_g: HashMap<String, Vec<f64>> = HashMap::with_capacity(n_g);
    let mut t_g: HashMap<String, usize> = HashMap::with_capacity(n_g);
    let mut sum_inv_t = 0.0;
    for gk in &panel_order {
        let idxs = &panel_map[gk];
        let ti = idxs.len();
        t_g.insert(gk.clone(), ti);
        sum_inv_t += 1.0 / (ti as f64);
        let mut sy = 0.0;
        let mut sx = vec![0.0; k];
        for &i in idxs {
            sy += y_raw[i];
            for j in 0..k {
                sx[j] += x_raw[i][j];
            }
        }
        y_bar_g.insert(gk.clone(), sy / (ti as f64));
        for v in &mut sx {
            *v /= ti as f64;
        }
        x_bar_g.insert(gk.clone(), sx);
    }
    let t_bar_h = (n_g as f64) / sum_inv_t;

    // 1. Within (FE) regression -> sigma_e^2
    let mut y_dm = vec![0.0; n];
    let mut x_dm = vec![vec![0.0; k]; n];
    for i in 0..n {
        let gk = &g_keys[i];
        y_dm[i] = y_raw[i] - y_bar_g[gk];
        let xb = &x_bar_g[gk];
        for j in 0..k {
            x_dm[i][j] = x_raw[i][j] - xb[j];
        }
    }
    let (beta_w, _, rank_w) = solve_ols_qr(x_dm.clone(), y_dm.clone());
    let mut rss_w = 0.0;
    for i in 0..n {
        let yhat: f64 = (0..k).map(|j| x_dm[i][j] * beta_w[j]).sum();
        let e = y_dm[i] - yhat;
        rss_w += e * e;
    }
    let df_w = n.saturating_sub(n_g + rank_w).max(1) as f64;
    let sigma_e2 = rss_w / df_w;

    // 2. Between regression on group means -> sigma_b^2
    let mut y_b = Vec::with_capacity(n_g);
    let mut x_b = Vec::with_capacity(n_g);
    for gk in &panel_order {
        y_b.push(y_bar_g[gk]);
        let mut row = x_bar_g[gk].clone();
        row.push(1.0);
        x_b.push(row);
    }
    let (beta_b, _, rank_b) = solve_ols_qr(x_b.clone(), y_b.clone());
    let mut rss_b = 0.0;
    for i in 0..n_g {
        let yhat: f64 = (0..p).map(|j| x_b[i][j] * beta_b[j]).sum();
        let e = y_b[i] - yhat;
        rss_b += e * e;
    }
    let df_b = n_g.saturating_sub(rank_b).max(1) as f64;
    let sigma_b2 = rss_b / df_b;
    let sigma_u2 = (sigma_b2 - sigma_e2 / t_bar_h).max(0.0);

    // 3. Quasi-demeaning transform (GLS)
    let mut y_gls = vec![0.0; n];
    let mut x_gls = vec![vec![0.0; p]; n];
    for i in 0..n {
        let gk = &g_keys[i];
        let ti = t_g[gk] as f64;
        let denom = ti * sigma_u2 + sigma_e2;
        let theta = if denom > 0.0 {
            1.0 - (sigma_e2 / denom).sqrt()
        } else {
            0.0
        };
        y_gls[i] = y_raw[i] - theta * y_bar_g[gk];
        let xb = &x_bar_g[gk];
        for j in 0..k {
            x_gls[i][j] = x_raw[i][j] - theta * xb[j];
        }
        x_gls[i][k] = 1.0 - theta;
    }

    let (coefs, r_mat, rank) = solve_ols_qr(x_gls.clone(), y_gls.clone());
    let mut resids_gls = vec![0.0; n];
    let mut rss_gls = 0.0;
    for i in 0..n {
        let yhat: f64 = (0..p).map(|j| x_gls[i][j] * coefs[j]).sum();
        let e = y_gls[i] - yhat;
        resids_gls[i] = e;
        rss_gls += e * e;
    }

    let (vcov, n_clust) = match &eff_vce {
        VceMode::Ols | VceMode::Oim => {
            let s2_gls = rss_gls / (n.saturating_sub(rank).max(1) as f64);
            let xtx_inv = compute_xtx_inv(&r_mat, p);
            (scale_matrix(&xtx_inv, s2_gls), None)
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / (n.saturating_sub(rank).max(1) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let e2 = resids_gls[i] * resids_gls[i];
                for j in 0..p {
                    for l in 0..p {
                        meat[j][l] += e2 * x_gls[i][j] * x_gls[i][l];
                    }
                }
            }
            let bread = compute_xtx_inv(&r_mat, p);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    score[j] += resids_gls[i] * x_gls[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; p]; p];
            for u in cluster_scores.values() {
                for j in 0..p {
                    for l in 0..p {
                        meat[j][l] += u[j] * u[l];
                    }
                }
            }
            let scale = ((n.saturating_sub(1) as f64) / (n.saturating_sub(rank).max(1) as f64))
                * ((g as f64) / ((g - 1) as f64));
            let bread = compute_xtx_inv(&r_mat, p);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    // Compute R2 within, between, overall (squared correlation)
    let corr_sq = |a: &[f64], b: &[f64]| -> f64 {
        let m = a.len() as f64;
        if m < 2.0 {
            return 0.0;
        }
        let ma = a.iter().sum::<f64>() / m;
        let mb = b.iter().sum::<f64>() / m;
        let mut sxy = 0.0;
        let mut sxx = 0.0;
        let mut syy = 0.0;
        for i in 0..a.len() {
            let da = a[i] - ma;
            let db = b[i] - mb;
            sxy += da * db;
            sxx += da * da;
            syy += db * db;
        }
        if sxx > 0.0 && syy > 0.0 {
            (sxy * sxy) / (sxx * syy)
        } else {
            0.0
        }
    };
    let xb_all: Vec<f64> = (0..n)
        .map(|i| (0..k).map(|j| x_raw[i][j] * coefs[j]).sum::<f64>() + coefs[k])
        .collect();
    let xb_dm: Vec<f64> = (0..n)
        .map(|i| (0..k).map(|j| x_dm[i][j] * coefs[j]).sum::<f64>())
        .collect();
    let xb_grp: Vec<f64> = panel_order
        .iter()
        .map(|gk| {
            let xb = &x_bar_g[gk];
            (0..k).map(|j| xb[j] * coefs[j]).sum::<f64>() + coefs[k]
        })
        .collect();
    let r2_w = corr_sq(&xb_dm, &y_dm);
    let r2_b = corr_sq(&xb_grp, &y_b);
    let r2_o = corr_sq(&xb_all, &y_raw);

    let df_m = rank.saturating_sub(1);
    let chi2 = if df_m > 0 {
        let mut r_ident: Vec<Vec<f64>> = Vec::new();
        for i in 0..k {
            if vcov[i][i] > 1e-30 {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                r_ident.push(row);
            }
        }
        let q_zero = vec![0.0; r_ident.len()];
        if !r_ident.is_empty() {
            wald_stat(&coefs, &vcov, &r_ident, &q_zero).ok()
        } else {
            None
        }
    } else {
        None
    };

    let sigma_u = sigma_u2.sqrt();
    let sigma_e = sigma_e2.sqrt();
    let rho = if sigma_u2 + sigma_e2 > 0.0 {
        sigma_u2 / (sigma_u2 + sigma_e2)
    } else {
        0.0
    };
    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("sigma_u".to_string(), Cell::Number(sigma_u));
    extra_e.insert("sigma_e".to_string(), Cell::Number(sigma_e));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("r2_w".to_string(), Cell::Number(r2_w));
    extra_e.insert("r2_b".to_string(), Cell::Number(r2_b));
    extra_e.insert("r2_o".to_string(), Cell::Number(r2_o));
    if let Some(c2) = chi2 {
        extra_e.insert("chi2".to_string(), Cell::Number(c2));
    }

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m,
        df_r: n.saturating_sub(rank),
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: rss_gls,
        r2: r2_o,
        r2_a: r2_o,
        rmse: (rss_gls / (n.saturating_sub(rank).max(1) as f64)).sqrt(),
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2,
        r2_p: None,
        rank,
        vce: eff_vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Random-intercept mixed-effects logistic regression (`melogit depvar indepvars || group:`)
/// via 15-point Gauss-Hermite quadrature and BFGS / Newton-Raphson MLE.
#[allow(clippy::needless_range_loop, clippy::too_many_arguments)]
pub fn fit_xtpoisson_fe(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    group_col: usize,
    group_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    offset_col: Option<usize>,
    offset_is_log: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_full = terms.len();
    struct Obs {
        row_idx: usize,
        y: f64,
        x: Vec<f64>,
        offset: f64,
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut groups_map: HashMap<String, Vec<Obs>> = HashMap::new();

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let gcell = match cells.get(group_col) {
            Some(c) if !c.is_missing() => c,
            _ => continue,
        };
        let offset = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => {
                    if offset_is_log {
                        if v <= 0.0 {
                            continue;
                        }
                        v.ln()
                    } else {
                        v
                    }
                }
                None => continue,
            }
        } else {
            0.0
        };
        let mut xrow = Vec::with_capacity(p_full);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let gkey = cell_key_string(gcell);
        if !groups_map.contains_key(&gkey) {
            group_order.push(gkey.clone());
        }
        groups_map.entry(gkey).or_default().push(Obs {
            row_idx,
            y: yv,
            x: xrow,
            offset,
        });
    }

    let mut kept_groups: Vec<Vec<Obs>> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_obs = 0usize;
    let mut g_min = usize::MAX;
    let mut g_max = 0usize;

    for gkey in &group_order {
        let obs = groups_map.remove(gkey).unwrap_or_default();
        let sum_y: f64 = obs.iter().map(|o| o.y).sum();
        if obs.len() <= 1 || sum_y <= 0.0 {
            continue;
        }
        for o in &obs {
            sample_mask[o.row_idx] = true;
        }
        n_obs += obs.len();
        g_min = g_min.min(obs.len());
        g_max = g_max.max(obs.len());
        kept_groups.push(obs);
    }
    if kept_groups.is_empty() {
        return Err("xtpoisson, fe: no observations (all groups have 1 obs or all-zero outcomes)".to_string());
    }

    let mut active_cols: Vec<usize> = Vec::new();
    for j in 0..p_full {
        let varies = kept_groups.iter().any(|g| {
            let x0 = g[0].x[j];
            g.iter().any(|o| (o.x[j] - x0).abs() > 1e-12)
        });
        if varies {
            active_cols.push(j);
        }
    }
    let p = active_cols.len();

    type XtPoisEval = (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let eval_fe = |beta: &[f64]| -> XtPoisEval {
        let mut total_ll = 0.0;
        let mut total_grad = vec![0.0; p];
        let mut total_info = vec![vec![0.0; p]; p];
        let mut group_scores = Vec::with_capacity(kept_groups.len());

        for g in &kept_groups {
            let sum_y: f64 = g.iter().map(|o| o.y).sum();
            let mut etas: Vec<f64> = Vec::with_capacity(g.len());
            for o in g {
                let mut eta = o.offset;
                for (a, &col) in active_cols.iter().enumerate() {
                    eta += o.x[col] * beta[a];
                }
                etas.push(eta);
            }
            let max_eta = etas.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let exps: Vec<f64> = etas.iter().map(|&e| (e - max_eta).exp()).collect();
            let sum_exp: f64 = exps.iter().sum();
            let log_denom = max_eta + sum_exp.ln();

            let mut ll_i = ln_gamma(sum_y + 1.0);
            let mut xbar = vec![0.0; p];
            let mut sc = vec![0.0; p];
            for (t, o) in g.iter().enumerate() {
                let pt = exps[t] / sum_exp;
                ll_i += o.y * (etas[t] - log_denom) - ln_gamma(o.y + 1.0);
                for (a, &col) in active_cols.iter().enumerate() {
                    let xa = o.x[col];
                    xbar[a] += pt * xa;
                    sc[a] += (o.y - sum_y * pt) * xa;
                }
            }
            total_ll += ll_i;
            for a in 0..p {
                total_grad[a] += sc[a];
            }
            for (t, o) in g.iter().enumerate() {
                let pt = exps[t] / sum_exp;
                for a in 0..p {
                    let da = o.x[active_cols[a]] - xbar[a];
                    for b in a..p {
                        let db = o.x[active_cols[b]] - xbar[b];
                        total_info[a][b] += sum_y * pt * da * db;
                    }
                }
            }
            group_scores.push(sc);
        }
        for a in 0..p {
            for b in 0..a {
                total_info[a][b] = total_info[b][a];
            }
        }
        (total_ll, total_grad, total_info, group_scores)
    };

    let mut beta_act = vec![0.0; p];
    let (ll_0, _, _, _) = eval_fe(&beta_act);
    if p > 0 {
        for _ in 0..100 {
            let (cur_ll, grad, info, _) = eval_fe(&beta_act);
            if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-10 {
                break;
            }
            let Ok(inv_info) = invert_matrix(&info) else {
                break;
            };
            let mut step = vec![0.0; p];
            for a in 0..p {
                for b in 0..p {
                    step[a] += inv_info[a][b] * grad[b];
                }
            }
            if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-11 {
                break;
            }
            let mut alpha = 1.0;
            let mut ok = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..p).map(|a| beta_act[a] + alpha * step[a]).collect();
                let (cand_ll, _, _, _) = eval_fe(&cand);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    beta_act = cand;
                    ok = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !ok {
                break;
            }
        }
    }

    let (ll, _, final_info, group_scores) = eval_fe(&beta_act);
    let bread = if p > 0 {
        invert_matrix(&final_info)
            .map_err(|_| "xtpoisson, fe: singular information matrix".to_string())?
    } else {
        Vec::new()
    };
    let vcov_act = match &vce {
        VceMode::Ols | VceMode::Oim => bread.clone(),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let m = kept_groups.len();
            let mut meat = vec![vec![0.0; p]; p];
            for sc in &group_scores {
                for a in 0..p {
                    for b in 0..p {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (m as f64) / ((m.saturating_sub(1).max(1)) as f64);
            sandwich_matrix(&bread, &meat, scale)
        }
    };

    let mut coefs = vec![0.0; p_full];
    let mut vcov = vec![vec![0.0; p_full]; p_full];
    for (a, &ca) in active_cols.iter().enumerate() {
        coefs[ca] = beta_act[a];
        for (b, &cb) in active_cols.iter().enumerate() {
            vcov[ca][cb] = vcov_act[a][b];
        }
    }
    let ses = diag_sqrt(&vcov);

    let chi2 = if p > 0 {
        if let Ok(vinv) = invert_matrix(&vcov_act) {
            let mut q = 0.0;
            for a in 0..p {
                for b in 0..p {
                    q += beta_act[a] * vinv[a][b] * beta_act[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    let n_g = kept_groups.len();
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("xtpoisson".to_string()));
    extra_e.insert("model".to_string(), Cell::String("fe".to_string()));
    extra_e.insert("ivar".to_string(), Cell::String(group_name));
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("g_min".to_string(), Cell::Number(g_min as f64));
    extra_e.insert(
        "g_avg".to_string(),
        Cell::Number((n_obs as f64) / (n_g as f64)),
    );
    extra_e.insert("g_max".to_string(), Cell::Number(g_max as f64));
    extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Poisson,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs,
        df_m: p,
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
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: None,
        rank: p,
        vce,
        n_clust: None,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Gamma random-effects Poisson regression (`[XT] xtpoisson, re`, Hausman-Hall-Griliches 1984).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_xtpoisson_re(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    group_col: usize,
    group_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    let p_x = terms.len();
    let p_beta = if noconstant { p_x } else { p_x + 1 };
    let k_total = p_beta + 1; // beta + /lnalpha

    struct Obs {
        y: f64,
        x: Vec<f64>,
        offset: f64,
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut groups_map: HashMap<String, Vec<Obs>> = HashMap::new();
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_obs = 0usize;

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let gcell = match cells.get(group_col) {
            Some(c) if !c.is_missing() => c,
            _ => continue,
        };
        let offset = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => {
                    if offset_is_log {
                        if v <= 0.0 {
                            continue;
                        }
                        v.ln()
                    } else {
                        v
                    }
                }
                None => continue,
            }
        } else {
            0.0
        };
        let mut xrow = Vec::with_capacity(p_beta);
        let mut ok = true;
        for term in &terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        sample_mask[row_idx] = true;
        n_obs += 1;
        let gkey = cell_key_string(gcell);
        if !groups_map.contains_key(&gkey) {
            group_order.push(gkey.clone());
        }
        groups_map.entry(gkey).or_default().push(Obs {
            y: yv,
            x: xrow,
            offset,
        });
    }

    let kept_groups: Vec<Vec<Obs>> = group_order
        .into_iter()
        .filter_map(|k| groups_map.remove(&k))
        .filter(|g| !g.is_empty())
        .collect();
    if kept_groups.is_empty() {
        return Err("xtpoisson, re: no observations".to_string());
    }
    let g_min = kept_groups.iter().map(Vec::len).min().unwrap_or(0);
    let g_max = kept_groups.iter().map(Vec::len).max().unwrap_or(0);

    // Initialize beta from pooled Poisson MLE
    let pooled = fit_poisson_mle(
        dataset,
        depvar_col,
        depvar_name.clone(),
        term_names.clone(),
        terms.clone(),
        row_indices,
        noconstant,
        VceMode::Oim,
        None,
        offset_col,
        offset_is_log,
    )?;

    let eval_ll = |params: &[f64]| -> f64 {
        let beta = &params[..p_beta];
        let lnalpha = params[p_beta].clamp(-20.0, 20.0);
        let theta = (-lnalpha).exp();
        let mut ll = 0.0;
        for g in &kept_groups {
            let mut sum_y = 0.0;
            let mut sum_mu = 0.0;
            let mut sum_y_eta = 0.0;
            let mut sum_lg_y = 0.0;
            for o in g {
                let mut eta = o.offset;
                for j in 0..p_beta {
                    eta += o.x[j] * beta[j];
                }
                let mu = eta.clamp(-50.0, 50.0).exp();
                sum_y += o.y;
                sum_mu += mu;
                sum_y_eta += o.y * eta;
                sum_lg_y += ln_gamma(o.y + 1.0);
            }
            ll += ln_gamma(sum_y + theta) - ln_gamma(theta) - sum_lg_y
                + theta * theta.ln()
                - (sum_y + theta) * (theta + sum_mu).ln()
                + sum_y_eta;
        }
        ll
    };

    let eval_grad = |params: &[f64]| -> Vec<f64> {
        let beta = &params[..p_beta];
        let lnalpha = params[p_beta].clamp(-20.0, 20.0);
        let theta = (-lnalpha).exp();
        let mut grad = vec![0.0; k_total];
        for g in &kept_groups {
            let mut sum_y = 0.0;
            let mut sum_mu = 0.0;
            let mut sum_mu_x = vec![0.0; p_beta];
            let mut sum_y_x = vec![0.0; p_beta];
            for o in g {
                let mut eta = o.offset;
                for j in 0..p_beta {
                    eta += o.x[j] * beta[j];
                }
                let mu = eta.clamp(-50.0, 50.0).exp();
                sum_y += o.y;
                sum_mu += mu;
                for j in 0..p_beta {
                    sum_mu_x[j] += mu * o.x[j];
                    sum_y_x[j] += o.y * o.x[j];
                }
            }
            let ratio = (sum_y + theta) / (theta + sum_mu);
            for j in 0..p_beta {
                grad[j] += sum_y_x[j] - ratio * sum_mu_x[j];
            }
            let d_dtheta = digamma(sum_y + theta) - digamma(theta)
                + theta.ln()
                + 1.0
                - (theta + sum_mu).ln()
                - ratio;
            grad[p_beta] += -theta * d_dtheta;
        }
        grad
    };

    let eval_neg_hess = |params: &[f64]| -> Vec<Vec<f64>> {
        let eps = 1e-5;
        let mut h = vec![vec![0.0; k_total]; k_total];
        for j in 0..k_total {
            let mut p_plus = params.to_vec();
            let mut p_minus = params.to_vec();
            p_plus[j] += eps;
            p_minus[j] -= eps;
            let g_plus = eval_grad(&p_plus);
            let g_minus = eval_grad(&p_minus);
            for i in 0..k_total {
                h[i][j] = -(g_plus[i] - g_minus[i]) / (2.0 * eps);
            }
        }
        for i in 0..k_total {
            for j in (i + 1)..k_total {
                let avg = 0.5 * (h[i][j] + h[j][i]);
                h[i][j] = avg;
                h[j][i] = avg;
            }
        }
        h
    };

    let mut params = pooled.coefs.clone();
    params.push(-1.0); // initial lnalpha

    for _ in 0..80 {
        let cur_ll = eval_ll(&params);
        let grad = eval_grad(&params);
        if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
            break;
        }
        let mut info = eval_neg_hess(&params);
        // Damped Newton-Raphson for stability when concave/non-concave near boundary
        let mut lambda = 1e-8;
        let mut step = vec![0.0; k_total];
        let mut solved = false;
        for _ in 0..10 {
            let mut reg_info = info.clone();
            for i in 0..k_total {
                reg_info[i][i] += lambda;
            }
            if let Ok(inv) = invert_matrix(&reg_info) {
                let mut cand_step = vec![0.0; k_total];
                let mut dot = 0.0;
                for i in 0..k_total {
                    for j in 0..k_total {
                        cand_step[i] += inv[i][j] * grad[j];
                    }
                    dot += cand_step[i] * grad[i];
                }
                if dot > 0.0 {
                    step = cand_step;
                    solved = true;
                    break;
                }
            }
            lambda *= 10.0;
            let _ = &mut info;
        }
        if !solved {
            // Gradient ascent fallback
            let gn: f64 = grad.iter().map(|g| g * g).sum::<f64>().sqrt();
            if gn > 0.0 {
                for i in 0..k_total {
                    step[i] = grad[i] / gn;
                }
            } else {
                break;
            }
        }
        if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-10 {
            break;
        }
        let mut alpha_step = 1.0;
        let mut accepted = false;
        for _ in 0..30 {
            let cand: Vec<f64> = (0..k_total)
                .map(|i| params[i] + alpha_step * step[i])
                .collect();
            let cand_ll = eval_ll(&cand);
            if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                params = cand;
                accepted = true;
                break;
            }
            alpha_step *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    let ll = eval_ll(&params);
    let info = eval_neg_hess(&params);
    let vcov = invert_matrix(&info)
        .map_err(|_| "xtpoisson, re: singular information matrix".to_string())?;
    let ses = diag_sqrt(&vcov);

    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/lnalpha".to_string());

    let df_m = p_x;
    let chi2 = if df_m > 0 {
        let mut vs = vec![vec![0.0; df_m]; df_m];
        for a in 0..df_m {
            for b in 0..df_m {
                vs[a][b] = vcov[a][b];
            }
        }
        if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..df_m {
                for b in 0..df_m {
                    q += params[a] * vinv[a][b] * params[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    let lnalpha = params[p_beta];
    let alpha = lnalpha.exp();
    let n_g = kept_groups.len();
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("xtpoisson".to_string()));
    extra_e.insert("model".to_string(), Cell::String("re".to_string()));
    extra_e.insert("ivar".to_string(), Cell::String(group_name));
    extra_e.insert("alpha".to_string(), Cell::Number(alpha));
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("g_min".to_string(), Cell::Number(g_min as f64));
    extra_e.insert(
        "g_avg".to_string(),
        Cell::Number((n_obs as f64) / (n_g as f64)),
    );
    extra_e.insert("g_max".to_string(), Cell::Number(g_max as f64));
    extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
    if let Some(ll_c) = pooled.ll {
        extra_e.insert("ll_c".to_string(), Cell::Number(ll_c));
        extra_e.insert(
            "chi2_c".to_string(),
            Cell::Number((2.0 * (ll - ll_c)).max(0.0)),
        );
    }

    Ok(FittedRegression {
        kind: ModelKind::Nbreg, // shares (beta..., _cons, /lnalpha) param layout
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs: params,
        ses,
        vcov,
        noconstant,
        sample_mask,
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
        ll_0: pooled.ll,
        chi2: Some(chi2),
        r2_p: None,
        rank: k_total,
        vce: VceMode::Oim,
        n_clust: None,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_xtivreg_fe(
    dataset: &Dataset,
    depvar: &str,
    exog_tokens: &[String],
    endog_tokens: &[String],
    instr_tokens: &[String],
    panel_var: &str,
    mask: &[bool],
) -> Result<(FittedRegression, usize, f64, f64, f64), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let panel_col = dataset.column_index(panel_var)?;

    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();

    // Stata order: endogenous first, then exogenous, then _cons
    let (endog_names, endog_terms) = expand_rhs_design(dataset, endog_tokens, &sel_rows)?;
    let (exog_names, exog_terms) = if !exog_tokens.is_empty() {
        expand_rhs_design(dataset, exog_tokens, &sel_rows)?
    } else {
        (Vec::new(), Vec::new())
    };
    let (_, instr_terms) = expand_rhs_design(dataset, instr_tokens, &sel_rows)?;

    if instr_terms.len() < endog_terms.len() {
        return Err("equation not identified; must have at least as many instruments as endogenous variables".to_string());
    }

    let mut term_names = endog_names;
    term_names.extend(exog_names);
    let mut x_terms = endog_terms;
    x_terms.extend(exog_terms.iter().cloned());
    let mut z_terms = exog_terms;
    z_terms.extend(instr_terms);

    let k = x_terms.len();
    let m = z_terms.len();

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut z_raw: Vec<Vec<f64>> = Vec::new();
    let mut p_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if cells[panel_col].is_missing() {
            continue;
        }
        let mut xrow = Vec::with_capacity(k);
        let mut ok = true;
        for t in &x_terms {
            if let Some(v) = t.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let mut zrow = Vec::with_capacity(m);
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        sample_mask[r] = true;
        y_raw.push(yv);
        x_raw.push(xrow);
        z_raw.push(zrow);
        p_keys.push(cell_key_string(&cells[panel_col]));
    }
    let n = y_raw.len();
    let mut group_idx: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, pk) in p_keys.iter().enumerate() {
        group_idx.entry(pk.clone()).or_default().push(i);
    }
    let n_g = group_idx.len();
    let df_e = n.saturating_sub(n_g + k);
    if df_e == 0 {
        return Err("insufficient degrees of freedom for xtivreg, fe".to_string());
    }

    // Overall means
    let y_bar: f64 = y_raw.iter().sum::<f64>() / (n as f64);
    let mut x_bar = vec![0.0; k];
    for row in &x_raw {
        for j in 0..k {
            x_bar[j] += row[j];
        }
    }
    for v in &mut x_bar {
        *v /= n as f64;
    }

    // Within-panel demeaning
    let mut y_dm = vec![0.0; n];
    let mut x_dm = vec![vec![0.0; k]; n];
    let mut z_dm = vec![vec![0.0; m]; n];
    let mut g_ybar = Vec::with_capacity(n_g);
    let mut g_xbar = Vec::with_capacity(n_g);
    for idxs in group_idx.values() {
        let ng = idxs.len() as f64;
        let gy: f64 = idxs.iter().map(|&i| y_raw[i]).sum::<f64>() / ng;
        let mut gx = vec![0.0; k];
        let mut gz = vec![0.0; m];
        for &i in idxs {
            for j in 0..k {
                gx[j] += x_raw[i][j];
            }
            for j in 0..m {
                gz[j] += z_raw[i][j];
            }
        }
        for v in &mut gx {
            *v /= ng;
        }
        for v in &mut gz {
            *v /= ng;
        }
        for &i in idxs {
            y_dm[i] = y_raw[i] - gy;
            for j in 0..k {
                x_dm[i][j] = x_raw[i][j] - gx[j];
            }
            for j in 0..m {
                z_dm[i][j] = z_raw[i][j] - gz[j];
            }
        }
        g_ybar.push(gy);
        g_xbar.push(gx);
    }

    // First stage: Z_dm' Z_dm, Z_dm' X_dm, Z_dm' y_dm
    let mut ztz = vec![vec![0.0; m]; m];
    let mut ztx = vec![vec![0.0; k]; m];
    let mut zty = vec![0.0; m];
    for i in 0..n {
        for a in 0..m {
            let za = z_dm[i][a];
            zty[a] += za * y_dm[i];
            for b in 0..m {
                ztz[a][b] += za * z_dm[i][b];
            }
            for b in 0..k {
                ztx[a][b] += za * x_dm[i][b];
            }
        }
    }
    let ztz_inv = invert_matrix(&ztz)
        .map_err(|_| "xtivreg, fe: singular instrument matrix Z'Z".to_string())?;

    // Compute B_2sls = (X' P_Z X)^{-1} (X' P_Z y)
    // First M = (Z'Z)^{-1} (Z'X)  [m x k]
    let mut m_mat = vec![vec![0.0; k]; m];
    for a in 0..m {
        for b in 0..k {
            let mut s = 0.0;
            for c in 0..m {
                s += ztz_inv[a][c] * ztx[c][b];
            }
            m_mat[a][b] = s;
        }
    }
    // H = X' P_Z X = (Z'X)' M  [k x k]
    let mut h_mat = vec![vec![0.0; k]; k];
    let mut rhs_2sls = vec![0.0; k];
    for a in 0..k {
        for b in 0..k {
            let mut s = 0.0;
            for c in 0..m {
                s += ztx[c][a] * m_mat[c][b];
            }
            h_mat[a][b] = s;
        }
        let mut sy = 0.0;
        for c in 0..m {
            sy += m_mat[c][a] * zty[c];
        }
        rhs_2sls[a] = sy;
    }
    let h_inv = invert_matrix(&h_mat)
        .map_err(|_| "xtivreg, fe: singular second-stage matrix".to_string())?;
    let mut beta_slopes = vec![0.0; k];
    for a in 0..k {
        let mut s = 0.0;
        for b in 0..k {
            s += h_inv[a][b] * rhs_2sls[b];
        }
        beta_slopes[a] = s;
    }

    // Intercept alpha = y_bar - x_bar' beta
    let alpha = y_bar - (0..k).map(|j| x_bar[j] * beta_slopes[j]).sum::<f64>();

    // Within residuals and sigma_e
    let mut rss = 0.0;
    for i in 0..n {
        let yhat: f64 = (0..k).map(|j| x_dm[i][j] * beta_slopes[j]).sum();
        let e = y_dm[i] - yhat;
        rss += e * e;
    }
    let s2 = rss / (df_e as f64);
    let sigma_e = s2.sqrt();

    // Full (k+1) x (k+1) VCE including _cons:
    // Cov(beta, alpha) = -V_beta * x_bar; Var(alpha) = s2 / N + x_bar' V_beta x_bar
    let p = k + 1;
    let mut vcov = vec![vec![0.0; p]; p];
    for a in 0..k {
        for b in 0..k {
            vcov[a][b] = s2 * h_inv[a][b];
        }
    }
    let mut v_xbar = vec![0.0; k];
    for a in 0..k {
        let mut s = 0.0;
        for b in 0..k {
            s += vcov[a][b] * x_bar[b];
        }
        v_xbar[a] = s;
        vcov[a][k] = -s;
        vcov[k][a] = -s;
    }
    vcov[k][k] = s2 / (n as f64) + (0..k).map(|j| x_bar[j] * v_xbar[j]).sum::<f64>();

    let mut coefs = beta_slopes.clone();
    coefs.push(alpha);
    let ses = diag_sqrt(&vcov);

    // Group effects u_i = g_ybar - g_xbar' beta - alpha
    let u_vals: Vec<f64> = (0..n_g)
        .map(|g| g_ybar[g] - (0..k).map(|j| g_xbar[g][j] * beta_slopes[j]).sum::<f64>() - alpha)
        .collect();
    let u_mean = u_vals.iter().sum::<f64>() / (n_g as f64);
    let var_u = if n_g > 1 {
        u_vals.iter().map(|&u| (u - u_mean).powi(2)).sum::<f64>() / ((n_g - 1) as f64)
    } else {
        0.0
    };
    let sigma_u = var_u.sqrt();
    let rho = if var_u + s2 > 0.0 {
        var_u / (var_u + s2)
    } else {
        0.0
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("sigma_u".to_string(), Cell::Number(sigma_u));
    extra_e.insert("sigma_e".to_string(), Cell::Number(sigma_e));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("model".to_string(), Cell::String("fe".to_string()));
    extra_e.insert("cmd".to_string(), Cell::String("xtivreg".to_string()));

    let fitted = FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms: x_terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m: k,
        df_r: df_e,
        df_a: Some(n_g.saturating_sub(1)),
        absvar: Some(panel_var.to_string()),
        mss: 0.0,
        rss,
        r2: 0.0,
        r2_a: 0.0,
        rmse: sigma_e,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: p,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_g, sigma_u, sigma_e, rho))
}

/// `[XT] xtregar, fe` — Baltagi & Wu (1999) fixed-effects linear model with AR(1) disturbances.
/// Estimates `rho_ar` from within-FE residuals via Durbin-Watson (`1 - DW/2`), applies the
/// within-panel quasi-difference `z*_it = z_it - rho * z_{i,t-1}` for `t >= 2`, demeans within
/// panels, and fits OLS on the transformed observations (dropping the first period per panel).
pub fn fit_xtregar_fe(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    panel_var: &str,
    time_var: &str,
    mask: &[bool],
) -> Result<(FittedRegression, f64), String> {
    // 1. Initial within-FE OLS to compute residuals and estimate rho_ar
    let fe0 = fit_xtreg_fe(dataset, depvar, rhs_tokens, panel_var, mask, VceMode::Ols)?;
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let p_col = dataset.column_index(panel_var)?;
    let t_col = dataset.column_index(time_var)?;

    // Collect estimation sample rows grouped by panel, sorted by time_var
    let mut panels: HashMap<String, Vec<(f64, usize)>> = HashMap::new();
    for (r, &in_sample) in fe0.sample_mask.iter().enumerate() {
        if !in_sample {
            continue;
        }
        let Some(tv) = dataset.rows[r][t_col].as_number() else {
            continue;
        };
        let pkey = cell_key_string(&dataset.rows[r][p_col]);
        panels.entry(pkey).or_default().push((tv, r));
    }
    let mut panel_keys: Vec<String> = panels.keys().cloned().collect();
    panel_keys.sort();
    for v in panels.values_mut() {
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
    }

    // Compute within-demeaned residuals e_it from initial FE fit
    let k = fe0.terms.len();
    let mut num_dw = 0.0;
    let mut den_dw = 0.0;
    for pk in &panel_keys {
        let rows = &panels[pk];
        let mut r_raw: Vec<f64> = Vec::with_capacity(rows.len());
        for &(_, r) in rows {
            let y = dataset.rows[r][depvar_col].as_number().unwrap();
            let mut xb = 0.0;
            for j in 0..k {
                xb += fe0.terms[j].eval(&dataset.rows[r]).unwrap() * fe0.coefs[j];
            }
            r_raw.push(y - xb);
        }
        let r_mean = r_raw.iter().sum::<f64>() / (r_raw.len() as f64);
        let e: Vec<f64> = r_raw.iter().map(|&v| v - r_mean).collect();
        for &ev in &e {
            den_dw += ev * ev;
        }
        for i in 1..e.len() {
            let d = e[i] - e[i - 1];
            num_dw += d * d;
        }
    }
    let rho_ar = if den_dw > 0.0 {
        (1.0 - 0.5 * num_dw / den_dw).clamp(-0.999, 0.999)
    } else {
        0.0
    };

    // 2. Quasi-difference within each panel (t >= 2)
    let mut q_y: Vec<f64> = Vec::new();
    let mut q_x: Vec<Vec<f64>> = Vec::new();
    let mut q_groups: Vec<Vec<usize>> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for pk in &panel_keys {
        let rows = &panels[pk];
        if rows.len() < 2 {
            continue;
        }
        let mut grp = Vec::with_capacity(rows.len() - 1);
        for i in 1..rows.len() {
            let r_cur = rows[i].1;
            let r_prv = rows[i - 1].1;
            let y_cur = dataset.rows[r_cur][depvar_col].as_number().unwrap();
            let y_prv = dataset.rows[r_prv][depvar_col].as_number().unwrap();
            let mut x_star = Vec::with_capacity(k);
            for j in 0..k {
                let xc = fe0.terms[j].eval(&dataset.rows[r_cur]).unwrap();
                let xp = fe0.terms[j].eval(&dataset.rows[r_prv]).unwrap();
                x_star.push(xc - rho_ar * xp);
            }
            let idx = q_y.len();
            q_y.push(y_cur - rho_ar * y_prv);
            q_x.push(x_star);
            grp.push(idx);
            sample_mask[r_cur] = true;
        }
        q_groups.push(grp);
    }

    let n = q_y.len();
    let n_g = q_groups.len();
    if n <= k + n_g {
        return Err("insufficient observations for xtregar, fe".to_string());
    }

    // 3. Within-group demeaning of quasi-differenced observations
    let mut y_dm = q_y.clone();
    let mut x_dm = q_x.clone();
    for grp in &q_groups {
        let m = grp.len() as f64;
        let ym: f64 = grp.iter().map(|&i| q_y[i]).sum::<f64>() / m;
        for &i in grp {
            y_dm[i] -= ym;
        }
        for j in 0..k {
            let xm: f64 = grp.iter().map(|&i| q_x[i][j]).sum::<f64>() / m;
            for &i in grp {
                x_dm[i][j] -= xm;
            }
        }
    }

    let (beta_slopes, r_mat, rank_slopes) = solve_ols_qr(x_dm.clone(), y_dm.clone());
    let df_r = n.saturating_sub(rank_slopes + n_g);
    if df_r == 0 {
        return Err("insufficient degrees of freedom for xtregar, fe".to_string());
    }

    // Overall transformed grand means -> recover constant `alpha = (y*_bar - x*_bar b) / (1 - rho_ar)`
    let y_grand = q_y.iter().sum::<f64>() / (n as f64);
    let mut x_grand = vec![0.0; k];
    for j in 0..k {
        x_grand[j] = q_x.iter().map(|row| row[j]).sum::<f64>() / (n as f64);
    }
    let cons_star = y_grand
        - (0..k).map(|j| beta_slopes[j] * x_grand[j]).sum::<f64>();
    let cons = cons_star / (1.0 - rho_ar);

    let mut rss = 0.0;
    let mut tss_w = 0.0;
    for i in 0..n {
        let mut xb = 0.0;
        for j in 0..k {
            xb += x_dm[i][j] * beta_slopes[j];
        }
        let e = y_dm[i] - xb;
        rss += e * e;
        tss_w += y_dm[i] * y_dm[i];
    }
    let sigma_e = (rss / (df_r as f64)).sqrt();
    let r2_w = if tss_w > 0.0 {
        (1.0 - rss / tss_w).max(0.0)
    } else {
        0.0
    };

    let xtx_inv = compute_xtx_inv(&r_mat, k);
    let vcov_slopes = scale_matrix(&xtx_inv, sigma_e * sigma_e);
    let p = k + 1;
    let mut coefs = beta_slopes;
    coefs.push(cons);

    // Full (k+1)x(k+1) vcov including constant
    let mut vcov = vec![vec![0.0; p]; p];
    for i in 0..k {
        for j in 0..k {
            vcov[i][j] = vcov_slopes[i][j];
        }
    }
    let inv_omr = 1.0 / (1.0 - rho_ar);
    let mut var_cons = sigma_e * sigma_e / (n as f64);
    for i in 0..k {
        let mut cov_ic = 0.0;
        for j in 0..k {
            cov_ic -= vcov_slopes[i][j] * x_grand[j] * inv_omr;
            var_cons += x_grand[i] * vcov_slopes[i][j] * x_grand[j];
        }
        vcov[i][k] = cov_ic;
        vcov[k][i] = cov_ic;
    }
    vcov[k][k] = var_cons.max(0.0);
    let ses: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();

    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("rho_ar".to_string(), Cell::Number(rho_ar));
    extra_e.insert("r2_w".to_string(), Cell::Number(r2_w));
    extra_e.insert("sigma_e".to_string(), Cell::Number(sigma_e));
    extra_e.insert("ivar".to_string(), Cell::String(panel_var.to_string()));
    extra_e.insert("tvar".to_string(), Cell::String(time_var.to_string()));
    extra_e.insert("model".to_string(), Cell::String("fe".to_string()));
    extra_e.insert("cmd".to_string(), Cell::String("xtregar".to_string()));

    let fitted = FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names: fe0.term_names,
        terms: fe0.terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m: rank_slopes,
        df_r,
        df_a: Some(n_g.saturating_sub(1)),
        absvar: Some(panel_var.to_string()),
        mss: (tss_w - rss).max(0.0),
        rss,
        r2: r2_w,
        r2_a: r2_w,
        rmse: sigma_e,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: rank_slopes + 1,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, rho_ar))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XtglsPanels {
    Iid,
    Heteroskedastic,
    Correlated,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XtglsCorr {
    Independent,
    Ar1,
    Psar1,
}

/// `[XT] xtgls` — Feasible Generalized Least Squares (FGLS / IGLS) for panel data
/// supporting homoskedastic/heteroskedastic/cross-sectionally correlated panels and
/// independent, common AR(1), or panel-specific AR(1) autocorrelation.
#[allow(clippy::too_many_arguments)]
pub fn fit_xtgls(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    panel_var: &str,
    time_var: Option<&str>,
    mask: &[bool],
    panels_mode: XtglsPanels,
    corr_mode: XtglsCorr,
    igls: bool,
    noconstant: bool,
) -> Result<(FittedRegression, f64), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let p_col = dataset.column_index(panel_var)?;
    let t_col = match time_var {
        Some(tv) => Some(dataset.column_index(tv)?),
        None => None,
    };

    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() || row[p_col].is_missing() {
            continue;
        }
        if let Some(tc) = t_col {
            if row[tc].as_number().is_none() {
                continue;
            }
        }
        if referenced_cols.iter().any(|&c| row[c].as_number().is_none()) {
            continue;
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }
    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        for (name, term) in expand_rhs_token(dataset, token, &est_rows)? {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    let k = terms.len();
    let p = k + if noconstant { 0 } else { 1 };
    if n <= p {
        return Err("insufficient observations for xtgls".to_string());
    }

    // Group rows by panel, ordered by time variable (or original row order)
    let mut panel_map: HashMap<String, Vec<(f64, usize)>> = HashMap::new();
    for (ord, &r) in est_rows.iter().enumerate() {
        let pk = cell_key_string(&dataset.rows[r][p_col]);
        let tv = t_col
            .and_then(|tc| dataset.rows[r][tc].as_number())
            .unwrap_or(ord as f64);
        panel_map.entry(pk).or_default().push((tv, r));
    }
    let mut panel_keys: Vec<String> = panel_map.keys().cloned().collect();
    panel_keys.sort();
    for v in panel_map.values_mut() {
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    let n_g = panel_keys.len();

    // Build per-panel (y_i, X_i) matrices
    let mut y_panels: Vec<Vec<f64>> = Vec::with_capacity(n_g);
    let mut x_panels: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_g);
    for pk in &panel_keys {
        let rows = &panel_map[pk];
        let mut yp = Vec::with_capacity(rows.len());
        let mut xp = Vec::with_capacity(rows.len());
        for &(_, r) in rows {
            let row = &dataset.rows[r];
            yp.push(row[depvar_col].as_number().unwrap());
            let mut xr = Vec::with_capacity(p);
            for term in &terms {
                xr.push(term.eval(row).unwrap());
            }
            if !noconstant {
                xr.push(1.0);
            }
            xp.push(xr);
        }
        y_panels.push(yp);
        x_panels.push(xp);
    }

    // Initial OLS estimate
    let mut x_all = Vec::with_capacity(n);
    let mut y_all = Vec::with_capacity(n);
    for g in 0..n_g {
        for t in 0..y_panels[g].len() {
            x_all.push(x_panels[g][t].clone());
            y_all.push(y_panels[g][t]);
        }
    }
    let (mut beta, _, _) = solve_ols_qr(x_all, y_all);
    let mut vcov = vec![vec![0.0; p]; p];
    let mut rho_reported = 0.0;

    let max_iter = if igls { 100 } else { 1 };
    let is_balanced = y_panels.iter().all(|yp| yp.len() == y_panels[0].len());
    let t_len = y_panels[0].len();

    // Estimate AR(1) rho ONCE from initial OLS residuals and hold fixed during IGLS
    // iterations over Sigma (matching Stata `[XT] xtgls` Methods & Formulas).
    let mut rhos = vec![0.0; n_g];
    {
        let mut e0_panels: Vec<Vec<f64>> = Vec::with_capacity(n_g);
        for g in 0..n_g {
            let mut ep = Vec::with_capacity(y_panels[g].len());
            for t in 0..y_panels[g].len() {
                let xb: f64 = (0..p).map(|j| x_panels[g][t][j] * beta[j]).sum();
                ep.push(y_panels[g][t] - xb);
            }
            e0_panels.push(ep);
        }
        match corr_mode {
            XtglsCorr::Independent => {}
            XtglsCorr::Ar1 => {
                let mut num = 0.0;
                let mut den = 0.0;
                for ep in &e0_panels {
                    for t in 1..ep.len() {
                        num += ep[t] * ep[t - 1];
                        den += ep[t - 1] * ep[t - 1];
                    }
                }
                let rho = if den > 0.0 {
                    (num / den).clamp(-0.999, 0.999)
                } else {
                    0.0
                };
                rho_reported = rho;
                rhos.fill(rho);
            }
            XtglsCorr::Psar1 => {
                for (g, ep) in e0_panels.iter().enumerate() {
                    let mut num = 0.0;
                    let mut den = 0.0;
                    for t in 1..ep.len() {
                        num += ep[t] * ep[t - 1];
                        den += ep[t - 1] * ep[t - 1];
                    }
                    rhos[g] = if den > 0.0 {
                        (num / den).clamp(-0.999, 0.999)
                    } else {
                        0.0
                    };
                }
                rho_reported = rhos.iter().sum::<f64>() / (n_g as f64);
            }
        }
    }

    // Apply Prais-Winsten AR(1) transformation to y and X once with fixed rhos
    let mut yt_panels: Vec<Vec<f64>> = Vec::with_capacity(n_g);
    let mut xt_panels: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_g);
    for g in 0..n_g {
        let rho = rhos[g];
        let s1 = (1.0 - rho * rho).max(1e-12).sqrt();
        let tg = y_panels[g].len();
        let mut yt = Vec::with_capacity(tg);
        let mut xt = Vec::with_capacity(tg);
        for t in 0..tg {
            if t == 0 {
                yt.push(s1 * y_panels[g][0]);
                xt.push(x_panels[g][0].iter().map(|&v| s1 * v).collect());
            } else {
                yt.push(y_panels[g][t] - rho * y_panels[g][t - 1]);
                let xr: Vec<f64> = x_panels[g][t]
                    .iter()
                    .zip(&x_panels[g][t - 1])
                    .map(|(&cur, &prv)| cur - rho * prv)
                    .collect();
                xt.push(xr);
            }
        }
        yt_panels.push(yt);
        xt_panels.push(xt);
    }

    for _iter in 0..max_iter {
        // Compute Prais-Winsten transformed residuals et_it = yt_it - xt_it b
        let mut et_panels: Vec<Vec<f64>> = Vec::with_capacity(n_g);
        for g in 0..n_g {
            let tg = yt_panels[g].len();
            let mut et = Vec::with_capacity(tg);
            for t in 0..tg {
                let xb: f64 = (0..p).map(|j| xt_panels[g][t][j] * beta[j]).sum();
                et.push(yt_panels[g][t] - xb);
            }
            et_panels.push(et);
        }

        // 4. Form X' Omega^{-1} X and X' Omega^{-1} y
        let mut xox = vec![vec![0.0; p]; p];
        let mut xoy = vec![0.0; p];

        if panels_mode == XtglsPanels::Correlated && is_balanced && t_len > n_g {
            // Cross-panel covariance Sigma (n_g x n_g)
            let mut sigma = vec![vec![0.0; n_g]; n_g];
            for i in 0..n_g {
                for j in 0..n_g {
                    let s: f64 = (0..t_len).map(|t| et_panels[i][t] * et_panels[j][t]).sum();
                    sigma[i][j] = s / (t_len as f64);
                }
            }
            // Regularize slightly only if near-singular
            let sigma_inv = invert_matrix(&sigma).map_err(|_| {
                "xtgls: cross-panel error covariance matrix is singular".to_string()
            })?;
            for t in 0..t_len {
                for i in 0..n_g {
                    for j in 0..n_g {
                        let wij = sigma_inv[i][j];
                        for a in 0..p {
                            xoy[a] += xt_panels[i][t][a] * wij * yt_panels[j][t];
                            for b in 0..p {
                                xox[a][b] += xt_panels[i][t][a] * wij * xt_panels[j][t][b];
                            }
                        }
                    }
                }
            }
        } else {
            // Diagonal across panels: iid or heteroskedastic
            let mut inv_var = vec![1.0; n_g];
            match panels_mode {
                XtglsPanels::Iid => {
                    let s2: f64 = et_panels
                        .iter()
                        .flat_map(|ep| ep.iter())
                        .map(|&e| e * e)
                        .sum::<f64>()
                        / (n as f64);
                    let iv = if s2 > 0.0 { 1.0 / s2 } else { 1.0 };
                    inv_var.fill(iv);
                }
                XtglsPanels::Heteroskedastic | XtglsPanels::Correlated => {
                    for g in 0..n_g {
                        let s2: f64 = et_panels[g].iter().map(|&e| e * e).sum::<f64>()
                            / (et_panels[g].len() as f64);
                        inv_var[g] = if s2 > 0.0 { 1.0 / s2 } else { 1.0 };
                    }
                }
            }
            for g in 0..n_g {
                let w = inv_var[g];
                for t in 0..yt_panels[g].len() {
                    for a in 0..p {
                        xoy[a] += w * xt_panels[g][t][a] * yt_panels[g][t];
                        for b in 0..p {
                            xox[a][b] += w * xt_panels[g][t][a] * xt_panels[g][t][b];
                        }
                    }
                }
            }
        }

        let xox_inv = invert_matrix(&xox)
            .map_err(|_| "xtgls: design matrix is singular".to_string())?;
        let mut beta_new = vec![0.0; p];
        for i in 0..p {
            for j in 0..p {
                beta_new[i] += xox_inv[i][j] * xoy[j];
            }
        }
        let max_diff = beta
            .iter()
            .zip(&beta_new)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        beta = beta_new;
        vcov = xox_inv;
        if max_diff < 1e-7 {
            break;
        }
    }

    let ses: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
    // Wald chi2 of slope coefficients
    let chi2 = if k > 0 {
        let v_sub: Vec<Vec<f64>> = (0..k).map(|i| vcov[i][..k].to_vec()).collect();
        invert_matrix(&v_sub).ok().map(|vi| {
            let mut q = 0.0;
            for i in 0..k {
                for j in 0..k {
                    q += beta[i] * vi[i][j] * beta[j];
                }
            }
            q.max(0.0)
        })
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
    extra_e.insert("N_t".to_string(), Cell::Number(t_len as f64));
    extra_e.insert("rho".to_string(), Cell::Number(rho_reported));
    extra_e.insert("ivar".to_string(), Cell::String(panel_var.to_string()));
    if let Some(tv) = time_var {
        extra_e.insert("tvar".to_string(), Cell::String(tv.to_string()));
    }
    extra_e.insert("cmd".to_string(), Cell::String("xtgls".to_string()));

    let fitted = FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: k,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2,
        r2_p: None,
        rank: p,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, rho_reported))
}
