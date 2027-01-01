use super::*;

/// Conditional fixed-effects Poisson regression (`[XT] xtpoisson, fe`, Hausman-Hall-Griliches 1984).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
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
    vce: VceMode,
    cluster_col: Option<usize>,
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
    let mut group_cluster: HashMap<String, String> = HashMap::new();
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
        let ckey_opt = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => Some(cell_key_string(c)),
                _ => continue,
            }
        } else {
            None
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
        let gkey = cell_key_string(gcell);
        if let Some(ck) = ckey_opt {
            if let Some(prev) = group_cluster.get(&gkey) {
                if prev != &ck {
                    return Err(crate::errors::rc_err(
                        498,
                        "panels are not nested within clusters",
                    ));
                }
            } else {
                group_cluster.insert(gkey.clone(), ck);
            }
        }
        sample_mask[row_idx] = true;
        n_obs += 1;
        if !groups_map.contains_key(&gkey) {
            group_order.push(gkey.clone());
        }
        groups_map.entry(gkey).or_default().push(Obs {
            y: yv,
            x: xrow,
            offset,
        });
    }

    let mut kept_groups: Vec<Vec<Obs>> = Vec::with_capacity(group_order.len());
    let mut kept_clusters: Vec<String> = Vec::with_capacity(group_order.len());
    for k in group_order {
        if let Some(g) = groups_map.remove(&k) {
            if !g.is_empty() {
                let ck = group_cluster.remove(&k).unwrap_or_else(|| k.clone());
                kept_groups.push(g);
                kept_clusters.push(ck);
            }
        }
    }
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
    let v_oim = invert_matrix(&info)
        .map_err(|_| "xtpoisson, re: singular information matrix".to_string())?;
    let use_rob = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
    let (vcov, n_clust_opt) = if use_rob {
        let beta = &params[..p_beta];
        let lnalpha = params[p_beta].clamp(-20.0, 20.0);
        let theta = (-lnalpha).exp();
        let mut c_map: HashMap<String, Vec<f64>> = HashMap::new();
        for (gi, g) in kept_groups.iter().enumerate() {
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
            let sc = c_map.entry(kept_clusters[gi].clone()).or_insert_with(|| vec![0.0; k_total]);
            for j in 0..p_beta {
                sc[j] += sum_y_x[j] - ratio * sum_mu_x[j];
            }
            let d_dtheta = digamma(sum_y + theta) - digamma(theta)
                + theta.ln()
                + 1.0
                - (theta + sum_mu).ln()
                - ratio;
            sc[p_beta] += -theta * d_dtheta;
        }
        let m_c = c_map.len();
        let mut meat = vec![vec![0.0; k_total]; k_total];
        for sc in c_map.values() {
            for a in 0..k_total {
                for b in 0..k_total {
                    meat[a][b] += sc[a] * sc[b];
                }
            }
        }
        let scale = if m_c > 1 {
            (m_c as f64) / ((m_c - 1) as f64)
        } else {
            1.0
        };
        (sandwich_matrix(&v_oim, &meat, scale), Some(m_c))
    } else {
        (v_oim, None)
    };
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
    extra_e.insert("ivar".to_string(), Cell::String(group_name.clone()));
    if let Some(nc) = n_clust_opt {
        extra_e.insert("N_clust".to_string(), Cell::Number(nc as f64));
        extra_e.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        match &vce {
            VceMode::Cluster(cv) => {
                extra_e.insert("vce".to_string(), Cell::String("cluster".to_string()));
                extra_e.insert("clustvar".to_string(), Cell::String(cv.clone()));
            }
            _ => {
                extra_e.insert("vce".to_string(), Cell::String("robust".to_string()));
                extra_e.insert("clustvar".to_string(), Cell::String(group_name));
            }
        }
    } else {
        extra_e.insert("vce".to_string(), Cell::String("oim".to_string()));
    }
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
        vce,
        n_clust: n_clust_opt,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}
