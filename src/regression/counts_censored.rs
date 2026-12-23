use super::*;


#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_poisson_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let p = terms.len() + if noconstant { 0 } else { 1 };
    if p == 0 {
        return Err("poisson requires at least one regressor or constant".to_string());
    }

    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv < 0.0 {
            return Err("poisson: depvar must be greater than or equal to zero".to_string());
        }
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        let ov = if let Some(ocol) = offset_col {
            let Some(raw) = cells[ocol].as_number() else {
                continue;
            };
            if offset_is_log {
                if raw <= 0.0 {
                    continue;
                }
                raw.ln()
            } else {
                raw
            }
        } else {
            0.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y.len();
    if n <= p {
        return Err("insufficient observations".to_string());
    }
    let sum_w: f64 = w_vec.iter().sum();
    let sum_wy: f64 = y.iter().zip(&w_vec).map(|(&yi, &wi)| wi * yi).sum();
    let sum_wexp: f64 = o_vec.iter().zip(&w_vec).map(|(&oi, &wi)| wi * oi.exp()).sum();
    let ln_fact: Vec<f64> = y.iter().map(|&yi| ln_gamma(yi + 1.0)).collect();

    let ll_0: f64 = if !noconstant {
        let rate0 = (sum_wy / sum_wexp.max(1e-15)).max(1e-15);
        let ln_r0 = rate0.ln();
        (0..n)
            .map(|i| w_vec[i] * (y[i] * (ln_r0 + o_vec[i]) - (ln_r0 + o_vec[i]).exp() - ln_fact[i]))
            .sum()
    } else {
        (0..n)
            .map(|i| w_vec[i] * (y[i] * o_vec[i] - o_vec[i].exp() - ln_fact[i]))
            .sum()
    };

    // Collinearity detection putting _cons first
    let mut qr_order: Vec<usize> = Vec::with_capacity(p);
    if !noconstant {
        qr_order.push(p - 1);
        qr_order.extend(0..(p - 1));
    } else {
        qr_order.extend(0..p);
    }
    let a_qr: Vec<Vec<f64>> = x
        .iter()
        .map(|row| qr_order.iter().map(|&col| row[col]).collect())
        .collect();
    let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (qr_idx, &orig_col) in qr_order.iter().enumerate() {
        if qr_idx < r_qr.len() && r_qr[qr_idx][qr_idx].abs() > 1e-10 {
            active_cols.push(orig_col);
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    if k_act == 0 {
        return Err("poisson: all regressors are collinear".to_string());
    }
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let mut beta_sub = vec![0.0; k_act];
    if !noconstant {
        if let Some(pos) = active_cols.iter().position(|&c| c == p - 1) {
            beta_sub[pos] = (sum_wy / sum_wexp.max(1e-15)).max(1e-8).ln();
        }
    }

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_act {
                eta += x_sub[i][j] * b[j];
            }
            if eta > 50.0 {
                return f64::NEG_INFINITY;
            }
            ll += w_vec[i] * (y[i] * eta - eta.exp() - ln_fact[i]);
        }
        ll
    };

    let mut current_ll = eval_ll(&beta_sub);
    let mut converged = false;
    for _iter in 0..80 {
        let mut grad = vec![0.0; k_act];
        let mut hess = vec![vec![0.0; k_act]; k_act];
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_act {
                eta += x_sub[i][j] * beta_sub[j];
            }
            let mu = eta.clamp(-30.0, 30.0).exp();
            let s = w_vec[i] * (y[i] - mu);
            let h = w_vec[i] * mu;
            for j in 0..k_act {
                let xij = x_sub[i][j];
                grad[j] += s * xij;
                for k in j..k_act {
                    hess[j][k] += h * xij * x_sub[i][k];
                }
            }
        }
        for j in 0..k_act {
            for k in 0..j {
                hess[j][k] = hess[k][j];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_beta = beta_sub.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..k_act {
                next_beta[j] = beta_sub[j] + alpha * step[j];
            }
            let cand_ll = eval_ll(&next_beta);
            if cand_ll.is_finite() && cand_ll >= current_ll - 1e-12 {
                next_ll = cand_ll;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - current_ll).abs();
        beta_sub = next_beta;
        current_ll = next_ll;
        if max_step * alpha < 1e-10 || ll_diff < 1e-12 {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err("poisson did not converge".to_string());
    }

    // Final negative Hessian and scores
    let mut hess_sub = vec![vec![0.0; k_act]; k_act];
    let mut row_scores = vec![0.0; n];
    for i in 0..n {
        let mut eta = o_vec[i];
        for j in 0..k_act {
            eta += x_sub[i][j] * beta_sub[j];
        }
        let mu = eta.clamp(-30.0, 30.0).exp();
        row_scores[i] = w_vec[i] * (y[i] - mu);
        let h = w_vec[i] * mu;
        for j in 0..k_act {
            for k in j..k_act {
                hess_sub[j][k] += h * x_sub[i][j] * x_sub[i][k];
            }
        }
    }
    for j in 0..k_act {
        for k in 0..j {
            hess_sub[j][k] = hess_sub[k][j];
        }
    }
    let bread_sub = invert_matrix(&hess_sub)?;

    let mut beta = vec![0.0; p];
    let mut bread = vec![vec![0.0; p]; p];
    for (ai, &orig_i) in active_cols.iter().enumerate() {
        beta[orig_i] = beta_sub[ai];
        for (aj, &orig_j) in active_cols.iter().enumerate() {
            bread[orig_i][orig_j] = bread_sub[ai][aj];
        }
    }

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let s2 = row_scores[i] * row_scores[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += s2 * x[i][j] * x[i][k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    sc[j] += row_scores[i] * x[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; p]; p];
            for u in cluster_scores.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };

    let ses = diag_sqrt(&vcov);
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let effective_n = if matches!(weights.map(|w| w.kind), Some(WeightKind::FWeight)) {
        sum_w.round() as usize
    } else {
        n
    };

    Ok(FittedRegression {
        kind: ModelKind::Poisson,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: effective_n,
        df_m: if noconstant { k_act } else { k_act.saturating_sub(1) },
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: k_act,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_nbreg_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    // First fit Poisson model for warm start and LR test of alpha = 0
    let pois = fit_poisson_mle(
        dataset,
        depvar_col,
        depvar_name.clone(),
        term_names.clone(),
        terms.clone(),
        row_indices,
        noconstant,
        VceMode::Oim,
        weights,
        offset_col,
        offset_is_log,
    )?;

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv < 0.0 {
            return Err("nbreg: depvar must be greater than or equal to zero".to_string());
        }
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        let ov = if let Some(ocol) = offset_col {
            let Some(raw) = cells[ocol].as_number() else {
                continue;
            };
            if offset_is_log {
                if raw <= 0.0 {
                    continue;
                }
                raw.ln()
            } else {
                raw
            }
        } else {
            0.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y.len();
    if n <= p + 1 {
        return Err("insufficient observations".to_string());
    }
    let ln_fact: Vec<f64> = y.iter().map(|&yi| ln_gamma(yi + 1.0)).collect();

    // Active columns (collinearity removal, _cons first)
    let mut qr_order: Vec<usize> = Vec::with_capacity(p);
    if !noconstant {
        qr_order.push(p - 1);
        qr_order.extend(0..(p - 1));
    } else {
        qr_order.extend(0..p);
    }
    let a_qr: Vec<Vec<f64>> = x
        .iter()
        .map(|row| qr_order.iter().map(|&col| row[col]).collect())
        .collect();
    let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (qr_idx, &orig_col) in qr_order.iter().enumerate() {
        if qr_idx < r_qr.len() && r_qr[qr_idx][qr_idx].abs() > 1e-10 {
            active_cols.push(orig_col);
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let eval_nb2_ll = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> f64 {
        let lnalpha = th[k_b];
        if !(-20.0..=15.0).contains(&lnalpha) {
            return f64::NEG_INFINITY;
        }
        let alpha = lnalpha.exp();
        let r = 1.0 / alpha;
        let lg_r = ln_gamma(r);
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            if !(-30.0..=30.0).contains(&eta) {
                return f64::NEG_INFINITY;
            }
            let mu = eta.exp();
            let p_r = r / (r + mu);
            let p_m = mu / (r + mu);
            ll += w_vec[i]
                * (ln_gamma(y[i] + r) - lg_r - ln_fact[i] + r * p_r.ln() + y[i] * p_m.ln());
        }
        ll
    };

    let eval_nb2_scores = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> Vec<Vec<f64>> {
        let lnalpha = th[k_b];
        let alpha = lnalpha.exp();
        let r = 1.0 / alpha;
        let psi_r = digamma(r);
        let mut scores = vec![vec![0.0; k_b + 1]; n];
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            let mu = eta.clamp(-30.0, 30.0).exp();
            let d_eta = w_vec[i] * (y[i] - mu) / (1.0 + alpha * mu);
            for j in 0..k_b {
                scores[i][j] = d_eta * x_use[i][j];
            }
            let d_lna = -w_vec[i]
                * r
                * (digamma(y[i] + r) - psi_r + (r / (r + mu)).ln() + 1.0
                    - (y[i] + r) / (r + mu));
            scores[i][k_b] = d_lna;
        }
        scores
    };

    // Constant-only NB2 model for ll_0
    let x_const = vec![vec![1.0]; n];
    let sum_w: f64 = w_vec.iter().sum();
    let sum_wy: f64 = y.iter().zip(&w_vec).map(|(&yi, &wi)| wi * yi).sum();
    let sum_wo: f64 = o_vec.iter().zip(&w_vec).map(|(&oi, &wi)| wi * oi.exp()).sum();
    let init0 = vec![(sum_wy / sum_wo.max(1e-12)).max(1e-8).ln(), 0.0];
    let (_, ll_0, _) = optimize_mle_nr(
        init0,
        &|th| eval_nb2_ll(th, &x_const, 1),
        &|th| {
            let sc = eval_nb2_scores(th, &x_const, 1);
            let mut g = vec![0.0; 2];
            for row in &sc {
                g[0] += row[0];
                g[1] += row[1];
            }
            g
        },
        60,
    )?;

    // Full NB2 model initialized from Poisson coefficients
    let mut init_full = Vec::with_capacity(k_act + 1);
    for &c in &active_cols {
        init_full.push(pois.coefs[c]);
    }
    init_full.push(0.0); // lnalpha = 0 => alpha = 1
    let (theta_sub, current_ll, neg_h_sub) = optimize_mle_nr(
        init_full,
        &|th| eval_nb2_ll(th, &x_sub, k_act),
        &|th| {
            let sc = eval_nb2_scores(th, &x_sub, k_act);
            let mut g = vec![0.0; k_act + 1];
            for row in &sc {
                for j in 0..=k_act {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread_sub = invert_matrix(&neg_h_sub)?;
    let obs_scores = eval_nb2_scores(&theta_sub, &x_sub, k_act);
    let d_act = k_act + 1;

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += s[j] * s[k];
                    }
                }
            }
            (sandwich_matrix(&bread_sub, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_act]);
                for j in 0..d_act {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for u in cluster_scores.values() {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    // Expand to full p + 1 vector: [terms..., (_cons), /lnalpha]
    let d_full = p + 1;
    let mut full_map = active_cols.clone();
    full_map.push(p);
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for (ai, &fi) in full_map.iter().enumerate() {
        coefs[fi] = theta_sub[ai];
        for (aj, &fj) in full_map.iter().enumerate() {
            vcov[fi][fj] = vcov_sub[ai][aj];
        }
    }
    let ses = diag_sqrt(&vcov);
    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/lnalpha".to_string());

    let alpha = theta_sub[k_act].exp();
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let ll_c = pois.ll.unwrap_or(0.0);
    let chi2_c = (2.0 * (current_ll - ll_c)).max(0.0);
    let mut extra_e = HashMap::new();
    extra_e.insert("alpha".to_string(), Cell::Number(alpha));
    extra_e.insert("ll_c".to_string(), Cell::Number(ll_c));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    let effective_n = if matches!(weights.map(|w| w.kind), Some(WeightKind::FWeight)) {
        sum_w.round() as usize
    } else {
        n
    };

    Ok(FittedRegression {
        kind: ModelKind::Nbreg,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: effective_n,
        df_m: if noconstant { k_act } else { k_act.saturating_sub(1) },
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: d_act,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_tobit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    ll_limit: Option<f64>,
    ul_limit: Option<f64>,
    vce: VceMode,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        let wv = if let Some(ws) = weights {
            let Some(raw) = cells[ws.col].as_number() else {
                continue;
            };
            if raw <= 0.0 {
                continue;
            }
            raw
        } else {
            1.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for term in &terms {
            let Some(v) = term.eval(cells) else {
                ok = false;
                break;
            };
            xrow.push(v);
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        w_vec.push(wv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y.len();
    if n <= p + 1 {
        return Err("insufficient observations".to_string());
    }

    let mut n_lc = 0usize;
    let mut n_rc = 0usize;
    let mut n_unc = 0usize;
    // Censored status: -1 = left, 0 = uncensored, 1 = right
    let cens: Vec<i8> = y
        .iter()
        .map(|&yv| {
            if let Some(l) = ll_limit {
                if yv <= l {
                    n_lc += 1;
                    return -1;
                }
            }
            if let Some(u) = ul_limit {
                if yv >= u {
                    n_rc += 1;
                    return 1;
                }
            }
            n_unc += 1;
            0
        })
        .collect();

    // Active columns
    let mut qr_order: Vec<usize> = Vec::with_capacity(p);
    if !noconstant {
        qr_order.push(p - 1);
        qr_order.extend(0..(p - 1));
    } else {
        qr_order.extend(0..p);
    }
    let a_qr: Vec<Vec<f64>> = x
        .iter()
        .map(|row| qr_order.iter().map(|&col| row[col]).collect())
        .collect();
    let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (qr_idx, &orig_col) in qr_order.iter().enumerate() {
        if qr_idx < r_qr.len() && r_qr[qr_idx][qr_idx].abs() > 1e-10 {
            active_cols.push(orig_col);
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
    let eval_tobit_ll = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> f64 {
        let sigma = th[k_b];
        if !sigma.is_finite() || sigma <= 1e-8 {
            return f64::NEG_INFINITY;
        }
        let ln_sig = sigma.ln();
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = 0.0;
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            let li = match cens[i] {
                -1 => ln_normal_cdf((ll_limit.unwrap() - eta) / sigma),
                1 => ln_normal_cdf((eta - ul_limit.unwrap()) / sigma),
                _ => {
                    let z = (y[i] - eta) / sigma;
                    -half_ln_2pi - ln_sig - 0.5 * z * z
                }
            };
            ll += w_vec[i] * li;
        }
        ll
    };

    let eval_tobit_scores = |th: &[f64], x_use: &[Vec<f64>], k_b: usize| -> Vec<Vec<f64>> {
        let sigma = th[k_b];
        let mut scores = vec![vec![0.0; k_b + 1]; n];
        for i in 0..n {
            let mut eta = 0.0;
            for j in 0..k_b {
                eta += x_use[i][j] * th[j];
            }
            let (d_eta, d_sig) = match cens[i] {
                -1 => {
                    let a = (ll_limit.unwrap() - eta) / sigma;
                    let m = inv_mills(a);
                    (-m / sigma, -m * a / sigma)
                }
                1 => {
                    let b = (eta - ul_limit.unwrap()) / sigma;
                    let m = inv_mills(b);
                    (m / sigma, -m * b / sigma)
                }
                _ => {
                    let z = (y[i] - eta) / sigma;
                    (z / sigma, (z * z - 1.0) / sigma)
                }
            };
            for j in 0..k_b {
                scores[i][j] = w_vec[i] * d_eta * x_use[i][j];
            }
            scores[i][k_b] = w_vec[i] * d_sig;
        }
        scores
    };

    // Constant-only model for ll_0
    let y_mean: f64 = y.iter().sum::<f64>() / (n as f64);
    let y_sd: f64 = (y.iter().map(|&v| (v - y_mean).powi(2)).sum::<f64>() / (n as f64))
        .sqrt()
        .max(1e-3);
    let x_const = vec![vec![1.0]; n];
    let (_, ll_0, _) = optimize_mle_nr(
        vec![y_mean, y_sd],
        &|th| eval_tobit_ll(th, &x_const, 1),
        &|th| {
            let sc = eval_tobit_scores(th, &x_const, 1);
            let mut g = vec![0.0; 2];
            for row in &sc {
                g[0] += row[0];
                g[1] += row[1];
            }
            g
        },
        60,
    )?;

    // OLS warm start for full model
    let (ols_b, _, _) = solve_ols_qr(x_sub.clone(), y.clone());
    let mut rss = 0.0;
    for i in 0..n {
        let pred: f64 = x_sub[i].iter().zip(&ols_b).map(|(a, b)| a * b).sum();
        rss += (y[i] - pred).powi(2);
    }
    let init_sig = (rss / (n as f64)).sqrt().max(1e-3);
    let mut init_full = ols_b;
    init_full.push(init_sig);

    let (theta_sub, current_ll, neg_h_sub) = optimize_mle_nr(
        init_full,
        &|th| eval_tobit_ll(th, &x_sub, k_act),
        &|th| {
            let sc = eval_tobit_scores(th, &x_sub, k_act);
            let mut g = vec![0.0; k_act + 1];
            for row in &sc {
                for j in 0..=k_act {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread_sub = invert_matrix(&neg_h_sub)?;
    let obs_scores = eval_tobit_scores(&theta_sub, &x_sub, k_act);
    let d_act = k_act + 1;

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += s[j] * s[k];
                    }
                }
            }
            (sandwich_matrix(&bread_sub, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_act]);
                for j in 0..d_act {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for u in cluster_scores.values() {
                for j in 0..d_act {
                    for k in 0..d_act {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    let d_full = p + 1;
    let mut full_map = active_cols.clone();
    full_map.push(p);
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for (ai, &fi) in full_map.iter().enumerate() {
        coefs[fi] = theta_sub[ai];
        for (aj, &fj) in full_map.iter().enumerate() {
            vcov[fi][fj] = vcov_sub[ai][aj];
        }
    }
    let ses = diag_sqrt(&vcov);
    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/sigma".to_string());

    let df_m = if noconstant { k_act } else { k_act.saturating_sub(1) };
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 {
        1.0 - current_ll / ll_0
    } else {
        0.0
    };
    let mut extra_e = HashMap::new();
    extra_e.insert("N_unc".to_string(), Cell::Number(n_unc as f64));
    extra_e.insert("N_lc".to_string(), Cell::Number(n_lc as f64));
    extra_e.insert("N_rc".to_string(), Cell::Number(n_rc as f64));

    Ok(FittedRegression {
        kind: ModelKind::Tobit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m,
        df_r: n.saturating_sub(df_m),
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: Some(ll_0),
        chi2: Some(chi2),
        r2_p: Some(r2_p),
        rank: d_act,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_heckman(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    sel_depvar_col: Option<usize>,
    z_term_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    twostep: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let px = x_terms.len() + if noconstant { 0 } else { 1 };
    let pz = z_terms.len() + 1;

    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<Option<f64>> = Vec::new();
    let mut sel_flags: Vec<bool> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut zrow = Vec::with_capacity(pz);
        let mut z_ok = true;
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zrow.push(v);
            } else {
                z_ok = false;
                break;
            }
        }
        if !z_ok {
            continue;
        }
        zrow.push(1.0);

        let y_opt = cells[depvar_col].as_number();
        let is_selected = if let Some(scol) = sel_depvar_col {
            match cells[scol].as_number() {
                Some(v) => v != 0.0 && y_opt.is_some(),
                None => continue,
            }
        } else {
            y_opt.is_some()
        };

        let mut xrow = vec![0.0; px];
        if is_selected {
            let mut x_ok = true;
            for (j, t) in x_terms.iter().enumerate() {
                if let Some(v) = t.eval(cells) {
                    xrow[j] = v;
                } else {
                    x_ok = false;
                    break;
                }
            }
            if !x_ok {
                continue;
            }
            if !noconstant {
                xrow[px - 1] = 1.0;
            }
        }

        x_rows.push(xrow);
        z_rows.push(zrow);
        y_vals.push(if is_selected { y_opt } else { None });
        sel_flags.push(is_selected);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_sel = sel_flags.iter().filter(|&&s| s).count();
    let n_nonsel = n - n_sel;
    if n_sel <= px || n_nonsel == 0 {
        return Err("heckman: insufficient selected or nonselected observations".to_string());
    }

    // Step 1: First-stage Probit of sel_flags on z_rows
    let eval_probit_ll = |g: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
            ll += if sel_flags[i] {
                ln_normal_cdf(zg)
            } else {
                ln_normal_cdf(-zg)
            };
        }
        ll
    };
    let eval_probit_grad = |g: &[f64]| -> Vec<f64> {
        let mut grad = vec![0.0; pz];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
            let s = if sel_flags[i] {
                inv_mills(zg)
            } else {
                -inv_mills(-zg)
            };
            for j in 0..pz {
                grad[j] += s * z_rows[i][j];
            }
        }
        grad
    };
    let p_bar = (n_sel as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4);
    let mut init_g = vec![0.0; pz];
    init_g[pz - 1] = normal_inv_cdf(p_bar);
    let (gamma_hat, _, neg_h_g) = optimize_mle_nr(init_g, &eval_probit_ll, &eval_probit_grad, 60)?;
    let v_gamma = invert_matrix(&neg_h_g)?;

    // Step 2: Inverse Mills ratio on selected observations + OLS on [X, lambda]
    let mut w_mat: Vec<Vec<f64>> = Vec::with_capacity(n_sel);
    let mut y_sel: Vec<f64> = Vec::with_capacity(n_sel);
    let mut z_sel: Vec<Vec<f64>> = Vec::with_capacity(n_sel);
    let mut delta_sel: Vec<f64> = Vec::with_capacity(n_sel);
    for i in 0..n {
        if !sel_flags[i] {
            continue;
        }
        let zg: f64 = z_rows[i].iter().zip(&gamma_hat).map(|(a, b)| a * b).sum();
        let lam = inv_mills(zg);
        let delta = lam * (lam + zg);
        let mut wrow = x_rows[i].clone();
        wrow.push(lam);
        w_mat.push(wrow);
        y_sel.push(y_vals[i].unwrap());
        z_sel.push(z_rows[i].clone());
        delta_sel.push(delta);
    }

    let (b_twostep, _, _) = solve_ols_qr(w_mat.clone(), y_sel.clone());
    let beta_ts = b_twostep[..px].to_vec();
    let lambda_ts = b_twostep[px];
    let mut rss_ts = 0.0;
    for i in 0..n_sel {
        let pred: f64 = w_mat[i].iter().zip(&b_twostep).map(|(a, b)| a * b).sum();
        rss_ts += (y_sel[i] - pred).powi(2);
    }
    let mean_delta = delta_sel.iter().sum::<f64>() / (n_sel as f64);
    let sigma2_ts = (rss_ts / (n_sel as f64) + lambda_ts * lambda_ts * mean_delta).max(1e-8);
    let sigma_ts = sigma2_ts.sqrt();
    let rho_ts = (lambda_ts / sigma_ts).clamp(-0.99, 0.99);

    if twostep {
        // Exact Heckman (1979) two-step VCE for [beta, lambda]
        let pw = px + 1;
        let mut wtw = vec![vec![0.0; pw]; pw];
        let mut w_imrd_w = vec![vec![0.0; pw]; pw];
        let mut w_d_z = vec![vec![0.0; pz]; pw];
        let rho2 = rho_ts * rho_ts;
        for i in 0..n_sel {
            let d_i = delta_sel[i];
            let factor = 1.0 - rho2 * d_i;
            for j in 0..pw {
                for k in 0..pw {
                    wtw[j][k] += w_mat[i][j] * w_mat[i][k];
                    w_imrd_w[j][k] += factor * w_mat[i][j] * w_mat[i][k];
                }
                for l in 0..pz {
                    w_d_z[j][l] += d_i * w_mat[i][j] * z_sel[i][l];
                }
            }
        }
        let wtw_inv = invert_matrix(&wtw)?;
        // Q = rho^2 * (W' D Z) * V_gamma * (Z' D W)
        let mut tmp_q = vec![vec![0.0; pz]; pw];
        for j in 0..pw {
            for l in 0..pz {
                let mut s = 0.0;
                for m in 0..pz {
                    s += w_d_z[j][m] * v_gamma[m][l];
                }
                tmp_q[j][l] = s;
            }
        }
        let mut mid = w_imrd_w;
        for j in 0..pw {
            for k in 0..pw {
                let mut qjk = 0.0;
                for l in 0..pz {
                    qjk += tmp_q[j][l] * w_d_z[k][l];
                }
                mid[j][k] += rho2 * qjk;
            }
        }
        let v_w = sandwich_matrix(&wtw_inv, &mid, sigma2_ts);

        // Assemble full parameter vector: [beta..., select:gamma..., mills:lambda]
        let d_full = px + pz + 1;
        let mut coefs = Vec::with_capacity(d_full);
        coefs.extend_from_slice(&beta_ts);
        coefs.extend_from_slice(&gamma_hat);
        coefs.push(lambda_ts);

        let mut vcov = vec![vec![0.0; d_full]; d_full];
        for j in 0..px {
            for k in 0..px {
                vcov[j][k] = v_w[j][k];
            }
            vcov[j][px + pz] = v_w[j][px];
            vcov[px + pz][j] = v_w[px][j];
        }
        vcov[px + pz][px + pz] = v_w[px][px];
        for j in 0..pz {
            for k in 0..pz {
                vcov[px + j][px + k] = v_gamma[j][k];
            }
        }
        let ses = diag_sqrt(&vcov);

        let mut full_names = x_term_names;
        if !noconstant {
            full_names.push("_cons".to_string());
        }
        for zname in &z_term_names {
            full_names.push(format!("select:{zname}"));
        }
        full_names.push("select:_cons".to_string());
        full_names.push("mills:lambda".to_string());

        let mut extra_e = HashMap::new();
        extra_e.insert("N_selected".to_string(), Cell::Number(n_sel as f64));
        extra_e.insert("N_nonselected".to_string(), Cell::Number(n_nonsel as f64));
        extra_e.insert("rho".to_string(), Cell::Number(rho_ts));
        extra_e.insert("sigma".to_string(), Cell::Number(sigma_ts));
        extra_e.insert("lambda".to_string(), Cell::Number(lambda_ts));
        extra_e.insert("method".to_string(), Cell::String("twostep".to_string()));

        return Ok(FittedRegression {
            kind: ModelKind::Heckman,
            depvar_col,
            depvar_name,
            term_names: full_names,
            terms: x_terms,
            coefs,
            ses,
            vcov,
            noconstant,
            sample_mask,
            n_obs: n,
            df_m: if noconstant { px } else { px.saturating_sub(1) },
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
            chi2: None,
            r2_p: None,
            rank: px + pz + 1,
            vce: VceMode::Oim,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        });
    }

    // Full MLE: theta = [beta (px), gamma (pz), athrho, lnsigma]
    let d_mle = px + pz + 2;
    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
    let eval_heck_ll = |th: &[f64]| -> f64 {
        let athrho = th[px + pz];
        let lnsig = th[px + pz + 1];
        if athrho.abs() > 12.0 || !(-15.0..=15.0).contains(&lnsig) {
            return f64::NEG_INFINITY;
        }
        let rho = athrho.tanh();
        let sigma = lnsig.exp();
        let denom = (1.0 - rho * rho).max(1e-12).sqrt();
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let u = (y_vals[i].unwrap() - xb) / sigma;
                let v = (zg + rho * u) / denom;
                ll += -half_ln_2pi - lnsig - 0.5 * u * u + ln_normal_cdf(v);
            } else {
                ll += ln_normal_cdf(-zg);
            }
        }
        ll
    };

    let eval_heck_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let athrho = th[px + pz];
        let lnsig = th[px + pz + 1];
        let rho = athrho.tanh();
        let sigma = lnsig.exp();
        let one_m_r2 = (1.0 - rho * rho).max(1e-12);
        let denom = one_m_r2.sqrt();
        // d(rho)/d(athrho) = 1 - rho^2
        let mut scores = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let u = (y_vals[i].unwrap() - xb) / sigma;
                let v = (zg + rho * u) / denom;
                let m = inv_mills(v);
                // dl/d(xb) = u/sigma - m * rho / (sigma * denom)
                let d_xb = (u - m * rho / denom) / sigma;
                for j in 0..px {
                    scores[i][j] = d_xb * x_rows[i][j];
                }
                // dl/d(zg) = m / denom
                let d_zg = m / denom;
                for j in 0..pz {
                    scores[i][px + j] = d_zg * z_rows[i][j];
                }
                // dv/d(rho) = (u + rho * zg) / (1 - rho^2)^(3/2), times d(rho)/d(athrho) = (1 - rho^2)
                // => dv/d(athrho) = (u + rho * zg) / denom
                scores[i][px + pz] = m * (u + rho * zg) / denom;
                // du/d(lnsig) = -u => dl/d(lnsig) = -1 + u^2 - m * rho * u / denom
                scores[i][px + pz + 1] = -1.0 + u * u - m * rho * u / denom;
            } else {
                let m_neg = inv_mills(-zg);
                for j in 0..pz {
                    scores[i][px + j] = -m_neg * z_rows[i][j];
                }
            }
        }
        scores
    };

    let mut init_mle = Vec::with_capacity(d_mle);
    init_mle.extend_from_slice(&beta_ts);
    init_mle.extend_from_slice(&gamma_hat);
    init_mle.push(rho_ts.clamp(-0.95, 0.95).atanh());
    init_mle.push(sigma_ts.ln());

    let (theta_mle, current_ll, neg_h) = optimize_mle_nr(
        init_mle,
        &eval_heck_ll,
        &|th| {
            let sc = eval_heck_scores(th);
            let mut g = vec![0.0; d_mle];
            for row in &sc {
                for j in 0..d_mle {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_scores = eval_heck_scores(&theta_mle);

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for s in &obs_scores {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += s[j] * s[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cluster_scores
                    .entry(ckey)
                    .or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle {
                    sc[j] += obs_scores[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cluster_scores.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = x_term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    for zname in &z_term_names {
        full_names.push(format!("select:{zname}"));
    }
    full_names.push("select:_cons".to_string());
    full_names.push("/athrho".to_string());
    full_names.push("/lnsigma".to_string());

    let rho = theta_mle[px + pz].tanh();
    let sigma = theta_mle[px + pz + 1].exp();
    let lambda = rho * sigma;

    // Wald chi2 for outcome slopes = 0
    let k_slopes = if noconstant { px } else { px.saturating_sub(1) };
    let chi2_opt = if k_slopes > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; k_slopes];
        for j in 0..k_slopes {
            r_mat[j][j] = 1.0;
        }
        wald_stat(&theta_mle, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_selected".to_string(), Cell::Number(n_sel as f64));
    extra_e.insert("N_nonselected".to_string(), Cell::Number(n_nonsel as f64));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("sigma".to_string(), Cell::Number(sigma));
    extra_e.insert("lambda".to_string(), Cell::Number(lambda));
    extra_e.insert("method".to_string(), Cell::String("ml".to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Heckman,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta_mle,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: k_slopes,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(current_ll),
        ll_0: None,
        chi2: chi2_opt,
        r2_p: None,
        rank: d_mle,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Gamma GLM with log link (`glm y x, family(gamma) link(log)`), exact IRLS/MLE.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_glm_gamma_log(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv <= 0.0 {
            return Err("glm family(gamma): depvar must be strictly positive".to_string());
        }
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for t in &terms {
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
        if !noconstant {
            xrow.push(1.0);
        }
        x.push(xrow);
        y.push(yv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }
    let n = y.len();
    if n <= p {
        return Err("insufficient observations".to_string());
    }

    // Gamma log-link IRLS: score = sum ((y - mu)/mu) * x = 0, Fisher info = sum x x'
    // Note: score and Fisher info are independent of dispersion phi!
    let mut beta = vec![0.0; p];
    if !noconstant {
        let ybar = y.iter().sum::<f64>() / (n as f64);
        beta[p - 1] = ybar.ln();
    }
    let mut xtx = vec![vec![0.0; p]; p];
    for i in 0..n {
        for j in 0..p {
            for k in 0..p {
                xtx[j][k] += x[i][j] * x[i][k];
            }
        }
    }
    let xtx_inv = invert_matrix(&xtx)?;

    for _iter in 0..60 {
        let mut grad = vec![0.0; p];
        let mut hess = vec![vec![0.0; p]; p];
        for i in 0..n {
            let eta: f64 = x[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
            let mu = eta.clamp(-30.0, 30.0).exp();
            let ratio = y[i] / mu;
            let s = ratio - 1.0;
            for j in 0..p {
                grad[j] += s * x[i][j];
                for k in j..p {
                    hess[j][k] += ratio * x[i][j] * x[i][k];
                }
            }
        }
        for j in 0..p {
            for k in 0..j {
                hess[j][k] = hess[k][j];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        for j in 0..p {
            beta[j] += step[j];
        }
        if max_step < 1e-11 {
            break;
        }
    }

    // Pearson dispersion phi = (1 / (n - p)) * sum ((y - mu) / mu)^2
    let mut pearson = 0.0;
    let mut dev = 0.0;
    let mut resid = vec![0.0; n];
    for i in 0..n {
        let eta: f64 = x[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
        let mu = eta.clamp(-30.0, 30.0).exp();
        let r = (y[i] - mu) / mu;
        resid[i] = r;
        pearson += r * r;
        dev += 2.0 * ((y[i] - mu) / mu - (y[i] / mu).ln());
    }
    let phi = pearson / ((n - p) as f64);

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => {
            let mut v = xtx_inv.clone();
            for row in &mut v {
                for val in row.iter_mut() {
                    *val *= phi;
                }
            }
            (v, None)
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let s2 = resid[i] * resid[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += s2 * x[i][j] * x[i][k];
                    }
                }
            }
            (sandwich_matrix(&xtx_inv, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cscores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    sc[j] += resid[i] * x[i][j];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; p]; p];
            for u in cscores.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&xtx_inv, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("glm".to_string()));
    extra_e.insert("phi".to_string(), Cell::Number(phi));
    extra_e.insert("deviance".to_string(), Cell::Number(dev));

    Ok(FittedRegression {
        kind: ModelKind::Poisson, // exp(eta) link for predict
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
        df_m: if noconstant { p } else { p.saturating_sub(1) },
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
        chi2: None,
        r2_p: None,
        rank: p,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Zero-inflated Poisson regression (`[R] zip`, Lambert 1992).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_zip_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    count_names: Vec<String>,
    count_terms: Vec<DesignTerm>,
    count_nocons: bool,
    infl_names: Vec<String>,
    infl_terms: Vec<DesignTerm>,
    infl_nocons: bool,
    row_indices: &[usize],
    use_probit: bool,
    offset_col: Option<usize>,
    offset_is_log: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p1_x = count_terms.len();
    let p1 = p1_x + usize::from(!count_nocons);
    let p2_x = infl_terms.len();
    let p2 = p2_x + usize::from(!infl_nocons);
    let k_total = p1 + p2;

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_vec: Vec<f64> = Vec::new();
    let mut x1_mat: Vec<Vec<f64>> = Vec::new();
    let mut x2_mat: Vec<Vec<f64>> = Vec::new();
    let mut offsets: Vec<f64> = Vec::new();
    let mut clusters: Vec<String> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let off = if let Some(oc) = offset_col {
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
        let ckey = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            String::new()
        };
        let mut r1 = Vec::with_capacity(p1);
        let mut ok = true;
        for term in &count_terms {
            if let Some(xv) = term.eval(cells) {
                r1.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !count_nocons {
            r1.push(1.0);
        }
        let mut r2 = Vec::with_capacity(p2);
        for term in &infl_terms {
            if let Some(xv) = term.eval(cells) {
                r2.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !infl_nocons {
            r2.push(1.0);
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
        y_vec.push(yv);
        x1_mat.push(r1);
        x2_mat.push(r2);
        offsets.push(off);
        clusters.push(ckey);
    }

    let n = est_rows.len();
    if n <= k_total {
        return Err("zip: insufficient observations".to_string());
    }
    let n_zero = y_vec.iter().filter(|&&y| y == 0.0).count();
    let lg_y: Vec<f64> = y_vec.iter().map(|&y| ln_gamma(y + 1.0)).collect();

    let eval_zip_core = |params: &[f64],
                         x1: &[Vec<f64>],
                         k1: usize,
                         x2: &[Vec<f64>],
                         k2: usize|
     -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let kt = k1 + k2;
        let b1 = &params[..k1];
        let b2 = &params[k1..];
        let mut total_ll = 0.0;
        let mut grad = vec![0.0; kt];
        let mut scores = Vec::with_capacity(n);

        for i in 0..n {
            let mut eta1 = offsets[i];
            for j in 0..k1 {
                eta1 += x1[i][j] * b1[j];
            }
            eta1 = eta1.clamp(-40.0, 40.0);
            let lam = eta1.exp();

            let mut eta2 = 0.0;
            for j in 0..k2 {
                eta2 += x2[i][j] * b2[j];
            }
            eta2 = eta2.clamp(-30.0, 30.0);
            let (f_i, df_i) = if use_probit {
                let p = normal_cdf(eta2).clamp(1e-15, 1.0 - 1e-15);
                let pdf = (-0.5 * eta2 * eta2).exp() / (2.0 * std::f64::consts::PI).sqrt();
                (p, pdf)
            } else {
                let p = logistic(eta2).clamp(1e-15, 1.0 - 1e-15);
                (p, p * (1.0 - p))
            };

            let mut sc = vec![0.0; kt];
            if y_vec[i] == 0.0 {
                let e_ml = (-lam).exp();
                let p0 = (f_i + (1.0 - f_i) * e_ml).max(1e-300);
                total_ll += p0.ln();
                let d_eta1 = -(1.0 - f_i) * e_ml * lam / p0;
                let d_eta2 = (1.0 - e_ml) * df_i / p0;
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
            } else {
                total_ll += (1.0 - f_i).ln() - lam + y_vec[i] * eta1 - lg_y[i];
                let d_eta1 = y_vec[i] - lam;
                let d_eta2 = -df_i / (1.0 - f_i);
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
            }
            scores.push(sc);
        }
        (total_ll, grad, scores)
    };

    type ZipOptResult = (Vec<f64>, f64, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let optimize_zip = |init: Vec<f64>, x1: &[Vec<f64>], k1: usize, x2: &[Vec<f64>], k2: usize|
     -> ZipOptResult {
        let kt = k1 + k2;
        let mut params = init;
        let eps = 1e-5;
        let eval_neg_hess = |p: &[f64]| -> Vec<Vec<f64>> {
            let mut h = vec![vec![0.0; kt]; kt];
            for j in 0..kt {
                let mut pp = p.to_vec();
                let mut pm = p.to_vec();
                pp[j] += eps;
                pm[j] -= eps;
                let (_, gp, _) = eval_zip_core(&pp, x1, k1, x2, k2);
                let (_, gm, _) = eval_zip_core(&pm, x1, k1, x2, k2);
                for i in 0..kt {
                    h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
                }
            }
            for i in 0..kt {
                for j in (i + 1)..kt {
                    let avg = 0.5 * (h[i][j] + h[j][i]);
                    h[i][j] = avg;
                    h[j][i] = avg;
                }
            }
            h
        };

        for _ in 0..80 {
            let (cur_ll, grad, _) = eval_zip_core(&params, x1, k1, x2, k2);
            if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
                break;
            }
            let info = eval_neg_hess(&params);
            let mut lambda = 1e-8;
            let mut step = vec![0.0; kt];
            let mut solved = false;
            for _ in 0..10 {
                let mut reg_info = info.clone();
                for i in 0..kt {
                    reg_info[i][i] += lambda;
                }
                if let Ok(inv) = invert_matrix(&reg_info) {
                    let mut cand_step = vec![0.0; kt];
                    let mut dot = 0.0;
                    for i in 0..kt {
                        for j in 0..kt {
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
            }
            if !solved {
                break;
            }
            if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-10 {
                break;
            }
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..kt).map(|i| params[i] + alpha * step[i]).collect();
                let (cand_ll, _, _) = eval_zip_core(&cand, x1, k1, x2, k2);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    params = cand;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        let (ll, _, scores) = eval_zip_core(&params, x1, k1, x2, k2);
        let info = eval_neg_hess(&params);
        (params, ll, info, scores)
    };

    // Constant-only model (intercept-only count + full inflate()) per Stata [R] zip
    let mean_pos: f64 = {
        let pos: Vec<f64> = y_vec.iter().copied().filter(|&y| y > 0.0).collect();
        if pos.is_empty() {
            1.0
        } else {
            pos.iter().sum::<f64>() / (pos.len() as f64)
        }
    };
    let x1_null: Vec<Vec<f64>> = vec![vec![1.0]; n];
    let mut null_init = vec![mean_pos.ln()];
    null_init.extend(vec![0.0; p2]);
    let (null_params, ll_0, _, _) = optimize_zip(null_init, &x1_null, 1, &x2_mat, p2);

    // Full model initialized from null model
    let mut full_init = vec![0.0; k_total];
    if !count_nocons {
        full_init[p1 - 1] = null_params[0];
    }
    full_init[p1..(p1 + p2)].copy_from_slice(&null_params[1..(1 + p2)]);
    let (params, ll, final_info, obs_scores) =
        optimize_zip(full_init, &x1_mat, p1, &x2_mat, p2);

    let bread = invert_matrix(&final_info)
        .map_err(|_| "zip: singular information matrix".to_string())?;
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for sc in &obs_scores {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, sc) in obs_scores.iter().enumerate() {
                let entry = cscores
                    .entry(clusters[i].clone())
                    .or_insert_with(|| vec![0.0; k_total]);
                for a in 0..k_total {
                    entry[a] += sc[a];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for u in cscores.values() {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = Vec::with_capacity(k_total);
    for tname in &count_names {
        full_names.push(format!("{depvar_name}:{tname}"));
    }
    if !count_nocons {
        full_names.push(format!("{depvar_name}:_cons"));
    }
    for tname in &infl_names {
        full_names.push(format!("inflate:{tname}"));
    }
    if !infl_nocons {
        full_names.push("inflate:_cons".to_string());
    }

    let (chi2, chi2type) = if matches!(vce, VceMode::Ols | VceMode::Oim) && !count_nocons {
        ((2.0 * (ll - ll_0)).max(0.0), "LR")
    } else if p1_x > 0 {
        let mut vs = vec![vec![0.0; p1_x]; p1_x];
        for a in 0..p1_x {
            for b in 0..p1_x {
                vs[a][b] = vcov[a][b];
            }
        }
        let w = if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..p1_x {
                for b in 0..p1_x {
                    q += params[a] * vinv[a][b] * params[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        };
        (w, "Wald")
    } else {
        (0.0, "LR")
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("zip".to_string()));
    extra_e.insert(
        "inflate".to_string(),
        Cell::String(if use_probit { "probit" } else { "logit" }.to_string()),
    );
    extra_e.insert("N_zero".to_string(), Cell::Number(n_zero as f64));
    extra_e.insert("chi2type".to_string(), Cell::String(chi2type.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Mlogit, // uses full_names as-is (eq:var format)
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: count_terms,
        coefs: params,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: p1_x,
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
        rank: k_total,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Truncated normal linear regression (`[R] truncreg`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_truncreg_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    ll_limit: Option<f64>,
    ul_limit: Option<f64>,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_x = terms.len();
    let p_beta = p_x + usize::from(!noconstant);
    let k_total = p_beta + 1; // beta + /sigma

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_vec: Vec<f64> = Vec::new();
    let mut x_mat: Vec<Vec<f64>> = Vec::new();
    let mut clusters: Vec<String> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_bf = 0usize;

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let ckey = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            String::new()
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
        n_bf += 1;
        if let Some(lo) = ll_limit {
            if yv <= lo {
                continue;
            }
        }
        if let Some(hi) = ul_limit {
            if yv >= hi {
                continue;
            }
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
        y_vec.push(yv);
        x_mat.push(xrow);
        clusters.push(ckey);
    }

    let n = est_rows.len();
    if n <= k_total {
        return Err("truncreg: insufficient observations after truncation".to_string());
    }

    // Initialize from OLS on the truncated sample
    let mut xtx = vec![vec![0.0; p_beta]; p_beta];
    let mut xty = vec![0.0; p_beta];
    for i in 0..n {
        for a in 0..p_beta {
            xty[a] += x_mat[i][a] * y_vec[i];
            for b in a..p_beta {
                xtx[a][b] += x_mat[i][a] * x_mat[i][b];
            }
        }
    }
    for a in 0..p_beta {
        for b in 0..a {
            xtx[a][b] = xtx[b][a];
        }
    }
    let inv_xtx = invert_matrix(&xtx).map_err(|_| "truncreg: singular X'X matrix".to_string())?;
    let mut init = vec![0.0; k_total];
    for a in 0..p_beta {
        for b in 0..p_beta {
            init[a] += inv_xtx[a][b] * xty[b];
        }
    }
    let mut rss0 = 0.0;
    for i in 0..n {
        let xb: f64 = x_mat[i].iter().zip(&init[..p_beta]).map(|(x, b)| x * b).sum();
        rss0 += (y_vec[i] - xb).powi(2);
    }
    init[p_beta] = (rss0 / (n as f64)).sqrt().max(1e-3);

    let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();

    let eval_trunc = |params: &[f64]| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let beta = &params[..p_beta];
        let sigma = params[p_beta];
        if sigma <= 1e-12 {
            return (f64::NEG_INFINITY, vec![0.0; k_total], Vec::new());
        }
        let mut total_ll = 0.0;
        let mut grad = vec![0.0; k_total];
        let mut scores = Vec::with_capacity(n);

        for i in 0..n {
            let mut xb = 0.0;
            for j in 0..p_beta {
                xb += x_mat[i][j] * beta[j];
            }
            let z = (y_vec[i] - xb) / sigma;
            let (phi_u, pdf_u, zu) = match ul_limit {
                Some(hi) => {
                    let u = (hi - xb) / sigma;
                    (normal_cdf(u), (-0.5 * u * u).exp() * inv_sqrt_2pi, u)
                }
                None => (1.0, 0.0, 0.0),
            };
            let (phi_l, pdf_l, zl) = match ll_limit {
                Some(lo) => {
                    let l = (lo - xb) / sigma;
                    (normal_cdf(l), (-0.5 * l * l).exp() * inv_sqrt_2pi, l)
                }
                None => (0.0, 0.0, 0.0),
            };
            let prob = (phi_u - phi_l).max(1e-300);
            total_ll += -half_ln_2pi - sigma.ln() - 0.5 * z * z - prob.ln();

            let d_xb = (z + (pdf_u - pdf_l) / prob) / sigma;
            let d_sig = (-1.0 + z * z + (zu * pdf_u - zl * pdf_l) / prob) / sigma;
            let mut sc = vec![0.0; k_total];
            for j in 0..p_beta {
                let g = d_xb * x_mat[i][j];
                grad[j] += g;
                sc[j] = g;
            }
            grad[p_beta] += d_sig;
            sc[p_beta] = d_sig;
            scores.push(sc);
        }
        (total_ll, grad, scores)
    };

    let eval_neg_hess = |params: &[f64]| -> Vec<Vec<f64>> {
        let mut h = vec![vec![0.0; k_total]; k_total];
        for j in 0..k_total {
            let eps = 1e-5 * params[j].abs().max(1.0);
            let mut pp = params.to_vec();
            let mut pm = params.to_vec();
            pp[j] += eps;
            pm[j] -= eps;
            let (_, gp, _) = eval_trunc(&pp);
            let (_, gm, _) = eval_trunc(&pm);
            for i in 0..k_total {
                h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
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

    let mut params = init;
    for _ in 0..100 {
        let (cur_ll, grad, _) = eval_trunc(&params);
        if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
            break;
        }
        let info = eval_neg_hess(&params);
        let mut lambda = 1e-8;
        let mut step = vec![0.0; k_total];
        let mut solved = false;
        for _ in 0..12 {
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
        }
        if !solved {
            break;
        }
        let max_rel = step
            .iter()
            .zip(&params)
            .map(|(s, p)| s.abs() / p.abs().max(1.0))
            .fold(0.0_f64, f64::max);
        if max_rel < 1e-10 {
            break;
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..30 {
            let cand: Vec<f64> = (0..k_total).map(|i| params[i] + alpha * step[i]).collect();
            if cand[p_beta] > 1e-10 {
                let (cand_ll, _, _) = eval_trunc(&cand);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    params = cand;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    let (ll, _, obs_scores) = eval_trunc(&params);
    let final_info = eval_neg_hess(&params);
    let bread = invert_matrix(&final_info)
        .map_err(|_| "truncreg: singular information matrix".to_string())?;
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for sc in &obs_scores {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, sc) in obs_scores.iter().enumerate() {
                let entry = cscores
                    .entry(clusters[i].clone())
                    .or_insert_with(|| vec![0.0; k_total]);
                for a in 0..k_total {
                    entry[a] += sc[a];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for u in cscores.values() {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    full_names.push("/sigma".to_string());

    let chi2 = if p_x > 0 {
        let mut vs = vec![vec![0.0; p_x]; p_x];
        for a in 0..p_x {
            for b in 0..p_x {
                vs[a][b] = vcov[a][b];
            }
        }
        if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..p_x {
                for b in 0..p_x {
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

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("truncreg".to_string()));
    extra_e.insert("N_bf".to_string(), Cell::Number(n_bf as f64));
    extra_e.insert("sigma".to_string(), Cell::Number(params[p_beta]));
    extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Tobit, // shares (beta..., _cons, /sigma) param layout
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs: params,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: p_x,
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
        ll_0: None,
        chi2: Some(chi2),
        r2_p: None,
        rank: k_total,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Zero-inflated negative binomial (NB2) regression (`[R] zinb`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_zinb_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    count_names: Vec<String>,
    count_terms: Vec<DesignTerm>,
    count_nocons: bool,
    infl_names: Vec<String>,
    infl_terms: Vec<DesignTerm>,
    infl_nocons: bool,
    row_indices: &[usize],
    use_probit: bool,
    offset_col: Option<usize>,
    offset_is_log: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p1_x = count_terms.len();
    let p1 = p1_x + usize::from(!count_nocons);
    let p2_x = infl_terms.len();
    let p2 = p2_x + usize::from(!infl_nocons);
    let k_total = p1 + p2 + 1; // count + inflate + /lnalpha

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_vec: Vec<f64> = Vec::new();
    let mut x1_mat: Vec<Vec<f64>> = Vec::new();
    let mut x2_mat: Vec<Vec<f64>> = Vec::new();
    let mut offsets: Vec<f64> = Vec::new();
    let mut clusters: Vec<String> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        if yv < 0.0 {
            return Err(format!("depvar {depvar_name} must be nonnegative"));
        }
        let off = if let Some(oc) = offset_col {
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
        let ckey = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            String::new()
        };
        let mut r1 = Vec::with_capacity(p1);
        let mut ok = true;
        for term in &count_terms {
            if let Some(xv) = term.eval(cells) {
                r1.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !count_nocons {
            r1.push(1.0);
        }
        let mut r2 = Vec::with_capacity(p2);
        for term in &infl_terms {
            if let Some(xv) = term.eval(cells) {
                r2.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !infl_nocons {
            r2.push(1.0);
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
        y_vec.push(yv);
        x1_mat.push(r1);
        x2_mat.push(r2);
        offsets.push(off);
        clusters.push(ckey);
    }

    let n = est_rows.len();
    if n <= k_total {
        return Err("zinb: insufficient observations".to_string());
    }
    let n_zero = y_vec.iter().filter(|&&y| y == 0.0).count();
    let lg_y: Vec<f64> = y_vec.iter().map(|&y| ln_gamma(y + 1.0)).collect();

    let eval_zinb_core = |params: &[f64],
                          x1: &[Vec<f64>],
                          k1: usize,
                          x2: &[Vec<f64>],
                          k2: usize|
     -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let kt = k1 + k2 + 1;
        let b1 = &params[..k1];
        let b2 = &params[k1..(k1 + k2)];
        let lnalpha = params[k1 + k2].clamp(-20.0, 20.0);
        let theta = (-lnalpha).exp();
        let lg_theta = ln_gamma(theta);
        let dg_theta = digamma(theta);

        let mut total_ll = 0.0;
        let mut grad = vec![0.0; kt];
        let mut scores = Vec::with_capacity(n);

        for i in 0..n {
            let mut eta1 = offsets[i];
            for j in 0..k1 {
                eta1 += x1[i][j] * b1[j];
            }
            eta1 = eta1.clamp(-40.0, 40.0);
            let lam = eta1.exp();

            let mut eta2 = 0.0;
            for j in 0..k2 {
                eta2 += x2[i][j] * b2[j];
            }
            eta2 = eta2.clamp(-30.0, 30.0);
            let (f_i, df_i) = if use_probit {
                let p = normal_cdf(eta2).clamp(1e-15, 1.0 - 1e-15);
                let pdf = (-0.5 * eta2 * eta2).exp() / (2.0 * std::f64::consts::PI).sqrt();
                (p, pdf)
            } else {
                let p = logistic(eta2).clamp(1e-15, 1.0 - 1e-15);
                (p, p * (1.0 - p))
            };

            let p_nb = theta / (theta + lam);
            let mut sc = vec![0.0; kt];
            if y_vec[i] == 0.0 {
                let q0 = (theta * p_nb.ln()).exp();
                let p0 = (f_i + (1.0 - f_i) * q0).max(1e-300);
                total_ll += p0.ln();
                let d_eta1 = -(1.0 - f_i) * q0 * theta * lam / ((theta + lam) * p0);
                let d_eta2 = (1.0 - q0) * df_i / p0;
                let dq0_dtheta = q0 * (p_nb.ln() + lam / (theta + lam));
                let d_lna = -(1.0 - f_i) * theta * dq0_dtheta / p0;
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
                grad[k1 + k2] += d_lna;
                sc[k1 + k2] = d_lna;
            } else {
                let y = y_vec[i];
                total_ll += (1.0 - f_i).ln() + ln_gamma(y + theta) - lg_theta - lg_y[i]
                    + theta * p_nb.ln()
                    + y * (lam / (theta + lam)).ln();
                let d_eta1 = theta * (y - lam) / (theta + lam);
                let d_eta2 = -df_i / (1.0 - f_i);
                let d_dtheta = digamma(y + theta) - dg_theta + p_nb.ln() + (lam - y) / (theta + lam);
                let d_lna = -theta * d_dtheta;
                for j in 0..k1 {
                    let g = d_eta1 * x1[i][j];
                    grad[j] += g;
                    sc[j] = g;
                }
                for j in 0..k2 {
                    let g = d_eta2 * x2[i][j];
                    grad[k1 + j] += g;
                    sc[k1 + j] = g;
                }
                grad[k1 + k2] += d_lna;
                sc[k1 + k2] = d_lna;
            }
            scores.push(sc);
        }
        (total_ll, grad, scores)
    };

    type ZinbOptResult = (Vec<f64>, f64, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let optimize_zinb = |init: Vec<f64>, x1: &[Vec<f64>], k1: usize, x2: &[Vec<f64>], k2: usize|
     -> ZinbOptResult {
        let kt = k1 + k2 + 1;
        let mut params = init;
        let eps = 1e-5;
        let eval_neg_hess = |p: &[f64]| -> Vec<Vec<f64>> {
            let mut h = vec![vec![0.0; kt]; kt];
            for j in 0..kt {
                let mut pp = p.to_vec();
                let mut pm = p.to_vec();
                pp[j] += eps;
                pm[j] -= eps;
                let (_, gp, _) = eval_zinb_core(&pp, x1, k1, x2, k2);
                let (_, gm, _) = eval_zinb_core(&pm, x1, k1, x2, k2);
                for i in 0..kt {
                    h[i][j] = -(gp[i] - gm[i]) / (2.0 * eps);
                }
            }
            for i in 0..kt {
                for j in (i + 1)..kt {
                    let avg = 0.5 * (h[i][j] + h[j][i]);
                    h[i][j] = avg;
                    h[j][i] = avg;
                }
            }
            h
        };

        for _ in 0..100 {
            let (cur_ll, grad, _) = eval_zinb_core(&params, x1, k1, x2, k2);
            if grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max) < 1e-8 {
                break;
            }
            let info = eval_neg_hess(&params);
            let mut lambda = 1e-8;
            let mut step = vec![0.0; kt];
            let mut solved = false;
            for _ in 0..12 {
                let mut reg_info = info.clone();
                for i in 0..kt {
                    reg_info[i][i] += lambda;
                }
                if let Ok(inv) = invert_matrix(&reg_info) {
                    let mut cand_step = vec![0.0; kt];
                    let mut dot = 0.0;
                    for i in 0..kt {
                        for j in 0..kt {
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
            }
            if !solved {
                break;
            }
            if step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max) < 1e-10 {
                break;
            }
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..kt).map(|i| params[i] + alpha * step[i]).collect();
                let (cand_ll, _, _) = eval_zinb_core(&cand, x1, k1, x2, k2);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    params = cand;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        let (ll, _, scores) = eval_zinb_core(&params, x1, k1, x2, k2);
        let info = eval_neg_hess(&params);
        (params, ll, info, scores)
    };

    // Constant-only model (intercept-only count + full inflate() + /lnalpha)
    let mean_pos: f64 = {
        let pos: Vec<f64> = y_vec.iter().copied().filter(|&y| y > 0.0).collect();
        if pos.is_empty() {
            1.0
        } else {
            pos.iter().sum::<f64>() / (pos.len() as f64)
        }
    };
    let x1_null: Vec<Vec<f64>> = vec![vec![1.0]; n];
    let mut null_init = vec![mean_pos.ln()];
    null_init.extend(vec![0.0; p2]);
    null_init.push(0.0); // initial lnalpha = 0
    let (null_params, ll_0, _, _) = optimize_zinb(null_init, &x1_null, 1, &x2_mat, p2);

    let mut full_init = vec![0.0; k_total];
    if !count_nocons {
        full_init[p1 - 1] = null_params[0];
    }
    full_init[p1..(p1 + p2)].copy_from_slice(&null_params[1..(1 + p2)]);
    full_init[p1 + p2] = null_params[1 + p2];
    let (params, ll, final_info, obs_scores) =
        optimize_zinb(full_init, &x1_mat, p1, &x2_mat, p2);

    let bread = invert_matrix(&final_info)
        .map_err(|_| "zinb: singular information matrix".to_string())?;
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for sc in &obs_scores {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += sc[a] * sc[b];
                    }
                }
            }
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, sc) in obs_scores.iter().enumerate() {
                let entry = cscores
                    .entry(clusters[i].clone())
                    .or_insert_with(|| vec![0.0; k_total]);
                for a in 0..k_total {
                    entry[a] += sc[a];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; k_total]; k_total];
            for u in cscores.values() {
                for a in 0..k_total {
                    for b in 0..k_total {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = Vec::with_capacity(k_total);
    for tname in &count_names {
        full_names.push(format!("{depvar_name}:{tname}"));
    }
    if !count_nocons {
        full_names.push(format!("{depvar_name}:_cons"));
    }
    for tname in &infl_names {
        full_names.push(format!("inflate:{tname}"));
    }
    if !infl_nocons {
        full_names.push("inflate:_cons".to_string());
    }
    full_names.push("/lnalpha".to_string());

    let (chi2, chi2type) = if matches!(vce, VceMode::Ols | VceMode::Oim) && !count_nocons {
        ((2.0 * (ll - ll_0)).max(0.0), "LR")
    } else if p1_x > 0 {
        let mut vs = vec![vec![0.0; p1_x]; p1_x];
        for a in 0..p1_x {
            for b in 0..p1_x {
                vs[a][b] = vcov[a][b];
            }
        }
        let w = if let Ok(vinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..p1_x {
                for b in 0..p1_x {
                    q += params[a] * vinv[a][b] * params[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        };
        (w, "Wald")
    } else {
        (0.0, "LR")
    };

    let alpha_val = params[p1 + p2].exp();
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("zinb".to_string()));
    extra_e.insert(
        "inflate".to_string(),
        Cell::String(if use_probit { "probit" } else { "logit" }.to_string()),
    );
    extra_e.insert("N_zero".to_string(), Cell::Number(n_zero as f64));
    extra_e.insert("alpha".to_string(), Cell::Number(alpha_val));
    extra_e.insert("chi2type".to_string(), Cell::String(chi2type.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Mlogit, // uses full_names as-is (eq:var + /lnalpha format)
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: count_terms,
        coefs: params,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: p1_x,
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
        rank: k_total,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}
