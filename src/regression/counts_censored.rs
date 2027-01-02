use super::*;

type OptResult = Result<(Vec<f64>, f64, Vec<Vec<f64>>), String>;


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
    if n < p {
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
    let is_wald = noconstant || !matches!(vce, VceMode::Ols | VceMode::Oim);
    let chi2 = if is_wald {
        let slope_cols: Vec<usize> = active_cols
            .iter()
            .copied()
            .filter(|&c| noconstant || c < p - 1)
            .collect();
        let m = slope_cols.len();
        if m == 0 {
            0.0
        } else {
            let mut r_mat = vec![vec![0.0; p]; m];
            for (ri, &ci) in slope_cols.iter().enumerate() {
                r_mat[ri][ci] = 1.0;
            }
            let q = vec![0.0; m];
            wald_stat(&beta, &vcov, &r_mat, &q).unwrap_or(0.0)
        }
    } else {
        (2.0 * (current_ll - ll_0)).max(0.0)
    };
    let mut extra_e = HashMap::new();
    extra_e.insert(
        "chi2type".to_string(),
        Cell::String(if is_wald { "Wald" } else { "LR" }.to_string()),
    );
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
        extra_e,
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
    let chi2 = if !matches!(vce, VceMode::Oim | VceMode::Ols) {
        let slope_idx: Vec<usize> = active_cols
            .iter()
            .enumerate()
            .filter_map(|(ai, &orig_col)| {
                if !noconstant && orig_col == p - 1 {
                    None
                } else {
                    Some(ai)
                }
            })
            .collect();
        let df_s = slope_idx.len();
        if df_s == 0 {
            0.0
        } else {
            let mut vsub = vec![vec![0.0; df_s]; df_s];
            for (a, &ia) in slope_idx.iter().enumerate() {
                for (b, &ib) in slope_idx.iter().enumerate() {
                    vsub[a][b] = vcov_sub[ia][ib];
                }
            }
            if let Ok(vinv) = invert_matrix(&vsub) {
                let mut q = 0.0;
                for (a, &ia) in slope_idx.iter().enumerate() {
                    for (b, &ib) in slope_idx.iter().enumerate() {
                        q += theta_sub[ia] * vinv[a][b] * theta_sub[ib];
                    }
                }
                q.max(0.0)
            } else {
                0.0
            }
        }
    } else {
        (2.0 * (current_ll - ll_0)).max(0.0)
    };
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

        let k_slopes = if noconstant { px } else { px.saturating_sub(1) };
        let chi2_opt = if k_slopes > 0 {
            let mut r_mat = vec![vec![0.0; d_full]; k_slopes];
            for j in 0..k_slopes {
                r_mat[j][j] = 1.0;
            }
            wald_stat(&coefs, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
        } else {
            None
        };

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
            ll: None,
            ll_0: None,
            chi2: chi2_opt,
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
        if athrho.abs() > 25.0 || !(-15.0..=15.0).contains(&lnsig) {
            return f64::NEG_INFINITY;
        }
        let rho = athrho.tanh();
        let sigma = lnsig.exp();
        // sqrt(1 - tanh(a)^2) = 1 / cosh(a), avoiding catastrophic cancellation near |rho| = 1
        let denom = (1.0 / athrho.cosh()).max(1e-12);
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
        let denom = (1.0 / athrho.cosh()).max(1e-12);
        // d(rho)/d(athrho) = 1 - rho^2 = 1 / cosh(athrho)^2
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

    // Test of independent equations (rho = 0): LR for OIM, Wald on athrho for robust/cluster
    let (chi2_c, chi2_ct) = match &vce {
        VceMode::Ols | VceMode::Oim => {
            let x_sel: Vec<Vec<f64>> = (0..n)
                .filter(|&i| sel_flags[i])
                .map(|i| x_rows[i].clone())
                .collect();
            let (b_ols, _, _) = solve_ols_qr(x_sel.clone(), y_sel.clone());
            let rss_ols: f64 = x_sel
                .iter()
                .zip(y_sel.iter())
                .map(|(xr, &yv)| {
                    let xb: f64 = xr.iter().zip(&b_ols).map(|(a, b)| a * b).sum();
                    (yv - xb).powi(2)
                })
                .sum();
            let ll_ols = -0.5
                * (n_sel as f64)
                * (1.0 + (2.0 * std::f64::consts::PI).ln() + (rss_ols / (n_sel as f64)).max(1e-300).ln());
            let ll_probit = eval_probit_ll(&gamma_hat);
            let lr = (2.0 * (current_ll - (ll_ols + ll_probit))).max(0.0);
            (lr, "LR")
        }
        _ => {
            let athrho = theta_mle[px + pz];
            let se_ar = ses[px + pz];
            let w = if se_ar > 0.0 && se_ar.is_finite() {
                (athrho / se_ar).powi(2)
            } else {
                0.0
            };
            (w, "Wald")
        }
    };
    let p_c = chi2_sf(chi2_c, 1.0);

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
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(p_c));
    extra_e.insert("chi2_ct".to_string(), Cell::String(chi2_ct.to_string()));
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
    if n < p {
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

/// Bernoulli / grouped-binomial GLM with logit, probit, or cloglog link.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_glm_binomial(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
    kind: ModelKind,
    binom_col: Option<usize>,
    binom_name: Option<String>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut r_vals: Vec<f64> = Vec::new();
    let mut m_vals: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        let mv = if let Some(bc) = binom_col {
            match cells[bc].as_number() {
                Some(v) if v >= 0.0 => v,
                _ => continue,
            }
        } else {
            1.0
        };
        let rv = if binom_col.is_some() {
            yv
        } else if yv != 0.0 {
            1.0
        } else {
            0.0
        };
        if mv <= 0.0 || rv < 0.0 || rv > mv {
            continue;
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
        r_vals.push(rv);
        m_vals.push(mv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = r_vals.len();
    if n == 0 {
        return Err("no observations".to_string());
    }
    if n < p {
        return Err(format!("insufficient observations ({n}) for {p} parameters"));
    }

    let link_prob = |eta: f64| -> f64 {
        match kind {
            ModelKind::Logit => logistic(eta),
            ModelKind::Probit => normal_cdf(eta),
            ModelKind::Cloglog => {
                let e = eta.clamp(-30.0, 10.0).exp();
                1.0 - (-e).exp()
            }
            _ => logistic(eta),
        }
        .clamp(1e-15, 1.0 - 1e-15)
    };

    let comb_const: f64 = if binom_col.is_some() {
        r_vals
            .iter()
            .zip(m_vals.iter())
            .map(|(&r, &m)| ln_gamma_lanczos(m + 1.0) - ln_gamma_lanczos(r + 1.0) - ln_gamma_lanczos(m - r + 1.0))
            .sum()
    } else {
        0.0
    };

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = comb_const;
        for i in 0..n {
            let eta: f64 = x[i].iter().zip(b).map(|(a, c)| a * c).sum();
            let pr = link_prob(eta);
            if r_vals[i] > 0.0 {
                ll += r_vals[i] * pr.ln();
            }
            if m_vals[i] - r_vals[i] > 0.0 {
                ll += (m_vals[i] - r_vals[i]) * (1.0 - pr).ln();
            }
        }
        ll
    };

    // Identify full-rank columns (keeping _cons first)
    let col_order: Vec<usize> = if !noconstant {
        let mut ord = Vec::with_capacity(p);
        ord.push(p - 1);
        ord.extend(0..(p - 1));
        ord
    } else {
        (0..p).collect()
    };
    let x_ord: Vec<Vec<f64>> = x
        .iter()
        .map(|row| col_order.iter().map(|&c| row[c]).collect())
        .collect();
    let (_, r_coll, _) = solve_ols_qr(x_ord, vec![0.0; n]);
    let mut active: Vec<usize> = col_order
        .iter()
        .enumerate()
        .filter_map(|(pos, &orig)| if r_coll[pos][pos] != 0.0 { Some(orig) } else { None })
        .collect();
    active.sort_unstable();
    let k = active.len();
    if k == 0 {
        return Err("all predictors are collinear".to_string());
    }
    let xs: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active.iter().map(|&c| row[c]).collect())
        .collect();

    let total_r: f64 = r_vals.iter().sum();
    let total_m: f64 = m_vals.iter().sum();
    let p_bar = (total_r / total_m).clamp(1e-4, 1.0 - 1e-4);
    let mut beta_sub = vec![0.0; k];
    if !noconstant {
        if let Some(cp) = active.iter().position(|&c| c == p - 1) {
            beta_sub[cp] = match kind {
                ModelKind::Logit => (p_bar / (1.0 - p_bar)).ln(),
                ModelKind::Probit => normal_inv_cdf(p_bar),
                ModelKind::Cloglog => (-(1.0 - p_bar).ln()).ln(),
                _ => 0.0,
            };
        }
    }

    let mut cur_ll = {
        let mut b_full = vec![0.0; p];
        for (pos, &col) in active.iter().enumerate() {
            b_full[col] = beta_sub[pos];
        }
        eval_ll(&b_full)
    };
    let mut info_sub = vec![vec![0.0; k]; k];
    let mut obs_scores = vec![0.0; n];
    for _iter in 0..100 {
        let mut grad = vec![0.0; k];
        info_sub = vec![vec![0.0; k]; k];
        let mut exp_info = vec![vec![0.0; k]; k];
        for i in 0..n {
            let eta: f64 = xs[i].iter().zip(&beta_sub).map(|(a, c)| a * c).sum();
            let r = r_vals[i];
            let m = m_vals[i];
            let (s_i, w_obs, w_exp) = match kind {
                ModelKind::Logit => {
                    let pr = logistic(eta).clamp(1e-15, 1.0 - 1e-15);
                    let w = m * pr * (1.0 - pr);
                    (r - m * pr, w, w)
                }
                ModelKind::Probit => {
                    let pr = normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                    let phi = normal_pdf(eta);
                    let d1 = phi / pr;
                    let d0 = phi / (1.0 - pr);
                    let s = r * d1 - (m - r) * d0;
                    let wo = r * d1 * (d1 + eta) + (m - r) * d0 * (d0 - eta);
                    let we = m * (phi * phi) / (pr * (1.0 - pr)).max(1e-15);
                    (s, wo, we)
                }
                ModelKind::Cloglog => {
                    let e = eta.clamp(-30.0, 10.0).exp();
                    let om = (-e).exp();
                    let pr = (1.0 - om).clamp(1e-15, 1.0 - 1e-15);
                    let h = e * om / pr;
                    let s = r * h - (m - r) * e;
                    let wo = r * h * (h + e - 1.0) + (m - r) * e;
                    let we = m * e * e * om / pr;
                    (s, wo, we)
                }
                _ => unreachable!(),
            };
            obs_scores[i] = s_i;
            for j in 0..k {
                grad[j] += s_i * xs[i][j];
                for l in 0..k {
                    info_sub[j][l] += w_obs * xs[i][j] * xs[i][l];
                    exp_info[j][l] += w_exp * xs[i][j] * xs[i][l];
                }
            }
        }
        let step = solve_linear_system(&info_sub, &grad)
            .ok()
            .filter(|st| st.iter().zip(&grad).map(|(a, b)| a * b).sum::<f64>() > 0.0)
            .or_else(|| solve_linear_system(&exp_info, &grad).ok())
            .ok_or_else(|| "glm: singular information matrix".to_string())?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = 1.0;
        let mut next_b = beta_sub.clone();
        let mut next_ll = cur_ll;
        while alpha >= 1e-8 {
            for j in 0..k {
                next_b[j] = beta_sub[j] + alpha * step[j];
            }
            let mut b_full = vec![0.0; p];
            for (pos, &col) in active.iter().enumerate() {
                b_full[col] = next_b[pos];
            }
            let cand = eval_ll(&b_full);
            if cand.is_finite() && cand >= cur_ll - 1e-12 {
                next_ll = cand;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - cur_ll).abs();
        beta_sub = next_b;
        cur_ll = next_ll;
        if max_step * alpha < 1e-12 && ll_diff < 1e-13 {
            break;
        }
    }

    // Recompute exact observed information and scores at final beta
    info_sub = vec![vec![0.0; k]; k];
    let mut deviance = 0.0;
    let mut pearson = 0.0;
    for i in 0..n {
        let eta: f64 = xs[i].iter().zip(&beta_sub).map(|(a, c)| a * c).sum();
        let r = r_vals[i];
        let m = m_vals[i];
        let pr = link_prob(eta);
        let mu = m * pr;
        let (s_i, w_obs) = match kind {
            ModelKind::Logit => (r - mu, m * pr * (1.0 - pr)),
            ModelKind::Probit => {
                let phi = normal_pdf(eta);
                let d1 = phi / pr;
                let d0 = phi / (1.0 - pr);
                (r * d1 - (m - r) * d0, r * d1 * (d1 + eta) + (m - r) * d0 * (d0 - eta))
            }
            ModelKind::Cloglog => {
                let e = eta.clamp(-30.0, 10.0).exp();
                let om = (-e).exp();
                let h = e * om / pr;
                (r * h - (m - r) * e, r * h * (h + e - 1.0) + (m - r) * e)
            }
            _ => unreachable!(),
        };
        obs_scores[i] = s_i;
        for j in 0..k {
            for l in 0..k {
                info_sub[j][l] += w_obs * xs[i][j] * xs[i][l];
            }
        }
        if r > 0.0 {
            deviance += 2.0 * r * (r / mu).ln();
        }
        if m - r > 0.0 {
            deviance += 2.0 * (m - r) * ((m - r) / (m - mu)).ln();
        }
        pearson += (r - mu).powi(2) / (m * pr * (1.0 - pr)).max(1e-300);
    }

    let bread = invert_matrix(&info_sub)?;
    let (v_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; k]; k];
            for i in 0..n {
                let s2 = obs_scores[i] * obs_scores[i];
                for j in 0..k {
                    for l in 0..k {
                        meat[j][l] += s2 * xs[i][j] * xs[i][l];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let sc = cscores.entry(ckey).or_insert_with(|| vec![0.0; k]);
                for j in 0..k {
                    sc[j] += obs_scores[i] * xs[i][j];
                }
            }
            let g = cscores.len();
            let mut meat = vec![vec![0.0; k]; k];
            for u in cscores.values() {
                for j in 0..k {
                    for l in 0..k {
                        meat[j][l] += u[j] * u[l];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };

    let mut coefs = vec![0.0; p];
    let mut vcov = vec![vec![0.0; p]; p];
    for (pi, &ci) in active.iter().enumerate() {
        coefs[ci] = beta_sub[pi];
        for (pj, &cj) in active.iter().enumerate() {
            vcov[ci][cj] = v_sub[pi][pj];
        }
    }
    let ses = diag_sqrt(&vcov);
    let df_r = n.saturating_sub(k);
    let aic = (-2.0 * cur_ll + 2.0 * (k as f64)) / (n as f64);
    let bic = deviance - (df_r as f64) * (n as f64).ln();

    let fam_str = if binom_col.is_some() {
        "Binomial"
    } else {
        "Bernoulli"
    };
    let link_str = match kind {
        ModelKind::Logit => "Logit",
        ModelKind::Probit => "Probit",
        ModelKind::Cloglog => "Complementary log-log",
        _ => "Logit",
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("glm".to_string()));
    extra_e.insert("family".to_string(), Cell::String(fam_str.to_string()));
    extra_e.insert("link".to_string(), Cell::String(link_str.to_string()));
    extra_e.insert("deviance".to_string(), Cell::Number(deviance));
    extra_e.insert("pearson".to_string(), Cell::Number(pearson));
    extra_e.insert("aic".to_string(), Cell::Number(aic));
    extra_e.insert("bic".to_string(), Cell::Number(bic));
    extra_e.insert("phi".to_string(), Cell::Number(1.0));
    extra_e.insert("df".to_string(), Cell::Number(df_r as f64));
    if let Some(bn) = binom_name {
        extra_e.insert("binomial_var".to_string(), Cell::String(bn));
    }

    Ok(FittedRegression {
        kind,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: if noconstant { k } else { k.saturating_sub(1) },
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(cur_ll),
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: k,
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
    fit_truncreg_mle_with_offset(
        dataset,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        row_indices,
        noconstant,
        ll_limit,
        ul_limit,
        vce,
        None,
        false,
    )
}

/// Truncated normal linear regression with optional offset/exposure.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_truncreg_mle_with_offset(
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
    offset_col: Option<usize>,
    offset_is_log: bool,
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
    let mut off_vec: Vec<f64> = Vec::new();
    let mut x_mat: Vec<Vec<f64>> = Vec::new();
    let mut clusters: Vec<String> = Vec::new();
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_bf = 0usize;

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let ov = if let Some(ocol) = offset_col {
            let Some(v) = cells.get(ocol).and_then(Cell::as_number) else {
                continue;
            };
            if offset_is_log {
                if v <= 0.0 {
                    continue;
                }
                v.ln()
            } else {
                v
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
        off_vec.push(ov);
        x_mat.push(xrow);
        clusters.push(ckey);
    }

    let n = est_rows.len();
    if n <= k_total {
        return Err("truncreg: insufficient observations after truncation".to_string());
    }

    // Initialize from OLS on the truncated sample (accounting for offset)
    let mut xtx = vec![vec![0.0; p_beta]; p_beta];
    let mut xty = vec![0.0; p_beta];
    for i in 0..n {
        let yi = y_vec[i] - off_vec[i];
        for a in 0..p_beta {
            xty[a] += x_mat[i][a] * yi;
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
        let xb: f64 =
            off_vec[i] + x_mat[i].iter().zip(&init[..p_beta]).map(|(x, b)| x * b).sum::<f64>();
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
            let mut xb = off_vec[i];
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
        offset_col,
        offset_is_log,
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

/// Interval regression (`[R] intreg`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_intreg(
    dataset: &Dataset,
    dep1_col: usize,
    dep2_col: usize,
    dep1_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    fit_intreg_with_offset(
        dataset,
        dep1_col,
        dep2_col,
        dep1_name,
        term_names,
        terms,
        row_indices,
        noconstant,
        vce,
        None,
        false,
    )
}

/// Interval regression with optional offset/exposure.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_intreg_with_offset(
    dataset: &Dataset,
    dep1_col: usize,
    dep2_col: usize,
    dep1_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut bounds: Vec<(Option<f64>, Option<f64>)> = Vec::new();
    let mut off_vec: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    let (mut n_unc, mut n_lc, mut n_rc, mut n_int) = (0usize, 0usize, 0usize, 0usize);

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let l = cells[dep1_col].as_number();
        let u = cells[dep2_col].as_number();
        if l.is_none() && u.is_none() {
            continue;
        }
        if let (Some(lv), Some(uv)) = (l, u) {
            if lv > uv {
                return Err("intreg: depvar1 must be <= depvar2".to_string());
            }
        }
        let ov = if let Some(ocol) = offset_col {
            let Some(v) = cells.get(ocol).and_then(Cell::as_number) else {
                continue;
            };
            if offset_is_log {
                if v <= 0.0 {
                    continue;
                }
                v.ln()
            } else {
                v
            }
        } else {
            0.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xr = Vec::with_capacity(p);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(cells) {
                xr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xr.push(1.0);
        }
        match (l, u) {
            (Some(lv), Some(uv)) if (lv - uv).abs() == 0.0 => n_unc += 1,
            (None, Some(_)) => n_lc += 1,
            (Some(_), None) => n_rc += 1,
            (Some(_), Some(_)) => n_int += 1,
            _ => continue,
        }
        x_rows.push(xr);
        bounds.push((l, u));
        off_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }
    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }
    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();

    let eval_ll_generic = |xm: &[Vec<f64>], th: &[f64]| -> f64 {
        let k = xm[0].len();
        let ls = th[k];
        if !(-20.0..=20.0).contains(&ls) {
            return f64::NEG_INFINITY;
        }
        let sig = ls.exp();
        let mut ll = 0.0;
        for i in 0..n {
            let xb: f64 = off_vec[i] + xm[i].iter().zip(&th[..k]).map(|(a, b)| a * b).sum::<f64>();
            match bounds[i] {
                (Some(lv), Some(uv)) if lv == uv => {
                    let z = (lv - xb) / sig;
                    ll += -half_ln_2pi - ls - 0.5 * z * z;
                }
                (None, Some(uv)) => {
                    ll += ln_normal_cdf((uv - xb) / sig);
                }
                (Some(lv), None) => {
                    ll += ln_normal_cdf(-(lv - xb) / sig);
                }
                (Some(lv), Some(uv)) => {
                    let zl = (lv - xb) / sig;
                    let zu = (uv - xb) / sig;
                    let pint = if zl <= 0.0 {
                        normal_cdf(zu) - normal_cdf(zl)
                    } else {
                        normal_cdf(-zl) - normal_cdf(-zu)
                    }
                    .max(1e-300);
                    ll += pint.ln();
                }
                _ => {}
            }
        }
        ll
    };

    let eval_scores_generic = |xm: &[Vec<f64>], th: &[f64]| -> Vec<Vec<f64>> {
        let k = xm[0].len();
        let ls = th[k];
        let sig = ls.exp();
        let mut scores = vec![vec![0.0; k + 1]; n];
        for i in 0..n {
            let xb: f64 = off_vec[i] + xm[i].iter().zip(&th[..k]).map(|(a, b)| a * b).sum::<f64>();
            let (d_xb, d_ls) = match bounds[i] {
                (Some(lv), Some(uv)) if lv == uv => {
                    let z = (lv - xb) / sig;
                    (z / sig, z * z - 1.0)
                }
                (None, Some(uv)) => {
                    let zu = (uv - xb) / sig;
                    let m = inv_mills(zu);
                    (-m / sig, -m * zu)
                }
                (Some(lv), None) => {
                    let zl = (lv - xb) / sig;
                    let m = inv_mills(-zl);
                    (m / sig, m * zl)
                }
                (Some(lv), Some(uv)) => {
                    let zl = (lv - xb) / sig;
                    let zu = (uv - xb) / sig;
                    let pint = if zl <= 0.0 {
                        normal_cdf(zu) - normal_cdf(zl)
                    } else {
                        normal_cdf(-zl) - normal_cdf(-zu)
                    }
                    .max(1e-300);
                    let pu = normal_pdf(zu);
                    let pl = normal_pdf(zl);
                    (-(pu - pl) / (sig * pint), -(pu * zu - pl * zl) / pint)
                }
                _ => (0.0, 0.0),
            };
            for j in 0..k {
                scores[i][j] = d_xb * xm[i][j];
            }
            scores[i][k] = d_ls;
        }
        scores
    };

    // Rough starting values using midpoints (net of offset)
    let mids: Vec<f64> = bounds
        .iter()
        .enumerate()
        .map(|(i, &(l, u))| {
            let m = match (l, u) {
                (Some(a), Some(b)) => 0.5 * (a + b),
                (Some(a), None) => a,
                (None, Some(b)) => b,
                _ => 0.0,
            };
            m - off_vec[i]
        })
        .collect();
    let mean_m = mids.iter().sum::<f64>() / (n as f64);
    let sd_m = (mids.iter().map(|v| (v - mean_m).powi(2)).sum::<f64>() / (n as f64))
        .sqrt()
        .max(1e-3);

    // Constant-only model for LR test
    let ll_0_opt = if !noconstant {
        let x0 = vec![vec![1.0]; n];
        let init0 = vec![mean_m, sd_m.ln()];
        optimize_mle_nr(
            init0,
            &|th| eval_ll_generic(&x0, th),
            &|th| {
                let sc = eval_scores_generic(&x0, th);
                let mut g = vec![0.0; 2];
                for r in &sc {
                    g[0] += r[0];
                    g[1] += r[1];
                }
                g
            },
            60,
        )
        .ok()
        .map(|(_, ll0, _)| ll0)
    } else {
        None
    };

    let (b_init, _, _) = solve_ols_qr(x_rows.clone(), mids);
    let mut init = b_init;
    init.push(sd_m.ln());
    let d_full = p + 1;
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &|th| eval_ll_generic(&x_rows, th),
        &|th| {
            let sc = eval_scores_generic(&x_rows, th);
            let mut g = vec![0.0; d_full];
            for r in &sc {
                for j in 0..d_full {
                    g[j] += r[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores_generic(&x_rows, &theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_full]; d_full];
            for r in &obs_sc {
                for j in 0..d_full {
                    for k in 0..d_full {
                        meat[j][k] += r[j] * r[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_full]);
                for j in 0..d_full {
                    entry[j] += obs_sc[i][j];
                }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_full]; d_full];
            for u in cs.values() {
                for j in 0..d_full {
                    for k in 0..d_full {
                        meat[j][k] += u[j] * u[k];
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
    full_names.push("/lnsigma".to_string());

    let k_slopes = if noconstant { p } else { p.saturating_sub(1) };
    let chi2_opt = match (&vce, ll_0_opt) {
        (VceMode::Ols | VceMode::Oim, Some(ll0)) => Some((2.0 * (ll - ll0)).max(0.0)),
        _ if k_slopes > 0 => {
            let mut r_mat = vec![vec![0.0; d_full]; k_slopes];
            for j in 0..k_slopes {
                r_mat[j][j] = 1.0;
            }
            wald_stat(&theta, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
        }
        _ => None,
    };

    let sigma = theta[p].exp();
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("intreg".to_string()));
    extra_e.insert("N_unc".to_string(), Cell::Number(n_unc as f64));
    extra_e.insert("N_lc".to_string(), Cell::Number(n_lc as f64));
    extra_e.insert("N_rc".to_string(), Cell::Number(n_rc as f64));
    extra_e.insert("N_int".to_string(), Cell::Number(n_int as f64));
    extra_e.insert("sigma".to_string(), Cell::Number(sigma));

    Ok(FittedRegression {
        kind: ModelKind::Tobit,
        depvar_col: dep1_col,
        depvar_name: dep1_name,
        term_names: full_names,
        terms,
        coefs: theta,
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
        rmse: sigma,
        f_stat: None,
        ll: Some(ll),
        ll_0: ll_0_opt,
        chi2: chi2_opt,
        r2_p: None,
        rank: d_full,
        vce,
        n_clust,
        offset_col,
        offset_is_log,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Heteroskedastic linear regression (`[R] hetregress`, ML and Harvey two-step GLS).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_hetregress(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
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
    let mut y_vals: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xr = Vec::with_capacity(px);
        let mut ok = true;
        for t in &x_terms {
            if let Some(v) = t.eval(cells) {
                xr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xr.push(1.0);
        }
        let mut zr = Vec::with_capacity(pz);
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        zr.push(1.0);
        x_rows.push(xr);
        z_rows.push(zr);
        y_vals.push(yv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n <= px.max(pz) {
        return Err("insufficient observations".to_string());
    }

    let (b_ols, _, _) = solve_ols_qr(x_rows.clone(), y_vals.clone());
    let mut e_ols = vec![0.0; n];
    let mut rss_ols = 0.0;
    for i in 0..n {
        let xb: f64 = x_rows[i].iter().zip(&b_ols).map(|(a, b)| a * b).sum();
        e_ols[i] = y_vals[i] - xb;
        rss_ols += e_ols[i] * e_ols[i];
    }
    let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
    let ll_ols = -0.5 * (n as f64) * (1.0 + (2.0 * std::f64::consts::PI).ln() + (rss_ols / (n as f64)).max(1e-300).ln());

    // Harvey (1976) two-step variance equation: ln(e^2) = Z*alpha + u
    const HARVEY_BIAS: f64 = 1.270_362_845_461_478_2; // -(psi(1/2) + ln(2))
    const HARVEY_VAR: f64 = 4.934_802_200_544_679; // pi^2 / 2
    let lne2: Vec<f64> = e_ols.iter().map(|&e| (e * e).max(1e-30).ln()).collect();
    let (mut alpha_ts, _, _) = solve_ols_qr(z_rows.clone(), lne2);
    alpha_ts[pz - 1] += HARVEY_BIAS;

    let d_full = px + pz;
    let mut full_names = x_term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    for zn in &z_term_names {
        full_names.push(format!("lnsigma2:{zn}"));
    }
    full_names.push("lnsigma2:_cons".to_string());

    let k_slopes = if noconstant { px } else { px.saturating_sub(1) };
    let df_c = pz.saturating_sub(1);

    if twostep {
        let mut xtwx = vec![vec![0.0; px]; px];
        let mut xtwy = vec![0.0; px];
        let mut ztz = vec![vec![0.0; pz]; pz];
        for i in 0..n {
            let lns2: f64 = z_rows[i].iter().zip(&alpha_ts).map(|(a, b)| a * b).sum();
            let w = (-lns2.clamp(-30.0, 30.0)).exp();
            for j in 0..px {
                xtwy[j] += w * x_rows[i][j] * y_vals[i];
                for k in 0..px {
                    xtwx[j][k] += w * x_rows[i][j] * x_rows[i][k];
                }
            }
            for j in 0..pz {
                for k in 0..pz {
                    ztz[j][k] += z_rows[i][j] * z_rows[i][k];
                }
            }
        }
        let xtwx_inv = invert_matrix(&xtwx)?;
        let beta_gls = solve_linear_system(&xtwx, &xtwy)?;
        let mut rss_w = 0.0;
        for i in 0..n {
            let lns2: f64 = z_rows[i].iter().zip(&alpha_ts).map(|(a, b)| a * b).sum();
            let w = (-lns2.clamp(-30.0, 30.0)).exp();
            let xb: f64 = x_rows[i].iter().zip(&beta_gls).map(|(a, b)| a * b).sum();
            let r = y_vals[i] - xb;
            rss_w += w * r * r;
        }
        let s2_gls = rss_w / ((n.saturating_sub(px).max(1)) as f64);
        let mut v_beta = xtwx_inv;
        for row in &mut v_beta {
            for val in row.iter_mut() {
                *val *= s2_gls;
            }
        }
        let ztz_inv = invert_matrix(&ztz)?;
        let mut v_alpha = ztz_inv;
        for row in &mut v_alpha {
            for val in row.iter_mut() {
                *val *= HARVEY_VAR;
            }
        }
        let mut coefs = Vec::with_capacity(d_full);
        coefs.extend_from_slice(&beta_gls);
        coefs.extend_from_slice(&alpha_ts);
        let mut vcov = vec![vec![0.0; d_full]; d_full];
        for j in 0..px {
            for k in 0..px {
                vcov[j][k] = v_beta[j][k];
            }
        }
        for j in 0..pz {
            for k in 0..pz {
                vcov[px + j][px + k] = v_alpha[j][k];
            }
        }
        let ses = diag_sqrt(&vcov);
        let chi2_opt = if k_slopes > 0 {
            let mut r_mat = vec![vec![0.0; d_full]; k_slopes];
            for j in 0..k_slopes {
                r_mat[j][j] = 1.0;
            }
            wald_stat(&coefs, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
        } else {
            None
        };
        let chi2_c = if df_c > 0 {
            let mut r_mat = vec![vec![0.0; d_full]; df_c];
            for j in 0..df_c {
                r_mat[j][px + j] = 1.0;
            }
            wald_stat(&coefs, &vcov, &r_mat, &vec![0.0; df_c]).unwrap_or(0.0)
        } else {
            0.0
        };
        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("hetregress".to_string()));
        extra_e.insert("method".to_string(), Cell::String("twostep".to_string()));
        extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
        extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, df_c.max(1) as f64)));
        extra_e.insert("df_c".to_string(), Cell::Number(df_c as f64));
        extra_e.insert("chi2_ct".to_string(), Cell::String("Wald".to_string()));

        return Ok(FittedRegression {
            kind: ModelKind::Ols,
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
            ll: None,
            ll_0: None,
            chi2: chi2_opt,
            r2_p: None,
            rank: d_full,
            vce: VceMode::Oim,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        });
    }

    // Full MLE
    let eval_ll = |th: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let lns2: f64 = z_rows[i].iter().zip(&th[px..d_full]).map(|(a, b)| a * b).sum();
            if lns2.abs() > 40.0 {
                return f64::NEG_INFINITY;
            }
            let r = y_vals[i] - xb;
            ll += -half_ln_2pi - 0.5 * lns2 - 0.5 * r * r * (-lns2).exp();
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut sc = vec![vec![0.0; d_full]; n];
        for i in 0..n {
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let lns2: f64 = z_rows[i].iter().zip(&th[px..d_full]).map(|(a, b)| a * b).sum();
            let inv_s2 = (-lns2.clamp(-40.0, 40.0)).exp();
            let r = y_vals[i] - xb;
            let d_xb = r * inv_s2;
            let d_lns2 = 0.5 * (r * r * inv_s2 - 1.0);
            for j in 0..px {
                sc[i][j] = d_xb * x_rows[i][j];
            }
            for j in 0..pz {
                sc[i][px + j] = d_lns2 * z_rows[i][j];
            }
        }
        sc
    };
    let mut init = b_ols;
    init.extend_from_slice(&alpha_ts);
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_full];
            for r in &sc {
                for j in 0..d_full {
                    g[j] += r[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_full]; d_full];
            for r in &obs_sc {
                for j in 0..d_full {
                    for k in 0..d_full {
                        meat[j][k] += r[j] * r[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_full]);
                for j in 0..d_full {
                    entry[j] += obs_sc[i][j];
                }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_full]; d_full];
            for u in cs.values() {
                for j in 0..d_full {
                    for k in 0..d_full {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let chi2_opt = if k_slopes > 0 {
        let mut r_mat = vec![vec![0.0; d_full]; k_slopes];
        for j in 0..k_slopes {
            r_mat[j][j] = 1.0;
        }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
    } else {
        None
    };
    let (chi2_c, chi2_ct) = match &vce {
        VceMode::Ols | VceMode::Oim => ((2.0 * (ll - ll_ols)).max(0.0), "LR"),
        _ => {
            let w = if df_c > 0 {
                let mut r_mat = vec![vec![0.0; d_full]; df_c];
                for j in 0..df_c {
                    r_mat[j][px + j] = 1.0;
                }
                wald_stat(&theta, &vcov, &r_mat, &vec![0.0; df_c]).unwrap_or(0.0)
            } else {
                0.0
            };
            (w, "Wald")
        }
    };
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("hetregress".to_string()));
    extra_e.insert("method".to_string(), Cell::String("ml".to_string()));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, df_c.max(1) as f64)));
    extra_e.insert("df_c".to_string(), Cell::Number(df_c as f64));
    extra_e.insert("chi2_ct".to_string(), Cell::String(chi2_ct.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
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
        ll: Some(ll),
        ll_0: None,
        chi2: chi2_opt,
        r2_p: None,
        rank: d_full,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Standard bivariate normal CDF Phi_2(h, k, rho) via Drezner-Wesolowsky (1990) quadrature.
fn biv_normal_cdf(h: f64, k: f64, rho: f64) -> f64 {
    let r = rho.clamp(-0.999_999_9, 0.999_999_9);
    if r == 0.0 {
        return normal_cdf(h) * normal_cdf(k);
    }
    // 10-point Gauss-Legendre on [0, 1] with substitution t = sin(theta), removing 1/sqrt(1-t^2) singularity
    const X: [f64; 10] = [
        0.013_046_735_741_414_14,
        0.067_468_316_655_507_74,
        0.160_295_215_850_487_8,
        0.283_302_302_935_376_4,
        0.425_562_830_509_184_36,
        0.574_437_169_490_815_6,
        0.716_697_697_064_623_6,
        0.839_704_784_149_512_2,
        0.932_531_683_344_492_3,
        0.986_953_264_258_585_9,
    ];
    const W: [f64; 10] = [
        0.033_335_672_154_344_07,
        0.074_725_674_575_290_3,
        0.109_543_181_257_991_02,
        0.134_633_359_654_998_2,
        0.147_762_112_357_376_43,
        0.147_762_112_357_376_43,
        0.134_633_359_654_998_2,
        0.109_543_181_257_991_02,
        0.074_725_674_575_290_3,
        0.033_335_672_154_344_07,
    ];
    let hk = h * k;
    let h2_k2 = 0.5 * (h * h + k * k);
    let asr = r.asin();
    let mut sum = 0.0;
    for i in 0..10 {
        let sn = (asr * X[i]).sin();
        let omr2 = (1.0 - sn * sn).max(1e-15);
        sum += W[i] * ((sn * hk - h2_k2) / omr2).exp();
    }
    (normal_cdf(h) * normal_cdf(k) + asr * sum / (2.0 * std::f64::consts::PI)).clamp(1e-300, 1.0)
}

/// Probit model with sample selection (`[R] heckprobit`, Van de Ven & Van Praag 1981).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_heckprobit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    sel_depvar_col: usize,
    sel_depvar_name: String,
    z_term_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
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
        let Some(sv) = cells[sel_depvar_col].as_number() else {
            continue;
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut zr = Vec::with_capacity(pz);
        let mut ok = true;
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        zr.push(1.0);
        let is_sel = sv != 0.0;
        let mut xr = vec![0.0; px];
        let y_opt = if is_sel {
            let Some(yv) = cells[depvar_col].as_number() else {
                continue;
            };
            for (j, t) in x_terms.iter().enumerate() {
                if let Some(v) = t.eval(cells) {
                    xr[j] = v;
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            if !noconstant {
                xr[px - 1] = 1.0;
            }
            Some(if yv != 0.0 { 1.0 } else { 0.0 })
        } else {
            None
        };
        x_rows.push(xr);
        z_rows.push(zr);
        y_vals.push(y_opt);
        sel_flags.push(is_sel);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_sel = sel_flags.iter().filter(|&&s| s).count();
    let n_nonsel = n - n_sel;
    if n_sel <= px || n_nonsel == 0 {
        return Err("heckprobit: insufficient observations".to_string());
    }

    // Separate probits for starting values and LR test of rho = 0
    let fit_probit = |xm: &[Vec<f64>], ys: &[f64]| -> Result<(Vec<f64>, f64), String> {
        let m = ys.len();
        let k = xm[0].len();
        let pbar = (ys.iter().sum::<f64>() / (m as f64)).clamp(1e-4, 1.0 - 1e-4);
        let mut init = vec![0.0; k];
        init[k - 1] = normal_inv_cdf(pbar);
        let (b, ll, _) = optimize_mle_nr(
            init,
            &|b| {
                let mut l = 0.0;
                for i in 0..m {
                    let eta: f64 = xm[i].iter().zip(b).map(|(a, c)| a * c).sum();
                    l += if ys[i] > 0.5 { ln_normal_cdf(eta) } else { ln_normal_cdf(-eta) };
                }
                l
            },
            &|b| {
                let mut g = vec![0.0; k];
                for i in 0..m {
                    let eta: f64 = xm[i].iter().zip(b).map(|(a, c)| a * c).sum();
                    let s = if ys[i] > 0.5 { inv_mills(eta) } else { -inv_mills(-eta) };
                    for j in 0..k {
                        g[j] += s * xm[i][j];
                    }
                }
                g
            },
            60,
        )?;
        Ok((b, ll))
    };

    let sel_y: Vec<f64> = sel_flags.iter().map(|&s| if s { 1.0 } else { 0.0 }).collect();
    let (gamma0, ll_sel) = fit_probit(&z_rows, &sel_y)?;
    let x_sel: Vec<Vec<f64>> = (0..n).filter(|&i| sel_flags[i]).map(|i| x_rows[i].clone()).collect();
    let y_sel: Vec<f64> = (0..n).filter(|&i| sel_flags[i]).map(|i| y_vals[i].unwrap()).collect();
    let (beta0, ll_out) = fit_probit(&x_sel, &y_sel)?;
    let ll_indep = ll_sel + ll_out;

    let d_mle = px + pz + 1;
    let two_pi = 2.0 * std::f64::consts::PI;
    let eval_ll = |th: &[f64]| -> f64 {
        let ar = th[px + pz];
        if ar.abs() > 14.0 {
            return f64::NEG_INFINITY;
        }
        let rho = ar.tanh();
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let sgn = if y_vals[i].unwrap() > 0.5 { 1.0 } else { -1.0 };
                ll += biv_normal_cdf(sgn * xb, zg, sgn * rho).ln();
            } else {
                ll += ln_normal_cdf(-zg);
            }
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let ar = th[px + pz];
        let rho = ar.tanh();
        let omr2 = (1.0 / ar.cosh()).max(1e-12);
        let one_m_r2 = omr2 * omr2;
        let mut sc = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let sgn = if y_vals[i].unwrap() > 0.5 { 1.0 } else { -1.0 };
                let h = sgn * xb;
                let r = sgn * rho;
                let p = biv_normal_cdf(h, zg, r).max(1e-300);
                let d_h = normal_pdf(h) * normal_cdf((zg - r * h) / omr2) / p;
                let d_k = normal_pdf(zg) * normal_cdf((h - r * zg) / omr2) / p;
                let phi2 = (-0.5 * (h * h - 2.0 * r * h * zg + zg * zg) / one_m_r2).exp() / (two_pi * omr2);
                let d_xb = sgn * d_h;
                for j in 0..px {
                    sc[i][j] = d_xb * x_rows[i][j];
                }
                for j in 0..pz {
                    sc[i][px + j] = d_k * z_rows[i][j];
                }
                // d(r)/d(ar) = sgn * (1 - rho^2)
                sc[i][px + pz] = (phi2 / p) * sgn * one_m_r2;
            } else {
                let m = inv_mills(-zg);
                for j in 0..pz {
                    sc[i][px + j] = -m * z_rows[i][j];
                }
            }
        }
        sc
    };

    let mut init = Vec::with_capacity(d_mle);
    init.extend_from_slice(&beta0);
    init.extend_from_slice(&gamma0);
    init.push(0.0);
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc {
                for j in 0..d_mle {
                    g[j] += r[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for r in &obs_sc {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += r[j] * r[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle {
                    entry[j] += obs_sc[i][j];
                }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cs.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut full_names = x_term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    for zn in &z_term_names {
        full_names.push(format!("{sel_depvar_name}:{zn}"));
    }
    full_names.push(format!("{sel_depvar_name}:_cons"));
    full_names.push("/athrho".to_string());

    let k_slopes = if noconstant { px } else { px.saturating_sub(1) };
    let chi2_opt = if k_slopes > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; k_slopes];
        for j in 0..k_slopes {
            r_mat[j][j] = 1.0;
        }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
    } else {
        None
    };
    let ar = theta[px + pz];
    let rho = ar.tanh();
    let (chi2_c, chi2_ct) = match &vce {
        VceMode::Ols | VceMode::Oim => ((2.0 * (ll - ll_indep)).max(0.0), "LR"),
        _ => {
            let se_ar = ses[px + pz];
            let w = if se_ar > 0.0 && se_ar.is_finite() { (ar / se_ar).powi(2) } else { 0.0 };
            (w, "Wald")
        }
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("heckprobit".to_string()));
    extra_e.insert("N_selected".to_string(), Cell::Number(n_sel as f64));
    extra_e.insert("N_nonselected".to_string(), Cell::Number(n_nonsel as f64));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, 1.0)));
    extra_e.insert("chi2_ct".to_string(), Cell::String(chi2_ct.to_string()));
    extra_e.insert("sel_depvar".to_string(), Cell::String(sel_depvar_name));

    Ok(FittedRegression {
        kind: ModelKind::Probit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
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
        ll: Some(ll),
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

/// Heteroskedastic probit model (`[R] hetprobit`, Harvey 1976 / Alvarez & Brehm 1995).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_hetprobit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    z_term_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let px = x_terms.len() + if noconstant { 0 } else { 1 };
    let pz = z_terms.len();
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    let mut n_pos = 0usize;

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xr = Vec::with_capacity(px);
        let mut ok = true;
        for t in &x_terms {
            if let Some(v) = t.eval(cells) {
                xr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xr.push(1.0);
        }
        let mut zr = Vec::with_capacity(pz);
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let yb = if yv != 0.0 {
            n_pos += 1;
            1.0
        } else {
            0.0
        };
        x_rows.push(xr);
        z_rows.push(zr);
        y_vals.push(yb);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_zero = n - n_pos;
    if n == 0 || n_pos == 0 || n_zero == 0 {
        return Err("hetprobit: insufficient outcome variation".to_string());
    }

    // Standard probit for starting values and LR test of lnsigma = 0
    let pbar = (n_pos as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4);
    let mut init_p = vec![0.0; px];
    if !noconstant {
        init_p[px - 1] = normal_inv_cdf(pbar);
    }
    let (beta0, ll_probit, _) = optimize_mle_nr(
        init_p,
        &|b| {
            let mut l = 0.0;
            for i in 0..n {
                let eta: f64 = x_rows[i].iter().zip(b).map(|(a, c)| a * c).sum();
                l += if y_vals[i] > 0.5 { ln_normal_cdf(eta) } else { ln_normal_cdf(-eta) };
            }
            l
        },
        &|b| {
            let mut g = vec![0.0; px];
            for i in 0..n {
                let eta: f64 = x_rows[i].iter().zip(b).map(|(a, c)| a * c).sum();
                let s = if y_vals[i] > 0.5 { inv_mills(eta) } else { -inv_mills(-eta) };
                for j in 0..px {
                    g[j] += s * x_rows[i][j];
                }
            }
            g
        },
        60,
    )?;

    let d_mle = px + pz;
    let eval_ll = |th: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..d_mle]).map(|(a, b)| a * b).sum();
            if zg.abs() > 20.0 {
                return f64::NEG_INFINITY;
            }
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let eta = xb * (-zg).exp();
            ll += if y_vals[i] > 0.5 { ln_normal_cdf(eta) } else { ln_normal_cdf(-eta) };
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut sc = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..d_mle]).map(|(a, b)| a * b).sum();
            let inv_sig = (-zg.clamp(-20.0, 20.0)).exp();
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let eta = xb * inv_sig;
            let m = if y_vals[i] > 0.5 { inv_mills(eta) } else { -inv_mills(-eta) };
            let d_xb = m * inv_sig;
            let d_zg = -m * eta;
            for j in 0..px {
                sc[i][j] = d_xb * x_rows[i][j];
            }
            for j in 0..pz {
                sc[i][px + j] = d_zg * z_rows[i][j];
            }
        }
        sc
    };

    let mut init = Vec::with_capacity(d_mle);
    init.extend_from_slice(&beta0);
    init.resize(d_mle, 0.0);
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc {
                for j in 0..d_mle {
                    g[j] += r[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for r in &obs_sc {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += r[j] * r[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle {
                    entry[j] += obs_sc[i][j];
                }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cs.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut full_names = x_term_names;
    if !noconstant {
        full_names.push("_cons".to_string());
    }
    for zn in &z_term_names {
        full_names.push(format!("lnsigma:{zn}"));
    }

    let k_slopes = if noconstant { px } else { px.saturating_sub(1) };
    let chi2_opt = if k_slopes > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; k_slopes];
        for j in 0..k_slopes {
            r_mat[j][j] = 1.0;
        }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
    } else {
        None
    };
    let (chi2_c, chi2_ct) = match &vce {
        VceMode::Ols | VceMode::Oim => ((2.0 * (ll - ll_probit)).max(0.0), "LR"),
        _ => {
            let mut r_mat = vec![vec![0.0; d_mle]; pz];
            for j in 0..pz {
                r_mat[j][px + j] = 1.0;
            }
            let w = wald_stat(&theta, &vcov, &r_mat, &vec![0.0; pz]).unwrap_or(0.0);
            (w, "Wald")
        }
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("hetprobit".to_string()));
    extra_e.insert("N_zero".to_string(), Cell::Number(n_zero as f64));
    extra_e.insert("N_pos".to_string(), Cell::Number(n_pos as f64));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, pz.max(1) as f64)));
    extra_e.insert("df_c".to_string(), Cell::Number(pz as f64));
    extra_e.insert("chi2_ct".to_string(), Cell::String(chi2_ct.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Probit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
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
        ll: Some(ll),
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

/// Censored Poisson regression (`[R] cpoisson`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_cpoisson(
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
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut cens: Vec<i8> = Vec::new(); // -1 left, 0 unc, +1 right
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    let (mut n_unc, mut n_lc, mut n_rc) = (0usize, 0usize, 0usize);

    let ll_eff = ll_limit.unwrap_or(0.0);
    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if yv < 0.0 {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xr = Vec::with_capacity(p);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(cells) {
                xr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            xr.push(1.0);
        }
        let c_flag = if ll_limit.is_some() && yv <= ll_eff {
            n_lc += 1;
            -1
        } else if ul_limit.is_some_and(|u| yv >= u) {
            n_rc += 1;
            1
        } else {
            n_unc += 1;
            0
        };
        x_rows.push(xr);
        y_vals.push(yv);
        cens.push(c_flag);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let eval_ll_g = |xm: &[Vec<f64>], b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let eta: f64 = xm[i].iter().zip(b).map(|(a, c)| a * c).sum();
            if eta > 30.0 || eta < -30.0 {
                return f64::NEG_INFINITY;
            }
            let lam = eta.exp();
            match cens[i] {
                0 => {
                    let y = y_vals[i];
                    ll += y * eta - lam - ln_gamma_lanczos(y + 1.0);
                }
                1 => {
                    let u = ul_limit.unwrap_or(y_vals[i]);
                    let s = if u <= 0.0 {
                        1.0
                    } else {
                        (1.0 - chi2_sf(2.0 * lam, 2.0 * u)).max(1e-300)
                    };
                    ll += s.ln();
                }
                -1 => {
                    let l = ll_eff;
                    let f = chi2_sf(2.0 * lam, 2.0 * (l + 1.0)).max(1e-300);
                    ll += f.ln();
                }
                _ => {}
            }
        }
        ll
    };
    let eval_sc_g = |xm: &[Vec<f64>], b: &[f64]| -> Vec<Vec<f64>> {
        let k = xm[0].len();
        let mut sc = vec![vec![0.0; k]; n];
        for i in 0..n {
            let eta: f64 = xm[i].iter().zip(b).map(|(a, c)| a * c).sum();
            let lam = eta.clamp(-30.0, 30.0).exp();
            let d_eta = match cens[i] {
                0 => y_vals[i] - lam,
                1 => {
                    let u = ul_limit.unwrap_or(y_vals[i]);
                    if u <= 0.0 {
                        0.0
                    } else {
                        let s = (1.0 - chi2_sf(2.0 * lam, 2.0 * u)).max(1e-300);
                        let dpois_um1 = ((u - 1.0) * eta - lam - ln_gamma_lanczos(u)).exp();
                        lam * dpois_um1 / s
                    }
                }
                -1 => {
                    let l = ll_eff;
                    let f = chi2_sf(2.0 * lam, 2.0 * (l + 1.0)).max(1e-300);
                    let dpois_l = (l * eta - lam - ln_gamma_lanczos(l + 1.0)).exp();
                    -lam * dpois_l / f
                }
                _ => 0.0,
            };
            for j in 0..k {
                sc[i][j] = d_eta * xm[i][j];
            }
        }
        sc
    };

    let ybar = (y_vals.iter().sum::<f64>() / (n as f64)).max(0.1);
    let ll_0_opt = if !noconstant {
        let x0 = vec![vec![1.0]; n];
        optimize_mle_nr(
            vec![ybar.ln()],
            &|b| eval_ll_g(&x0, b),
            &|b| {
                let sc = eval_sc_g(&x0, b);
                vec![sc.iter().map(|r| r[0]).sum()]
            },
            60,
        )
        .ok()
        .map(|(_, ll0, _)| ll0)
    } else {
        None
    };

    let mut init = vec![0.0; p];
    if !noconstant {
        init[p - 1] = ybar.ln();
    }
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &|b| eval_ll_g(&x_rows, b),
        &|b| {
            let sc = eval_sc_g(&x_rows, b);
            let mut g = vec![0.0; p];
            for r in &sc {
                for j in 0..p {
                    g[j] += r[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_sc_g(&x_rows, &theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for r in &obs_sc {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += r[j] * r[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    entry[j] += obs_sc[i][j];
                }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; p]; p];
            for u in cs.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let k_slopes = if noconstant { p } else { p.saturating_sub(1) };
    let chi2_opt = match (&vce, ll_0_opt) {
        (VceMode::Ols | VceMode::Oim, Some(ll0)) => Some((2.0 * (ll - ll0)).max(0.0)),
        _ if k_slopes > 0 => {
            let mut r_mat = vec![vec![0.0; p]; k_slopes];
            for j in 0..k_slopes {
                r_mat[j][j] = 1.0;
            }
            wald_stat(&theta, &vcov, &r_mat, &vec![0.0; k_slopes]).ok()
        }
        _ => None,
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("cpoisson".to_string()));
    extra_e.insert("N_unc".to_string(), Cell::Number(n_unc as f64));
    extra_e.insert("N_lc".to_string(), Cell::Number(n_lc as f64));
    extra_e.insert("N_rc".to_string(), Cell::Number(n_rc as f64));
    extra_e.insert("llopt".to_string(), Cell::String(if ll_limit.is_some() { format!("{ll_eff}") } else { "0".to_string() }));
    if let Some(u) = ul_limit {
        extra_e.insert("ulopt".to_string(), Cell::String(format!("{u}")));
    }

    Ok(FittedRegression {
        kind: ModelKind::Poisson,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: theta,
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
        ll: Some(ll),
        ll_0: ll_0_opt,
        chi2: chi2_opt,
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

/// Heteroskedastic ordered probit regression (`[R] hetoprobit`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_hetoprobit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    z_term_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let px = x_terms.len();
    let pz = z_terms.len();
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else {
            continue;
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xr = Vec::with_capacity(px);
        let mut ok = true;
        for t in &x_terms {
            if let Some(v) = t.eval(cells) {
                xr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let mut zr = Vec::with_capacity(pz);
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        x_rows.push(xr);
        z_rows.push(zr);
        y_raw.push(yv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }
    let mut cats: Vec<f64> = Vec::new();
    for &yv in &y_raw {
        if !cats.iter().any(|&c| (c - yv).abs() < 1e-12) {
            cats.push(yv);
        }
    }
    cats.sort_by(|a, b| a.total_cmp(b));
    let k_cat = cats.len();
    if k_cat < 2 {
        return Err("hetoprobit requires at least 2 outcome categories".to_string());
    }
    let n_cuts = k_cat - 1;
    let y_idx: Vec<usize> = y_raw
        .iter()
        .map(|&yv| cats.iter().position(|&c| (c - yv).abs() < 1e-12).unwrap())
        .collect();

    // Empirical cutpoints for constant-only model
    let mut counts = vec![0usize; k_cat];
    for &yi in &y_idx {
        counts[yi] += 1;
    }
    let mut cum = 0usize;
    let mut init_cuts = Vec::with_capacity(n_cuts);
    for c in 0..k_cat {
        cum += counts[c];
        if c < n_cuts {
            init_cuts.push(normal_inv_cdf((cum as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4)));
        }
    }

    // Homoskedastic ordered probit for starting values and LR test of lnsigma = 0
    let d_hom = px + n_cuts;
    let eval_hom_ll = |th: &[f64]| -> f64 {
        let cuts = &th[px..d_hom];
        for c in 1..n_cuts {
            if cuts[c] <= cuts[c - 1] {
                return f64::NEG_INFINITY;
            }
        }
        let mut ll = 0.0;
        for i in 0..n {
            let eta: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let yi = y_idx[i];
            let p_hi = if yi == n_cuts { 1.0 } else { normal_cdf(cuts[yi] - eta) };
            let p_lo = if yi == 0 { 0.0 } else { normal_cdf(cuts[yi - 1] - eta) };
            ll += (p_hi - p_lo).max(1e-300).ln();
        }
        ll
    };
    let eval_hom_grad = |th: &[f64]| -> Vec<f64> {
        let cuts = &th[px..d_hom];
        let mut g = vec![0.0; d_hom];
        for i in 0..n {
            let eta: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let yi = y_idx[i];
            let (p_hi, phi_hi) = if yi == n_cuts { (1.0, 0.0) } else { let u = cuts[yi] - eta; (normal_cdf(u), normal_pdf(u)) };
            let (p_lo, phi_lo) = if yi == 0 { (0.0, 0.0) } else { let u = cuts[yi - 1] - eta; (normal_cdf(u), normal_pdf(u)) };
            let p = (p_hi - p_lo).max(1e-300);
            let d_eta = -(phi_hi - phi_lo) / p;
            for j in 0..px {
                g[j] += d_eta * x_rows[i][j];
            }
            if yi < n_cuts {
                g[px + yi] += phi_hi / p;
            }
            if yi > 0 {
                g[px + yi - 1] -= phi_lo / p;
            }
        }
        g
    };
    let mut init_hom = vec![0.0; px];
    init_hom.extend_from_slice(&init_cuts);
    let (th_hom, ll_hom, _) = optimize_mle_nr(init_hom, &eval_hom_ll, &eval_hom_grad, 60)?;

    // Heteroskedastic constant-only null model (cutpoints + het(Z), no mean covariates)
    let d_null = pz + n_cuts;
    let eval_null_ll = |th: &[f64]| -> f64 {
        let cuts = &th[pz..d_null];
        for c in 1..n_cuts {
            if cuts[c] <= cuts[c - 1] {
                return f64::NEG_INFINITY;
            }
        }
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[..pz]).map(|(a, b)| a * b).sum();
            if zg.abs() > 20.0 {
                return f64::NEG_INFINITY;
            }
            let inv_sig = (-zg).exp();
            let yi = y_idx[i];
            let p_hi = if yi == n_cuts { 1.0 } else { normal_cdf(cuts[yi] * inv_sig) };
            let p_lo = if yi == 0 { 0.0 } else { normal_cdf(cuts[yi - 1] * inv_sig) };
            ll += (p_hi - p_lo).max(1e-300).ln();
        }
        ll
    };
    let eval_null_grad = |th: &[f64]| -> Vec<f64> {
        let cuts = &th[pz..d_null];
        let mut g = vec![0.0; d_null];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[..pz]).map(|(a, b)| a * b).sum();
            let inv_sig = (-zg.clamp(-20.0, 20.0)).exp();
            let yi = y_idx[i];
            let (p_hi, phi_hi, u_hi) = if yi == n_cuts {
                (1.0, 0.0, 0.0)
            } else {
                let u = cuts[yi] * inv_sig;
                (normal_cdf(u), normal_pdf(u), u)
            };
            let (p_lo, phi_lo, u_lo) = if yi == 0 {
                (0.0, 0.0, 0.0)
            } else {
                let u = cuts[yi - 1] * inv_sig;
                (normal_cdf(u), normal_pdf(u), u)
            };
            let p = (p_hi - p_lo).max(1e-300);
            let d_zg = -(phi_hi * u_hi - phi_lo * u_lo) / p;
            for j in 0..pz {
                g[j] += d_zg * z_rows[i][j];
            }
            if yi < n_cuts {
                g[pz + yi] += phi_hi * inv_sig / p;
            }
            if yi > 0 {
                g[pz + yi - 1] -= phi_lo * inv_sig / p;
            }
        }
        g
    };
    let mut init_null = vec![0.0; pz];
    init_null.extend_from_slice(&init_cuts);
    let (_, ll_0, _) = optimize_mle_nr(init_null, &eval_null_ll, &eval_null_grad, 60)?;

    // Full heteroskedastic ordered probit: [beta (px), gamma (pz), cuts (n_cuts)]
    let d_mle = px + pz + n_cuts;
    let eval_ll = |th: &[f64]| -> f64 {
        let cuts = &th[px + pz..d_mle];
        for c in 1..n_cuts {
            if cuts[c] <= cuts[c - 1] {
                return f64::NEG_INFINITY;
            }
        }
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if zg.abs() > 20.0 {
                return f64::NEG_INFINITY;
            }
            let inv_sig = (-zg).exp();
            let eta: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let yi = y_idx[i];
            let p_hi = if yi == n_cuts { 1.0 } else { normal_cdf((cuts[yi] - eta) * inv_sig) };
            let p_lo = if yi == 0 { 0.0 } else { normal_cdf((cuts[yi - 1] - eta) * inv_sig) };
            ll += (p_hi - p_lo).max(1e-300).ln();
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let cuts = &th[px + pz..d_mle];
        let mut sc = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            let inv_sig = (-zg.clamp(-20.0, 20.0)).exp();
            let eta: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let yi = y_idx[i];
            let (p_hi, phi_hi, u_hi) = if yi == n_cuts {
                (1.0, 0.0, 0.0)
            } else {
                let u = (cuts[yi] - eta) * inv_sig;
                (normal_cdf(u), normal_pdf(u), u)
            };
            let (p_lo, phi_lo, u_lo) = if yi == 0 {
                (0.0, 0.0, 0.0)
            } else {
                let u = (cuts[yi - 1] - eta) * inv_sig;
                (normal_cdf(u), normal_pdf(u), u)
            };
            let p = (p_hi - p_lo).max(1e-300);
            let d_eta = -(phi_hi - phi_lo) * inv_sig / p;
            let d_zg = -(phi_hi * u_hi - phi_lo * u_lo) / p;
            for j in 0..px {
                sc[i][j] = d_eta * x_rows[i][j];
            }
            for j in 0..pz {
                sc[i][px + j] = d_zg * z_rows[i][j];
            }
            if yi < n_cuts {
                sc[i][px + pz + yi] = phi_hi * inv_sig / p;
            }
            if yi > 0 {
                sc[i][px + pz + yi - 1] = -phi_lo * inv_sig / p;
            }
        }
        sc
    };
    let mut init = Vec::with_capacity(d_mle);
    init.extend_from_slice(&th_hom[..px]);
    init.resize(px + pz, 0.0);
    init.extend_from_slice(&th_hom[px..d_hom]);
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc {
                for j in 0..d_mle {
                    g[j] += r[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for r in &obs_sc {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += r[j] * r[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle {
                    entry[j] += obs_sc[i][j];
                }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cs.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut full_names = x_term_names;
    for zn in &z_term_names {
        full_names.push(format!("lnsigma:{zn}"));
    }
    for c in 0..n_cuts {
        full_names.push(format!("/cut{}", c + 1));
    }

    let (chi2_opt, chi2_c, chi2_ct) = match &vce {
        VceMode::Ols | VceMode::Oim => (
            Some((2.0 * (ll - ll_0)).max(0.0)),
            (2.0 * (ll - ll_hom)).max(0.0),
            "LR",
        ),
        _ => {
            let mut r1 = vec![vec![0.0; d_mle]; px];
            for j in 0..px {
                r1[j][j] = 1.0;
            }
            let mut r2 = vec![vec![0.0; d_mle]; pz];
            for j in 0..pz {
                r2[j][px + j] = 1.0;
            }
            (
                wald_stat(&theta, &vcov, &r1, &vec![0.0; px]).ok(),
                wald_stat(&theta, &vcov, &r2, &vec![0.0; pz]).unwrap_or(0.0),
                "Wald",
            )
        }
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("hetoprobit".to_string()));
    extra_e.insert("k_cat".to_string(), Cell::Number(k_cat as f64));
    extra_e.insert("ll_c".to_string(), Cell::Number(ll_hom));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, pz.max(1) as f64)));
    extra_e.insert("df_c".to_string(), Cell::Number(pz as f64));
    extra_e.insert("chi2_ct".to_string(), Cell::String(chi2_ct.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Oprobit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: px,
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
        chi2: chi2_opt,
        r2_p: None,
        rank: d_mle,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: cats,
        base_outcome: None,
        extra_e,
    })
}

/// Ordered probit model with sample selection (`[R] heckoprobit`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_heckoprobit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_term_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    sel_depvar_col: usize,
    sel_depvar_name: String,
    z_term_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let px = x_terms.len();
    let pz = z_terms.len() + 1;
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<Option<f64>> = Vec::new();
    let mut sel_flags: Vec<bool> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(sv) = cells[sel_depvar_col].as_number() else {
            continue;
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut zr = Vec::with_capacity(pz);
        let mut ok = true;
        for t in &z_terms {
            if let Some(v) = t.eval(cells) {
                zr.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        zr.push(1.0);
        let is_sel = sv != 0.0;
        let mut xr = vec![0.0; px];
        let y_opt = if is_sel {
            let Some(yv) = cells[depvar_col].as_number() else {
                continue;
            };
            for (j, t) in x_terms.iter().enumerate() {
                if let Some(v) = t.eval(cells) {
                    xr[j] = v;
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            Some(yv)
        } else {
            None
        };
        x_rows.push(xr);
        z_rows.push(zr);
        y_raw.push(y_opt);
        sel_flags.push(is_sel);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_sel = sel_flags.iter().filter(|&&s| s).count();
    let n_nonsel = n - n_sel;
    if n_sel <= px || n_nonsel == 0 {
        return Err("heckoprobit: insufficient observations".to_string());
    }
    let mut cats: Vec<f64> = Vec::new();
    for &yo in &y_raw {
        if let Some(yv) = yo {
            if !cats.iter().any(|&c| (c - yv).abs() < 1e-12) {
                cats.push(yv);
            }
        }
    }
    cats.sort_by(|a, b| a.total_cmp(b));
    let k_cat = cats.len();
    if k_cat < 2 {
        return Err("heckoprobit requires at least 2 outcome categories".to_string());
    }
    let n_cuts = k_cat - 1;
    let y_idx: Vec<usize> = y_raw
        .iter()
        .map(|&yo| match yo {
            Some(yv) => cats.iter().position(|&c| (c - yv).abs() < 1e-12).unwrap(),
            None => 0,
        })
        .collect();

    // First-stage probit for starting values and LR test
    let p_bar = (n_sel as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4);
    let mut init_g = vec![0.0; pz];
    init_g[pz - 1] = normal_inv_cdf(p_bar);
    let (gamma0, ll_sel, _) = optimize_mle_nr(
        init_g,
        &|g| {
            let mut l = 0.0;
            for i in 0..n {
                let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
                l += if sel_flags[i] { ln_normal_cdf(zg) } else { ln_normal_cdf(-zg) };
            }
            l
        },
        &|g| {
            let mut gr = vec![0.0; pz];
            for i in 0..n {
                let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
                let s = if sel_flags[i] { inv_mills(zg) } else { -inv_mills(-zg) };
                for j in 0..pz {
                    gr[j] += s * z_rows[i][j];
                }
            }
            gr
        },
        60,
    )?;

    // Separate oprobit on selected observations
    let mut counts = vec![0usize; k_cat];
    for i in 0..n {
        if sel_flags[i] {
            counts[y_idx[i]] += 1;
        }
    }
    let mut cum = 0usize;
    let mut init_cuts = Vec::with_capacity(n_cuts);
    for c in 0..n_cuts {
        cum += counts[c];
        init_cuts.push(normal_inv_cdf((cum as f64 / n_sel as f64).clamp(1e-4, 1.0 - 1e-4)));
    }
    let d_op = px + n_cuts;
    let mut init_op = vec![0.0; px];
    init_op.extend_from_slice(&init_cuts);
    let (th_op, ll_out, _) = optimize_mle_nr(
        init_op,
        &|th| {
            let cuts = &th[px..d_op];
            for c in 1..n_cuts {
                if cuts[c] <= cuts[c - 1] {
                    return f64::NEG_INFINITY;
                }
            }
            let mut l = 0.0;
            for i in 0..n {
                if !sel_flags[i] {
                    continue;
                }
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let yi = y_idx[i];
                let phi = if yi == n_cuts { 1.0 } else { normal_cdf(cuts[yi] - xb) };
                let plo = if yi == 0 { 0.0 } else { normal_cdf(cuts[yi - 1] - xb) };
                l += (phi - plo).max(1e-300).ln();
            }
            l
        },
        &|th| {
            let cuts = &th[px..d_op];
            let mut g = vec![0.0; d_op];
            for i in 0..n {
                if !sel_flags[i] {
                    continue;
                }
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let yi = y_idx[i];
                let (p_hi, f_hi) = if yi == n_cuts { (1.0, 0.0) } else { let u = cuts[yi] - xb; (normal_cdf(u), normal_pdf(u)) };
                let (p_lo, f_lo) = if yi == 0 { (0.0, 0.0) } else { let u = cuts[yi - 1] - xb; (normal_cdf(u), normal_pdf(u)) };
                let p = (p_hi - p_lo).max(1e-300);
                let d_xb = -(f_hi - f_lo) / p;
                for j in 0..px {
                    g[j] += d_xb * x_rows[i][j];
                }
                if yi < n_cuts {
                    g[px + yi] += f_hi / p;
                }
                if yi > 0 {
                    g[px + yi - 1] -= f_lo / p;
                }
            }
            g
        },
        60,
    )?;
    let ll_indep = ll_sel + ll_out;

    // Full heckoprobit: [beta (px), gamma (pz), cuts (n_cuts), athrho]
    let d_mle = px + pz + n_cuts + 1;
    let ar_idx = px + pz + n_cuts;
    let two_pi = 2.0 * std::f64::consts::PI;
    let eval_ll = |th: &[f64]| -> f64 {
        let ar = th[ar_idx];
        if ar.abs() > 14.0 {
            return f64::NEG_INFINITY;
        }
        let cuts = &th[px + pz..ar_idx];
        for c in 1..n_cuts {
            if cuts[c] <= cuts[c - 1] {
                return f64::NEG_INFINITY;
            }
        }
        let rho = ar.tanh();
        let mut ll = 0.0;
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let yi = y_idx[i];
                let p_hi = if yi == n_cuts { normal_cdf(zg) } else { biv_normal_cdf(cuts[yi] - xb, zg, -rho) };
                let p_lo = if yi == 0 { 0.0 } else { biv_normal_cdf(cuts[yi - 1] - xb, zg, -rho) };
                ll += (p_hi - p_lo).max(1e-300).ln();
            } else {
                ll += ln_normal_cdf(-zg);
            }
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let ar = th[ar_idx];
        let rho = ar.tanh();
        let r = -rho; // corr(eps_1, eps_2) = rho => P(eps_1 <= c-xb, eps_2 >= -zg) = Phi_2(c-xb, zg, -rho)
        let cuts = &th[px + pz..ar_idx];
        let omr2 = (1.0 / ar.cosh()).max(1e-12);
        let one_m_r2 = omr2 * omr2;
        let mut sc = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..px + pz]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let yi = y_idx[i];
                let (p_hi, dh_hi, dk_hi, dr_hi) = if yi == n_cuts {
                    (normal_cdf(zg), 0.0, normal_pdf(zg), 0.0)
                } else {
                    let h = cuts[yi] - xb;
                    (
                        biv_normal_cdf(h, zg, r),
                        normal_pdf(h) * normal_cdf((zg - r * h) / omr2),
                        normal_pdf(zg) * normal_cdf((h - r * zg) / omr2),
                        (-0.5 * (h * h - 2.0 * r * h * zg + zg * zg) / one_m_r2).exp() / (two_pi * omr2),
                    )
                };
                let (p_lo, dh_lo, dk_lo, dr_lo) = if yi == 0 {
                    (0.0, 0.0, 0.0, 0.0)
                } else {
                    let h = cuts[yi - 1] - xb;
                    (
                        biv_normal_cdf(h, zg, r),
                        normal_pdf(h) * normal_cdf((zg - r * h) / omr2),
                        normal_pdf(zg) * normal_cdf((h - r * zg) / omr2),
                        (-0.5 * (h * h - 2.0 * r * h * zg + zg * zg) / one_m_r2).exp() / (two_pi * omr2),
                    )
                };
                let p = (p_hi - p_lo).max(1e-300);
                let d_xb = -(dh_hi - dh_lo) / p;
                let d_zg = (dk_hi - dk_lo) / p;
                // d(r)/d(ar) = -(1 - rho^2)
                let d_ar = -((dr_hi - dr_lo) / p) * one_m_r2;
                for j in 0..px {
                    sc[i][j] = d_xb * x_rows[i][j];
                }
                for j in 0..pz {
                    sc[i][px + j] = d_zg * z_rows[i][j];
                }
                if yi < n_cuts {
                    sc[i][px + pz + yi] = dh_hi / p;
                }
                if yi > 0 {
                    sc[i][px + pz + yi - 1] = -dh_lo / p;
                }
                sc[i][ar_idx] = d_ar;
            } else {
                let m = inv_mills(-zg);
                for j in 0..pz {
                    sc[i][px + j] = -m * z_rows[i][j];
                }
            }
        }
        sc
    };

    let mut init = Vec::with_capacity(d_mle);
    init.extend_from_slice(&th_op[..px]);
    init.extend_from_slice(&gamma0);
    init.extend_from_slice(&th_op[px..d_op]);
    init.push(0.0);
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc {
                for j in 0..d_mle {
                    g[j] += r[j];
                }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for r in &obs_sc {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += r[j] * r[k];
                    }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle {
                    entry[j] += obs_sc[i][j];
                }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cs.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut full_names = x_term_names;
    for zn in &z_term_names {
        full_names.push(format!("{sel_depvar_name}:{zn}"));
    }
    full_names.push(format!("{sel_depvar_name}:_cons"));
    for c in 0..n_cuts {
        full_names.push(format!("/cut{}", c + 1));
    }
    full_names.push("/athrho".to_string());

    let chi2_opt = if px > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; px];
        for j in 0..px {
            r_mat[j][j] = 1.0;
        }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; px]).ok()
    } else {
        None
    };
    let ar = theta[ar_idx];
    let rho = ar.tanh();
    let (chi2_c, chi2_ct) = match &vce {
        VceMode::Ols | VceMode::Oim => ((2.0 * (ll - ll_indep)).max(0.0), "LR"),
        _ => {
            let se_ar = ses[ar_idx];
            let w = if se_ar > 0.0 && se_ar.is_finite() { (ar / se_ar).powi(2) } else { 0.0 };
            (w, "Wald")
        }
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("heckoprobit".to_string()));
    extra_e.insert("N_selected".to_string(), Cell::Number(n_sel as f64));
    extra_e.insert("N_nonselected".to_string(), Cell::Number(n_nonsel as f64));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("k_cat".to_string(), Cell::Number(k_cat as f64));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, 1.0)));
    extra_e.insert("chi2_ct".to_string(), Cell::String(chi2_ct.to_string()));
    extra_e.insert("sel_depvar".to_string(), Cell::String(sel_depvar_name));

    Ok(FittedRegression {
        kind: ModelKind::Oprobit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: px,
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
        chi2: chi2_opt,
        r2_p: None,
        rank: d_mle,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: cats,
        base_outcome: None,
        extra_e,
    })
}

/// Bivariate / seemingly unrelated probit regression (`[R] biprobit`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_biprobit(
    dataset: &Dataset,
    dep1_col: usize,
    dep1_name: String,
    eq1_name: String,
    x1_names: Vec<String>,
    x1_terms: Vec<DesignTerm>,
    nc1: bool,
    dep2_col: usize,
    eq2_name: String,
    x2_names: Vec<String>,
    x2_terms: Vec<DesignTerm>,
    nc2: bool,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p1 = x1_terms.len() + if nc1 { 0 } else { 1 };
    let p2 = x2_terms.len() + if nc2 { 0 } else { 1 };
    let mut x1_rows: Vec<Vec<f64>> = Vec::new();
    let mut x2_rows: Vec<Vec<f64>> = Vec::new();
    let mut y1_v: Vec<f64> = Vec::new();
    let mut y2_v: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let (Some(y1), Some(y2)) = (cells[dep1_col].as_number(), cells[dep2_col].as_number()) else {
            continue;
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut r1 = Vec::with_capacity(p1);
        let mut ok = true;
        for t in &x1_terms {
            if let Some(v) = t.eval(cells) { r1.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        if !nc1 { r1.push(1.0); }
        let mut r2 = Vec::with_capacity(p2);
        for t in &x2_terms {
            if let Some(v) = t.eval(cells) { r2.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        if !nc2 { r2.push(1.0); }
        x1_rows.push(r1);
        x2_rows.push(r2);
        y1_v.push(if y1 != 0.0 { 1.0 } else { -1.0 });
        y2_v.push(if y2 != 0.0 { 1.0 } else { -1.0 });
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let fit_univ_probit = |x_r: &[Vec<f64>], q_v: &[f64], p: usize| -> Result<(Vec<f64>, f64), String> {
        let (b, l, _) = optimize_mle_nr(
            vec![0.0; p],
            &|th| {
                let mut s = 0.0;
                for i in 0..n {
                    let eta: f64 = x_r[i].iter().zip(th).map(|(a, b)| a * b).sum();
                    s += ln_normal_cdf(q_v[i] * eta);
                }
                s
            },
            &|th| {
                let mut g = vec![0.0; p];
                for i in 0..n {
                    let eta: f64 = x_r[i].iter().zip(th).map(|(a, b)| a * b).sum();
                    let w = q_v[i] * inv_mills(q_v[i] * eta);
                    for j in 0..p { g[j] += w * x_r[i][j]; }
                }
                g
            },
            60,
        )?;
        Ok((b, l))
    };
    let (b1_0, ll1) = fit_univ_probit(&x1_rows, &y1_v, p1)?;
    let (b2_0, ll2) = fit_univ_probit(&x2_rows, &y2_v, p2)?;
    let ll_indep = ll1 + ll2;

    let d_mle = p1 + p2 + 1;
    let ar_idx = p1 + p2;
    let two_pi = 2.0 * std::f64::consts::PI;
    let eval_ll = |th: &[f64]| -> f64 {
        let ar = th[ar_idx];
        if ar.abs() > 14.0 { return f64::NEG_INFINITY; }
        let rho = ar.tanh();
        let mut ll = 0.0;
        for i in 0..n {
            let e1: f64 = x1_rows[i].iter().zip(&th[..p1]).map(|(a, b)| a * b).sum();
            let e2: f64 = x2_rows[i].iter().zip(&th[p1..ar_idx]).map(|(a, b)| a * b).sum();
            let q1 = y1_v[i];
            let q2 = y2_v[i];
            let p = biv_normal_cdf(q1 * e1, q2 * e2, q1 * q2 * rho);
            ll += p.max(1e-300).ln();
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let ar = th[ar_idx];
        let rho = ar.tanh();
        let omr2 = (1.0 / ar.cosh()).max(1e-12);
        let one_m_r2 = omr2 * omr2;
        let mut sc = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let e1: f64 = x1_rows[i].iter().zip(&th[..p1]).map(|(a, b)| a * b).sum();
            let e2: f64 = x2_rows[i].iter().zip(&th[p1..ar_idx]).map(|(a, b)| a * b).sum();
            let q1 = y1_v[i];
            let q2 = y2_v[i];
            let w1 = q1 * e1;
            let w2 = q2 * e2;
            let r = q1 * q2 * rho;
            let p = biv_normal_cdf(w1, w2, r).max(1e-300);
            let g1 = q1 * normal_pdf(w1) * normal_cdf((w2 - r * w1) / omr2) / p;
            let g2 = q2 * normal_pdf(w2) * normal_cdf((w1 - r * w2) / omr2) / p;
            let phi2 = (-0.5 * (w1 * w1 - 2.0 * r * w1 * w2 + w2 * w2) / one_m_r2).exp() / (two_pi * omr2);
            let gar = q1 * q2 * one_m_r2 * phi2 / p;
            for j in 0..p1 { sc[i][j] = g1 * x1_rows[i][j]; }
            for j in 0..p2 { sc[i][p1 + j] = g2 * x2_rows[i][j]; }
            sc[i][ar_idx] = gar;
        }
        sc
    };
    let mut init = Vec::with_capacity(d_mle);
    init.extend_from_slice(&b1_0);
    init.extend_from_slice(&b2_0);
    init.push(0.0);
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc {
                for j in 0..d_mle { g[j] += r[j]; }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for r in &obs_sc {
                for j in 0..d_mle {
                    for k in 0..d_mle { meat[j][k] += r[j] * r[k]; }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle { entry[j] += obs_sc[i][j]; }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cs.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle { meat[j][k] += u[j] * u[k]; }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut full_names = Vec::with_capacity(d_mle);
    for nm in &x1_names { full_names.push(format!("{eq1_name}:{nm}")); }
    if !nc1 { full_names.push(format!("{eq1_name}:_cons")); }
    for nm in &x2_names { full_names.push(format!("{eq2_name}:{nm}")); }
    if !nc2 { full_names.push(format!("{eq2_name}:_cons")); }
    full_names.push("/athrho".to_string());

    let mut slope_idx: Vec<usize> = (0..x1_terms.len()).collect();
    for j in 0..x2_terms.len() { slope_idx.push(p1 + j); }
    let df_m = slope_idx.len();
    let chi2_opt = if df_m > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; df_m];
        for (ri, &ci) in slope_idx.iter().enumerate() { r_mat[ri][ci] = 1.0; }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; df_m]).ok()
    } else {
        None
    };
    let ar = theta[ar_idx];
    let rho = ar.tanh();
    let (chi2_c, chi2_ct) = match &vce {
        VceMode::Ols | VceMode::Oim => ((2.0 * (ll - ll_indep)).max(0.0), "LR"),
        _ => {
            let se_ar = ses[ar_idx];
            (if se_ar > 0.0 && se_ar.is_finite() { (ar / se_ar).powi(2) } else { 0.0 }, "Wald")
        }
    };
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("biprobit".to_string()));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("ll_c".to_string(), Cell::Number(ll_indep));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, 1.0)));
    extra_e.insert("chi2_ct".to_string(), Cell::String(chi2_ct.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Probit,
        depvar_col: dep1_col,
        depvar_name: dep1_name,
        term_names: full_names,
        terms: x1_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: nc1,
        sample_mask,
        n_obs: n,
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

/// Beta regression (`[R] betareg`, Ferrari & Cribari-Neto 2004).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_betareg(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    nc_x: bool,
    z_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    nc_z: bool,
    link: &str,
    slink: &str,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let px = x_terms.len() + if nc_x { 0 } else { 1 };
    let pz = z_terms.len() + if nc_z { 0 } else { 1 };
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else { continue; };
        if yv <= 0.0 || yv >= 1.0 { continue; }
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() { continue; }
        }
        let mut xr = Vec::with_capacity(px);
        let mut ok = true;
        for t in &x_terms {
            if let Some(v) = t.eval(cells) { xr.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        if !nc_x { xr.push(1.0); }
        let mut zr = Vec::with_capacity(pz);
        for t in &z_terms {
            if let Some(v) = t.eval(cells) { zr.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        if !nc_z { zr.push(1.0); }
        x_rows.push(xr);
        z_rows.push(zr);
        y_vals.push(yv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }
    let y_star: Vec<f64> = y_vals.iter().map(|&y| (y / (1.0 - y)).ln()).collect();
    let ln_1my: Vec<f64> = y_vals.iter().map(|&y| (1.0 - y).ln()).collect();
    let y_bar = y_vals.iter().sum::<f64>() / (n as f64);
    let y_var = y_vals.iter().map(|&y| (y - y_bar).powi(2)).sum::<f64>() / ((n.saturating_sub(1).max(1)) as f64);
    let phi0 = (y_bar * (1.0 - y_bar) / y_var.max(1e-8) - 1.0).max(1.0);

    let inv_link = |eta: f64| -> (f64, f64) {
        match link {
            "probit" => (normal_cdf(eta), normal_pdf(eta)),
            "cloglog" => {
                let ee = eta.clamp(-30.0, 30.0).exp();
                let em = (-ee).exp();
                (1.0 - em, ee * em)
            }
            "loglog" => {
                let ee = (-eta.clamp(-30.0, 30.0)).exp();
                let em = (-ee).exp();
                (em, ee * em)
            }
            _ => {
                let p = 1.0 / (1.0 + (-eta).exp());
                (p, p * (1.0 - p))
            }
        }
    };
    let inv_slink = |zeta: f64| -> Option<(f64, f64)> {
        match slink {
            "root" => {
                if zeta.abs() < 1e-8 { None } else { Some((zeta * zeta, 2.0 * zeta)) }
            }
            "identity" => {
                if zeta <= 0.0 { None } else { Some((zeta, 1.0)) }
            }
            _ => {
                if zeta.abs() > 30.0 { None } else { let e = zeta.exp(); Some((e, e)) }
            }
        }
    };

    let d_mle = px + pz;
    let eval_ll = |th: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let eta: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let zeta: f64 = z_rows[i].iter().zip(&th[px..]).map(|(a, b)| a * b).sum();
            let (mu, _) = inv_link(eta);
            let Some((phi, _)) = inv_slink(zeta) else { return f64::NEG_INFINITY; };
            if mu <= 1e-15 || mu >= 1.0 - 1e-15 || !phi.is_finite() || phi <= 0.0 {
                return f64::NEG_INFINITY;
            }
            let a = mu * phi;
            let b = (1.0 - mu) * phi;
            ll += ln_gamma_lanczos(phi) - ln_gamma_lanczos(a) - ln_gamma_lanczos(b)
                + (a - 1.0) * y_vals[i].ln()
                + (b - 1.0) * ln_1my[i];
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut sc = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let eta: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let zeta: f64 = z_rows[i].iter().zip(&th[px..]).map(|(a, b)| a * b).sum();
            let (mu, dmu) = inv_link(eta);
            let (phi, dphi) = inv_slink(zeta).unwrap_or((1.0, 0.0));
            let muc = mu.clamp(1e-15, 1.0 - 1e-15);
            let a = (muc * phi).max(1e-12);
            let b = ((1.0 - muc) * phi).max(1e-12);
            let mu_star = digamma(a) - digamma(b);
            let diff = y_star[i] - mu_star;
            let d_eta = phi * diff * dmu;
            let d_zeta = (muc * diff + ln_1my[i] - digamma(b) + digamma(phi)) * dphi;
            for j in 0..px { sc[i][j] = d_eta * x_rows[i][j]; }
            for j in 0..pz { sc[i][px + j] = d_zeta * z_rows[i][j]; }
        }
        sc
    };

    // Constant-only null model (for LR chi2)
    let mu0 = match link {
        "probit" => normal_inv_cdf(y_bar),
        "cloglog" => (-(1.0 - y_bar).ln()).ln(),
        "loglog" => -((-y_bar.ln()).ln()),
        _ => (y_bar / (1.0 - y_bar)).ln(),
    };
    let z0 = match slink {
        "root" => phi0.sqrt(),
        "identity" => phi0,
        _ => phi0.ln(),
    };
    let (_, ll_0, _) = optimize_mle_nr(
        vec![mu0, z0],
        &|th| {
            let (mu, _) = inv_link(th[0]);
            let Some((phi, _)) = inv_slink(th[1]) else { return f64::NEG_INFINITY; };
            if mu <= 1e-15 || mu >= 1.0 - 1e-15 || !phi.is_finite() || phi <= 0.0 {
                return f64::NEG_INFINITY;
            }
            let a = mu * phi;
            let b = (1.0 - mu) * phi;
            let lg = ln_gamma_lanczos(phi) - ln_gamma_lanczos(a) - ln_gamma_lanczos(b);
            let mut s = 0.0;
            for i in 0..n {
                s += lg + (a - 1.0) * y_vals[i].ln() + (b - 1.0) * ln_1my[i];
            }
            s
        },
        &|th| {
            let (mu, dmu) = inv_link(th[0]);
            let (phi, dphi) = inv_slink(th[1]).unwrap_or((1.0, 0.0));
            let muc = mu.clamp(1e-15, 1.0 - 1e-15);
            let a = (muc * phi).max(1e-12);
            let b = ((1.0 - muc) * phi).max(1e-12);
            let mu_star = digamma(a) - digamma(b);
            let mut g0 = 0.0;
            let mut g1 = 0.0;
            for i in 0..n {
                let diff = y_star[i] - mu_star;
                g0 += phi * diff * dmu;
                g1 += (muc * diff + ln_1my[i] - digamma(b) + digamma(phi)) * dphi;
            }
            vec![g0, g1]
        },
        60,
    )?;

    let mut init = vec![0.0; d_mle];
    if !nc_x { init[px - 1] = mu0; }
    if !nc_z { init[d_mle - 1] = z0; }
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc {
                for j in 0..d_mle { g[j] += r[j]; }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for r in &obs_sc {
                for j in 0..d_mle {
                    for k in 0..d_mle { meat[j][k] += r[j] * r[k]; }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle { entry[j] += obs_sc[i][j]; }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cs.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle { meat[j][k] += u[j] * u[k]; }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut full_names = x_names;
    if !nc_x { full_names.push("_cons".to_string()); }
    for zn in &z_names { full_names.push(format!("scale:{zn}")); }
    if !nc_z { full_names.push("scale:_cons".to_string()); }

    let df_m = x_terms.len() + z_terms.len();
    let chi2_opt = match &vce {
        VceMode::Ols | VceMode::Oim if df_m > 0 => Some((2.0 * (ll - ll_0)).max(0.0)),
        _ if df_m > 0 => {
            let mut idxs: Vec<usize> = (0..x_terms.len()).collect();
            for j in 0..z_terms.len() { idxs.push(px + j); }
            let mut r_mat = vec![vec![0.0; d_mle]; df_m];
            for (ri, &ci) in idxs.iter().enumerate() { r_mat[ri][ci] = 1.0; }
            wald_stat(&theta, &vcov, &r_mat, &vec![0.0; df_m]).ok()
        }
        _ => None,
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("betareg".to_string()));
    extra_e.insert("link".to_string(), Cell::String(link.to_string()));
    extra_e.insert("slink".to_string(), Cell::String(slink.to_string()));
    extra_e.insert("k".to_string(), Cell::Number(d_mle as f64));

    Ok(FittedRegression {
        kind: ModelKind::Logit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: nc_x,
        sample_mask,
        n_obs: n,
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
        ll_0: Some(ll_0),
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

/// Generalized linear models for the binomial family (`[R] binreg`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_binreg(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    binom_col: Option<usize>,
    link: &str,
    row_indices: &[usize],
    noconstant: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len() + if noconstant { 0 } else { 1 };
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut m_vals: Vec<f64> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else { continue; };
        let mv = match binom_col {
            Some(bc) => match cells[bc].as_number() { Some(v) if v > 0.0 => v, _ => continue },
            None => 1.0,
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() { continue; }
        }
        let mut xr = Vec::with_capacity(p);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(cells) { xr.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        if !noconstant { xr.push(1.0); }
        x_rows.push(xr);
        y_vals.push(yv);
        m_vals.push(mv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }
    let y_tot: f64 = y_vals.iter().sum();
    let m_tot: f64 = m_vals.iter().sum();
    let p_bar = (y_tot / m_tot).clamp(1e-4, 1.0 - 1e-4);

    let eval_link = |eta: f64| -> Option<(f64, f64)> {
        match link {
            "log" => {
                let pr = eta.exp();
                if pr > 0.0 && pr < 1.0 { Some((pr, pr)) } else { None }
            }
            "identity" => {
                if eta > 0.0 && eta < 1.0 { Some((eta, 1.0)) } else { None }
            }
            "logc" => {
                let q = eta.exp();
                let pr = 1.0 - q;
                if pr > 0.0 && pr < 1.0 { Some((pr, -q)) } else { None }
            }
            _ => {
                let pr = 1.0 / (1.0 + (-eta).exp());
                Some((pr, pr * (1.0 - pr)))
            }
        }
    };
    let mut init = vec![0.0; p];
    if !noconstant {
        init[p - 1] = match link {
            "log" => p_bar.ln(),
            "identity" => p_bar,
            "logc" => (1.0 - p_bar).ln(),
            _ => (p_bar / (1.0 - p_bar)).ln(),
        };
    }

    let lchoose_sum: f64 = y_vals.iter().zip(&m_vals)
        .map(|(&r, &m)| ln_gamma_lanczos(m + 1.0) - ln_gamma_lanczos(r + 1.0) - ln_gamma_lanczos(m - r + 1.0))
        .sum();
    let ll_sat: f64 = lchoose_sum + y_vals.iter().zip(&m_vals).map(|(&y, &m)| {
        let mut s = 0.0;
        if y > 0.0 { s += y * (y / m).ln(); }
        if m - y > 0.0 { s += (m - y) * ((m - y) / m).ln(); }
        s
    }).sum::<f64>();

    let eval_ll = |th: &[f64]| -> f64 {
        let mut ll = lchoose_sum;
        for i in 0..n {
            let eta: f64 = x_rows[i].iter().zip(th).map(|(a, b)| a * b).sum();
            let Some((pr, _)) = eval_link(eta) else { return f64::NEG_INFINITY; };
            let prc = pr.clamp(1e-15, 1.0 - 1e-15);
            let y = y_vals[i];
            let m = m_vals[i];
            if y > 0.0 { ll += y * prc.ln(); }
            if m - y > 0.0 { ll += (m - y) * (1.0 - prc).ln(); }
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut sc = vec![vec![0.0; p]; n];
        for i in 0..n {
            let eta: f64 = x_rows[i].iter().zip(th).map(|(a, b)| a * b).sum();
            let (pr, dpr) = eval_link(eta).unwrap_or((0.5, 0.25));
            let prc = pr.clamp(1e-15, 1.0 - 1e-15);
            let w = (y_vals[i] - m_vals[i] * prc) / (prc * (1.0 - prc)) * dpr;
            for j in 0..p { sc[i][j] = w * x_rows[i][j]; }
        }
        sc
    };
    let (theta, ll, _neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; p];
            for r in &sc {
                for j in 0..p { g[j] += r[j]; }
            }
            g
        },
        100,
    )?;
    // binreg defaults to vce(eim): expected Fisher information X' W X
    let mut eim = vec![vec![0.0; p]; p];
    for i in 0..n {
        let eta: f64 = x_rows[i].iter().zip(&theta).map(|(a, b)| a * b).sum();
        let (pr, dpr) = eval_link(eta).unwrap_or((0.5, 0.25));
        let prc = pr.clamp(1e-15, 1.0 - 1e-15);
        let w = m_vals[i] * dpr * dpr / (prc * (1.0 - prc));
        for j in 0..p {
            for k in 0..p {
                eim[j][k] += w * x_rows[i][j] * x_rows[i][k];
            }
        }
    }
    let bread = invert_matrix(&eim)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; p]; p];
            for r in &obs_sc {
                for j in 0..p {
                    for k in 0..p { meat[j][k] += r[j] * r[k]; }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; p]);
                for j in 0..p { entry[j] += obs_sc[i][j]; }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; p]; p];
            for u in cs.values() {
                for j in 0..p {
                    for k in 0..p { meat[j][k] += u[j] * u[k]; }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let deviance = (2.0 * (ll_sat - ll)).max(0.0);
    let mut pearson = 0.0;
    for i in 0..n {
        let eta: f64 = x_rows[i].iter().zip(&theta).map(|(a, b)| a * b).sum();
        let (pr, _) = eval_link(eta).unwrap_or((0.5, 0.25));
        let prc = pr.clamp(1e-15, 1.0 - 1e-15);
        let mu = m_vals[i] * prc;
        pearson += (y_vals[i] - mu).powi(2) / (m_vals[i] * prc * (1.0 - prc));
    }
    let df_res = n.saturating_sub(p);
    let bic = deviance - (df_res as f64) * (n as f64).ln();
    let aic = (-2.0 * ll + 2.0 * (p as f64)) / (n as f64);
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("binreg".to_string()));
    extra_e.insert("deviance".to_string(), Cell::Number(deviance));
    extra_e.insert("dispers".to_string(), Cell::Number(pearson));
    extra_e.insert("bic".to_string(), Cell::Number(bic));
    extra_e.insert("aic".to_string(), Cell::Number(aic));
    extra_e.insert("df".to_string(), Cell::Number(df_res as f64));
    extra_e.insert("link".to_string(), Cell::String(link.to_string()));

    Ok(FittedRegression {
        kind: ModelKind::Logit,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: theta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m: p.saturating_sub(if noconstant { 0 } else { 1 }),
        df_r: df_res,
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

/// Poisson regression with endogenous sample selection (`[R] heckpoisson`, Terza 1998).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_heckpoisson(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    x_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    nc_x: bool,
    sel_col: usize,
    sel_name: String,
    z_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    nc_z: bool,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    const GH_X: [f64; 25] = [
        -6.164_272_434_052_46, -5.413_636_355_280_035e+00, -4.785_320_367_352_217e+00,
        -4.218_609_444_386_558e+00, -3.690_282_876_998_355e+00, -3.188_294_924_425_103e+00,
        -2.705_320_237_173_023e+00, -2.236_420_130_267_28, -1.778_001_124_337_146e+00,
        -1.327_280_702_073_082e+00, -8.819_827_562_138_194e-01, -4.401_472_986_453_063e-01,
        0.0,
        4.401_472_986_453_081e-01, 8.819_827_562_138_22e-1, 1.327_280_702_073_086e+00,
        1.778_001_124_337_147e+00, 2.236_420_130_267_28, 2.705_320_237_173_026e+00,
        3.188_294_924_425_105e+00, 3.690_282_876_998_356e+00, 4.218_609_444_386_561e+00,
        4.785_320_367_352_224e+00, 5.413_636_355_280_032e+00, 6.164_272_434_052_451e+00,
    ];
    const GH_W: [f64; 25] = [
        2.711_923_514_038_126e-17, 1.258_814_987_746_453e-13, 6.719_638_417_706_167e-11,
        1.017_038_250_301_837e-08, 6.257_032_499_690_863e-07, 1.891_597_295_734_056e-05,
        3.150_836_387_454_776e-04, 3.115_708_720_125_567e-03, 1.924_309_896_540_824e-02,
        7.688_899_517_580_78e-2, 2.036_211_366_781_245e-01, 3.630_889_892_758_928e-01,
        4.398_687_221_694_835e-01, 3.630_889_892_758_885e-01, 2.036_211_366_781_235e-01,
        7.688_899_517_580_891e-02, 1.924_309_896_540_903e-02, 3.115_708_720_125_639e-03,
        3.150_836_387_454_828e-04, 1.891_597_295_734_053e-05, 6.257_032_499_691_184e-07,
        1.017_038_250_301_847e-08, 6.719_638_417_706_228e-11, 1.258_814_987_746_554e-13,
        2.711_923_514_038_405e-17,
    ];
    let ln_w_norm: [f64; 25] = {
        let ln_sqrt_pi = 0.5 * std::f64::consts::PI.ln();
        let mut a = [0.0; 25];
        for q in 0..25 { a[q] = GH_W[q].ln() - ln_sqrt_pi; }
        a
    };
    let sqrt2 = std::f64::consts::SQRT_2;

    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let px = x_terms.len() + if nc_x { 0 } else { 1 };
    let pz = z_terms.len() + if nc_z { 0 } else { 1 };
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut lfact_y: Vec<f64> = Vec::new();
    let mut sel_flags: Vec<bool> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(sv) = cells[sel_col].as_number() else { continue; };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() { continue; }
        }
        let mut zr = Vec::with_capacity(pz);
        let mut ok = true;
        for t in &z_terms {
            if let Some(v) = t.eval(cells) { zr.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        if !nc_z { zr.push(1.0); }
        let is_sel = sv != 0.0;
        let mut xr = vec![0.0; px];
        let yv = if is_sel {
            let Some(y) = cells[depvar_col].as_number() else { continue; };
            for (j, t) in x_terms.iter().enumerate() {
                if let Some(v) = t.eval(cells) { xr[j] = v; } else { ok = false; break; }
            }
            if !ok { continue; }
            if !nc_x { xr[px - 1] = 1.0; }
            y
        } else {
            0.0
        };
        x_rows.push(xr);
        z_rows.push(zr);
        y_vals.push(yv);
        lfact_y.push(if is_sel { ln_gamma_lanczos(yv + 1.0) } else { 0.0 });
        sel_flags.push(is_sel);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_sel = sel_flags.iter().filter(|&&s| s).count();
    let n_nonsel = n - n_sel;
    if n_sel <= px || n_nonsel == 0 {
        return Err("heckpoisson: insufficient observations".to_string());
    }

    // Starting values: probit for selection, Poisson for outcome
    let p_bar = (n_sel as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4);
    let mut init_g = vec![0.0; pz];
    if !nc_z { init_g[pz - 1] = normal_inv_cdf(p_bar); }
    let (gamma0, _, _) = optimize_mle_nr(
        init_g,
        &|g| {
            let mut l = 0.0;
            for i in 0..n {
                let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
                l += if sel_flags[i] { ln_normal_cdf(zg) } else { ln_normal_cdf(-zg) };
            }
            l
        },
        &|g| {
            let mut gr = vec![0.0; pz];
            for i in 0..n {
                let zg: f64 = z_rows[i].iter().zip(g).map(|(a, b)| a * b).sum();
                let s = if sel_flags[i] { inv_mills(zg) } else { -inv_mills(-zg) };
                for j in 0..pz { gr[j] += s * z_rows[i][j]; }
            }
            gr
        },
        50,
    )?;
    let y_bar = (y_vals.iter().enumerate().filter(|(i, _)| sel_flags[*i]).map(|(_, &y)| y).sum::<f64>() / n_sel as f64).max(1e-4);
    let mut init_b = vec![0.0; px];
    if !nc_x { init_b[px - 1] = y_bar.ln(); }
    let (beta0, _, _) = optimize_mle_nr(
        init_b,
        &|b| {
            let mut l = 0.0;
            for i in 0..n {
                if !sel_flags[i] { continue; }
                let xb: f64 = x_rows[i].iter().zip(b).map(|(a, b)| a * b).sum();
                if xb > 30.0 { return f64::NEG_INFINITY; }
                l += y_vals[i] * xb - xb.exp() - lfact_y[i];
            }
            l
        },
        &|b| {
            let mut gr = vec![0.0; px];
            for i in 0..n {
                if !sel_flags[i] { continue; }
                let xb: f64 = x_rows[i].iter().zip(b).map(|(a, b)| a * b).sum();
                let d = y_vals[i] - xb.clamp(-30.0, 30.0).exp();
                for j in 0..px { gr[j] += d * x_rows[i][j]; }
            }
            gr
        },
        50,
    )?;

    // Full model: [beta (px), gamma (pz), athrho, lnsigma]
    let d_mle = px + pz + 2;
    let ar_idx = px + pz;
    let ls_idx = ar_idx + 1;
    let eval_ll = |th: &[f64]| -> f64 {
        let ar = th[ar_idx];
        let ls = th[ls_idx];
        if ar.abs() > 10.0 || ls.abs() > 6.0 { return f64::NEG_INFINITY; }
        let rho = ar.tanh();
        let sig = ls.exp();
        let omr2 = (1.0 / ar.cosh()).max(1e-12);
        let mut ll = 0.0;
        let mut log_terms = [0.0_f64; 25];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..ar_idx]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let y = y_vals[i];
                let lf = lfact_y[i];
                let mut m = f64::NEG_INFINITY;
                for q in 0..25 {
                    let s2xq = sqrt2 * GH_X[q];
                    let eta = xb + sig * s2xq;
                    if eta > 50.0 { return f64::NEG_INFINITY; }
                    let arg = (zg + rho * s2xq) / omr2;
                    let lt = ln_w_norm[q] + y * eta - eta.exp() - lf + ln_normal_cdf(arg);
                    log_terms[q] = lt;
                    if lt > m { m = lt; }
                }
                let sum_e: f64 = log_terms.iter().map(|&lt| (lt - m).exp()).sum();
                ll += m + sum_e.ln();
            } else {
                ll += ln_normal_cdf(-zg);
            }
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let ar = th[ar_idx].clamp(-10.0, 10.0);
        let ls = th[ls_idx].clamp(-6.0, 6.0);
        let rho = ar.tanh();
        let sig = ls.exp();
        let ch = ar.cosh();
        let omr2 = (1.0 / ch).max(1e-12);
        let sh = ar.sinh();
        let mut sc = vec![vec![0.0; d_mle]; n];
        let mut log_terms = [0.0_f64; 25];
        let mut d_eta_q = [0.0_f64; 25];
        let mut d_arg_q = [0.0_f64; 25];
        for i in 0..n {
            let zg: f64 = z_rows[i].iter().zip(&th[px..ar_idx]).map(|(a, b)| a * b).sum();
            if sel_flags[i] {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let y = y_vals[i];
                let lf = lfact_y[i];
                let mut m = f64::NEG_INFINITY;
                for q in 0..25 {
                    let s2xq = sqrt2 * GH_X[q];
                    let eta = (xb + sig * s2xq).clamp(-50.0, 50.0);
                    let arg = (zg + rho * s2xq) / omr2;
                    let lt = ln_w_norm[q] + y * eta - eta.exp() - lf + ln_normal_cdf(arg);
                    log_terms[q] = lt;
                    if lt > m { m = lt; }
                    d_eta_q[q] = y - eta.exp();
                    d_arg_q[q] = inv_mills(arg);
                }
                let mut sum_e = 0.0;
                let mut d_xb = 0.0;
                let mut d_zg = 0.0;
                let mut d_ar = 0.0;
                let mut d_ls = 0.0;
                for q in 0..25 {
                    let w = (log_terms[q] - m).exp();
                    let s2xq = sqrt2 * GH_X[q];
                    // arg = zg*cosh(ar) + s2xq*sinh(ar)
                    // d(arg)/d(ar) = zg*sinh(ar) + s2xq*cosh(ar)
                    let darg_dar = zg * sh + s2xq * ch;
                    sum_e += w;
                    d_xb += w * d_eta_q[q];
                    d_zg += w * d_arg_q[q] * ch;
                    d_ar += w * d_arg_q[q] * darg_dar;
                    d_ls += w * d_eta_q[q] * sig * s2xq;
                }
                let inv_s = 1.0 / sum_e;
                d_xb *= inv_s;
                d_zg *= inv_s;
                d_ar *= inv_s;
                d_ls *= inv_s;
                for j in 0..px { sc[i][j] = d_xb * x_rows[i][j]; }
                for j in 0..pz { sc[i][px + j] = d_zg * z_rows[i][j]; }
                sc[i][ar_idx] = d_ar;
                sc[i][ls_idx] = d_ls;
            } else {
                let im = inv_mills(-zg);
                for j in 0..pz { sc[i][px + j] = -im * z_rows[i][j]; }
            }
        }
        sc
    };
    let mut init = Vec::with_capacity(d_mle);
    init.extend_from_slice(&beta0);
    init.extend_from_slice(&gamma0);
    init.push(0.0);
    init.push(-0.5);
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc {
                for j in 0..d_mle { g[j] += r[j]; }
            }
            g
        },
        80,
    )?;
    let bread = invert_matrix(&neg_h)?;
    let obs_sc = eval_scores(&theta);
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n.saturating_sub(1).max(1)) as f64);
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for r in &obs_sc {
                for j in 0..d_mle {
                    for k in 0..d_mle { meat[j][k] += r[j] * r[k]; }
                }
            }
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cs: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &ridx) in est_rows.iter().enumerate() {
                let ck = cell_key_string(&dataset.rows[ridx][ccol]);
                let entry = cs.entry(ck).or_insert_with(|| vec![0.0; d_mle]);
                for j in 0..d_mle { entry[j] += obs_sc[i][j]; }
            }
            let g = cs.len();
            let mut meat = vec![vec![0.0; d_mle]; d_mle];
            for u in cs.values() {
                for j in 0..d_mle {
                    for k in 0..d_mle { meat[j][k] += u[j] * u[k]; }
                }
            }
            let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let ses = diag_sqrt(&vcov);
    let mut full_names = Vec::with_capacity(d_mle);
    for nm in &x_names { full_names.push(format!("{depvar_name}:{nm}")); }
    if !nc_x { full_names.push(format!("{depvar_name}:_cons")); }
    for nm in &z_names { full_names.push(format!("{sel_name}:{nm}")); }
    if !nc_z { full_names.push(format!("{sel_name}:_cons")); }
    full_names.push("/athrho".to_string());
    full_names.push("/lnsigma".to_string());

    let df_m = x_terms.len();
    let chi2_opt = if df_m > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; df_m];
        for j in 0..df_m { r_mat[j][j] = 1.0; }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; df_m]).ok()
    } else {
        None
    };
    let ar = theta[ar_idx];
    let rho = ar.tanh();
    let sigma = theta[ls_idx].exp();
    let se_ar = ses[ar_idx];
    let chi2_c = if se_ar > 0.0 && se_ar.is_finite() { (ar / se_ar).powi(2) } else { 0.0 };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("heckpoisson".to_string()));
    extra_e.insert("N_selected".to_string(), Cell::Number(n_sel as f64));
    extra_e.insert("N_nonselected".to_string(), Cell::Number(n_nonsel as f64));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("sigma".to_string(), Cell::Number(sigma));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
    extra_e.insert("p_c".to_string(), Cell::Number(chi2_sf(chi2_c, 1.0)));
    extra_e.insert("n_quad".to_string(), Cell::Number(25.0));
    extra_e.insert("px".to_string(), Cell::Number(px as f64));

    Ok(FittedRegression {
        kind: ModelKind::Poisson,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: nc_x,
        sample_mask,
        n_obs: n,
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

/// Cragg hurdle regression (`[R] churdle`: linear or exponential, optional het).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_churdle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    model_type: &str,
    x_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    nc_x: bool,
    hx_names: Vec<String>,
    hx_terms: Vec<DesignTerm>,
    z_names: Vec<String>,
    z_terms: Vec<DesignTerm>,
    nc_z: bool,
    hz_names: Vec<String>,
    hz_terms: Vec<DesignTerm>,
    lower_limit: f64,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let is_exp = model_type == "exponential";
    let has_hx = !hx_terms.is_empty();
    let px = x_terms.len() + if nc_x { 0 } else { 1 };
    let pz = z_terms.len() + if nc_z { 0 } else { 1 };
    let phx = if has_hx { hx_terms.len() } else { 1 };
    let phz = hz_terms.len();

    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut hx_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut hz_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut pos_flags: Vec<bool> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else { continue; };
        let mut ok = true;
        let mut xr = Vec::with_capacity(px);
        for t in &x_terms { if let Some(v) = t.eval(cells) { xr.push(v); } else { ok = false; break; } }
        if !ok { continue; }
        if !nc_x { xr.push(1.0); }
        let mut hxr = Vec::with_capacity(phx);
        if has_hx {
            for t in &hx_terms { if let Some(v) = t.eval(cells) { hxr.push(v); } else { ok = false; break; } }
            if !ok { continue; }
        } else {
            hxr.push(1.0);
        }
        let mut zr = Vec::with_capacity(pz);
        for t in &z_terms { if let Some(v) = t.eval(cells) { zr.push(v); } else { ok = false; break; } }
        if !ok { continue; }
        if !nc_z { zr.push(1.0); }
        let mut hzr = Vec::with_capacity(phz);
        for t in &hz_terms { if let Some(v) = t.eval(cells) { hzr.push(v); } else { ok = false; break; } }
        if !ok { continue; }

        x_rows.push(xr);
        hx_rows.push(hxr);
        z_rows.push(zr);
        hz_rows.push(hzr);
        y_vals.push(yv);
        pos_flags.push(yv > lower_limit + 1e-12);
        sample_mask[row_idx] = true;
    }

    let n = y_vals.len();
    let n_pos = pos_flags.iter().filter(|&&p| p).count();
    if n_pos <= px || n_pos == n {
        return Err("churdle: insufficient observations".to_string());
    }

    // 1. Fit selection equation (probit or hetprobit) for P(y > ll)
    let p_bar = (n_pos as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4);
    let d_sel = pz + phz;
    let mut init_s = vec![0.0; d_sel];
    if !nc_z { init_s[pz - 1] = normal_inv_cdf(p_bar); }
    let (th_sel, ll_sel, neg_hs) = optimize_mle_nr(
        init_s,
        &|th| {
            let mut l = 0.0;
            for i in 0..n {
                let zg: f64 = z_rows[i].iter().zip(&th[..pz]).map(|(a, b)| a * b).sum();
                let hd: f64 = hz_rows[i].iter().zip(&th[pz..]).map(|(a, b)| a * b).sum();
                if hd.abs() > 15.0 { return f64::NEG_INFINITY; }
                let idx = zg * (-hd).exp();
                l += if pos_flags[i] { ln_normal_cdf(idx) } else { ln_normal_cdf(-idx) };
            }
            l
        },
        &|th| {
            let mut g = vec![0.0; d_sel];
            for i in 0..n {
                let zg: f64 = z_rows[i].iter().zip(&th[..pz]).map(|(a, b)| a * b).sum();
                let hd: f64 = hz_rows[i].iter().zip(&th[pz..]).map(|(a, b)| a * b).sum();
                let inv_s = (-hd.clamp(-15.0, 15.0)).exp();
                let idx = zg * inv_s;
                let s = if pos_flags[i] { inv_mills(idx) } else { -inv_mills(-idx) };
                for j in 0..pz { g[j] += s * inv_s * z_rows[i][j]; }
                for j in 0..phz { g[pz + j] += -s * idx * hz_rows[i][j]; }
            }
            g
        },
        60,
    )?;
    let v_sel = invert_matrix(&neg_hs)?;

    // 2. Fit outcome equation (truncated normal for linear; lognormal for exponential)
    let d_out = px + phx;
    let y_pos_tr: Vec<(usize, f64)> = y_vals.iter().enumerate()
        .filter(|(i, _)| pos_flags[*i])
        .map(|(i, &y)| (i, if is_exp { y.ln() } else { y }))
        .collect();
    let y_mean = y_pos_tr.iter().map(|(_, v)| *v).sum::<f64>() / (n_pos as f64);
    let y_sd = (y_pos_tr.iter().map(|(_, v)| (v - y_mean).powi(2)).sum::<f64>() / (n_pos as f64)).sqrt().max(0.1);
    let ln_y_sum: f64 = if is_exp { y_pos_tr.iter().map(|(_, ly)| *ly).sum() } else { 0.0 };
    let ln_2pi_half = 0.5 * (2.0 * std::f64::consts::PI).ln();
    let mut init_o = vec![0.0; d_out];
    if !nc_x { init_o[px - 1] = y_mean; }
    if !has_hx { init_o[px] = y_sd.ln(); }

    let (th_out, ll_out, neg_ho) = optimize_mle_nr(
        init_o,
        &|th| {
            let mut l = -ln_y_sum;
            for &(i, yv) in &y_pos_tr {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let ls: f64 = hx_rows[i].iter().zip(&th[px..]).map(|(a, b)| a * b).sum();
                if ls.abs() > 15.0 { return f64::NEG_INFINITY; }
                let sig = ls.exp();
                let z = (yv - xb) / sig;
                l += -ln_2pi_half - ls - 0.5 * z * z;
                if !is_exp {
                    let a = (xb - lower_limit) / sig;
                    l -= ln_normal_cdf(a);
                }
            }
            l
        },
        &|th| {
            let mut g = vec![0.0; d_out];
            for &(i, yv) in &y_pos_tr {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let ls: f64 = hx_rows[i].iter().zip(&th[px..]).map(|(a, b)| a * b).sum();
                let sig = ls.clamp(-15.0, 15.0).exp();
                let z = (yv - xb) / sig;
                let mut d_xb = z / sig;
                let mut d_ls = z * z - 1.0;
                if !is_exp {
                    let a = (xb - lower_limit) / sig;
                    let im = inv_mills(a);
                    d_xb -= im / sig;
                    d_ls += im * a;
                }
                for j in 0..px { g[j] += d_xb * x_rows[i][j]; }
                for j in 0..phx { g[px + j] += d_ls * hx_rows[i][j]; }
            }
            g
        },
        80,
    )?;
    let v_out = invert_matrix(&neg_ho)?;

    // Null outcome model (constant-only, homoskedastic) for LR chi2
    let (_, ll_out0, _) = optimize_mle_nr(
        vec![y_mean, y_sd.ln()],
        &|th| {
            let mu = th[0];
            let ls = th[1];
            if ls.abs() > 15.0 { return f64::NEG_INFINITY; }
            let sig = ls.exp();
            let mut l = -ln_y_sum;
            let a = (mu - lower_limit) / sig;
            let trunc = if is_exp { 0.0 } else { ln_normal_cdf(a) };
            for &(_, yv) in &y_pos_tr {
                let z = (yv - mu) / sig;
                l += -ln_2pi_half - ls - 0.5 * z * z - trunc;
            }
            l
        },
        &|th| {
            let mu = th[0];
            let ls = th[1].clamp(-15.0, 15.0);
            let sig = ls.exp();
            let a = (mu - lower_limit) / sig;
            let im = if is_exp { 0.0 } else { inv_mills(a) };
            let mut g0 = 0.0;
            let mut g1 = 0.0;
            for &(_, yv) in &y_pos_tr {
                let z = (yv - mu) / sig;
                g0 += z / sig - im / sig;
                g1 += z * z - 1.0 + im * a;
            }
            vec![g0, g1]
        },
        60,
    )?;
    let ll_sel0 = (n_pos as f64) * p_bar.ln() + ((n - n_pos) as f64) * (1.0 - p_bar).ln();
    let (ll, ll_0) = if is_exp {
        (ll_out, ll_out0 + ll_sel0 - ll_sel) // keep full LR difference consistent
    } else {
        (ll_sel + ll_out, ll_sel0 + ll_out0)
    };
    let ll_lr = (2.0 * ((ll_sel + ll_out) - (ll_sel0 + ll_out0))).max(0.0);
    let r2_p = if is_exp {
        1.0 - ll / ll_0
    } else {
        1.0 - ((ll_sel + ll_out) / (ll_sel0 + ll_out0))
    };

    // Combine block-diagonal parameters: [beta (px), gamma (pz), lnsigma (phx), lnsigma_ll (phz)]
    let d_mle = px + pz + phx + phz;
    let mut theta = Vec::with_capacity(d_mle);
    theta.extend_from_slice(&th_out[..px]);
    theta.extend_from_slice(&th_sel[..pz]);
    theta.extend_from_slice(&th_out[px..]);
    theta.extend_from_slice(&th_sel[pz..]);

    let mut vcov = vec![vec![0.0; d_mle]; d_mle];
    let out_map = |k: usize| if k < px { k } else { px + pz + (k - px) };
    let sel_map = |k: usize| if k < pz { px + k } else { px + pz + phx + (k - pz) };
    for i in 0..d_out {
        for j in 0..d_out { vcov[out_map(i)][out_map(j)] = v_out[i][j]; }
    }
    for i in 0..d_sel {
        for j in 0..d_sel { vcov[sel_map(i)][sel_map(j)] = v_sel[i][j]; }
    }
    let ses = diag_sqrt(&vcov);

    let mut full_names = Vec::with_capacity(d_mle);
    for nm in &x_names { full_names.push(format!("{depvar_name}:{nm}")); }
    if !nc_x { full_names.push(format!("{depvar_name}:_cons")); }
    for nm in &z_names { full_names.push(format!("selection_ll:{nm}")); }
    if !nc_z { full_names.push("selection_ll:_cons".to_string()); }
    if has_hx {
        for nm in &hx_names { full_names.push(format!("lnsigma:{nm}")); }
    } else {
        full_names.push("lnsigma:_cons".to_string());
    }
    for nm in &hz_names { full_names.push(format!("lnsigma_ll:{nm}")); }

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("churdle".to_string()));
    extra_e.insert("model".to_string(), Cell::String(model_type.to_string()));
    extra_e.insert("ll_lim".to_string(), Cell::Number(lower_limit));
    extra_e.insert("px".to_string(), Cell::Number(px as f64));
    extra_e.insert("pz".to_string(), Cell::Number(pz as f64));
    extra_e.insert("phx".to_string(), Cell::Number(phx as f64));
    extra_e.insert("phz".to_string(), Cell::Number(phz as f64));
    extra_e.insert("has_hx".to_string(), Cell::Number(if has_hx { 1.0 } else { 0.0 }));

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: nc_x,
        sample_mask,
        n_obs: n,
        df_m: px.saturating_sub(if nc_x { 0 } else { 1 }),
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
        chi2: Some(ll_lr),
        r2_p: Some(r2_p),
        rank: d_mle,
        vce,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Stochastic frontier models (`[R] frontier`: half-normal, exponential, and
/// Battese–Coelli 1995 truncated-normal / conditional-mean models).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_frontier(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    dist: &str,
    is_cost: bool,
    x_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    nc_x: bool,
    zv_names: Vec<String>,
    zv_terms: Vec<DesignTerm>,
    cm_names: Vec<String>,
    cm_terms: Vec<DesignTerm>,
    nc_cm: bool,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    if dist.starts_with("tn") || dist == "t" {
        return fit_frontier_tnormal(
            dataset,
            depvar_col,
            depvar_name,
            is_cost,
            x_names,
            x_terms,
            nc_x,
            cm_names,
            cm_terms,
            nc_cm,
            row_indices,
            vce,
        );
    }
    let is_exp = dist.starts_with("exp");
    let has_vhet = !zv_terms.is_empty();
    let px = x_terms.len() + if nc_x { 0 } else { 1 };
    let pv = zv_terms.len() + 1;
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut zv_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else { continue; };
        let mut ok = true;
        let mut xr = Vec::with_capacity(px);
        for t in &x_terms { if let Some(v) = t.eval(cells) { xr.push(v); } else { ok = false; break; } }
        if !ok { continue; }
        if !nc_x { xr.push(1.0); }
        let mut zvr = Vec::with_capacity(pv);
        for t in &zv_terms { if let Some(v) = t.eval(cells) { zvr.push(v); } else { ok = false; break; } }
        if !ok { continue; }
        zvr.push(1.0);
        x_rows.push(xr);
        zv_rows.push(zvr);
        y_vals.push(yv);
        sample_mask[row_idx] = true;
    }

    let n = y_vals.len();
    if n <= px {
        return Err("frontier: insufficient observations".to_string());
    }
    let sgn = if is_cost { -1.0 } else { 1.0 };

    // OLS starting values and comparison log-likelihood (sigma_u = 0)
    let mut xtx = vec![vec![0.0; px]; px];
    let mut xty = vec![0.0; px];
    for i in 0..n {
        for j in 0..px {
            xty[j] += x_rows[i][j] * y_vals[i];
            for k in 0..px { xtx[j][k] += x_rows[i][j] * x_rows[i][k]; }
        }
    }
    let b_ols = solve_linear_system(&xtx, &xty)?;
    let rss: f64 = (0..n).map(|i| {
        let xb: f64 = x_rows[i].iter().zip(&b_ols).map(|(a, b)| a * b).sum();
        (y_vals[i] - xb).powi(2)
    }).sum();
    let s2_ols = (rss / (n as f64)).max(1e-8);
    let ll_ols = -0.5 * (n as f64) * ((2.0 * std::f64::consts::PI).ln() + 1.0 + s2_ols.ln());
    let ln_2_over_pi_half = 0.5 * (2.0 / std::f64::consts::PI).ln();

    // Parameters: [beta (px), lnsig2v (pv), lnsig2u]
    let d_mle = px + pv + 1;
    let lu_idx = px + pv;
    let eval_ll = |th: &[f64]| -> f64 {
        let lu = th[lu_idx];
        if lu.abs() > 20.0 { return f64::NEG_INFINITY; }
        let s2u = lu.exp();
        let su = s2u.sqrt();
        let mut ll = 0.0;
        for i in 0..n {
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let lv: f64 = zv_rows[i].iter().zip(&th[px..lu_idx]).map(|(a, b)| a * b).sum();
            if lv.abs() > 20.0 { return f64::NEG_INFINITY; }
            let s2v = lv.exp();
            let e = sgn * (y_vals[i] - xb);
            if is_exp {
                let sv = s2v.sqrt();
                ll += -su.ln() + 0.5 * s2v / s2u + e / su + ln_normal_cdf(-e / sv - sv / su);
            } else {
                let s2 = s2v + s2u;
                let s = s2.sqrt();
                let lam = (s2u / s2v).sqrt();
                ll += ln_2_over_pi_half - s.ln() + ln_normal_cdf(-e * lam / s) - 0.5 * e * e / s2;
            }
        }
        ll
    };
    let eval_grad = |th: &[f64]| -> Vec<f64> {
        let mut g = vec![0.0; d_mle];
        for j in 0..d_mle {
            let h = 1e-6 * th[j].abs().max(1.0);
            let mut tp = th.to_vec(); tp[j] += h;
            let mut tm = th.to_vec(); tm[j] -= h;
            g[j] = (eval_ll(&tp) - eval_ll(&tm)) / (2.0 * h);
        }
        g
    };
    // Analytic gradient for half-normal / exponential (fast & exact Hessian)
    let eval_grad_exact = |th: &[f64]| -> Vec<f64> {
        if is_exp {
            let lu = th[lu_idx].clamp(-20.0, 20.0);
            let s2u = lu.exp();
            let su = s2u.sqrt();
            let mut g = vec![0.0; d_mle];
            for i in 0..n {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let lv: f64 = zv_rows[i].iter().zip(&th[px..lu_idx]).map(|(a, b)| a * b).sum();
                let s2v = lv.clamp(-20.0, 20.0).exp();
                let sv = s2v.sqrt();
                let e = sgn * (y_vals[i] - xb);
                let arg = -e / sv - sv / su;
                let im = inv_mills(arg);
                let d_e = 1.0 / su - im / sv;
                let d_lv = 0.5 * s2v / s2u + im * (0.5 * e / sv - 0.5 * sv / su);
                let d_lu = -0.5 - 0.5 * s2v / s2u - 0.5 * e / su + im * (0.5 * sv / su);
                for j in 0..px { g[j] += -sgn * d_e * x_rows[i][j]; }
                for j in 0..pv { g[px + j] += d_lv * zv_rows[i][j]; }
                g[lu_idx] += d_lu;
            }
            g
        } else {
            let lu = th[lu_idx].clamp(-20.0, 20.0);
            let s2u = lu.exp();
            let mut g = vec![0.0; d_mle];
            for i in 0..n {
                let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
                let lv: f64 = zv_rows[i].iter().zip(&th[px..lu_idx]).map(|(a, b)| a * b).sum();
                let s2v = lv.clamp(-20.0, 20.0).exp();
                let s2 = s2v + s2u;
                let s = s2.sqrt();
                let lam = (s2u / s2v).sqrt();
                let e = sgn * (y_vals[i] - xb);
                let a = -e * lam / s;
                let im = inv_mills(a);
                let d_e = -e / s2 - im * lam / s;
                let d_lv = -0.5 * s2v / s2 + 0.5 * e * e * s2v / (s2 * s2)
                    + im * (0.5 * e * lam / s) * (1.0 + s2v / s2);
                let d_lu = -0.5 * s2u / s2 + 0.5 * e * e * s2u / (s2 * s2)
                    + im * (-0.5 * e * lam / s) * (1.0 - s2u / s2);
                for j in 0..px { g[j] += -sgn * d_e * x_rows[i][j]; }
                for j in 0..pv { g[px + j] += d_lv * zv_rows[i][j]; }
                g[lu_idx] += d_lu;
            }
            g
        }
    };
    let _ = eval_grad;
    let mut init = Vec::with_capacity(d_mle);
    init.extend_from_slice(&b_ols);
    init.extend(std::iter::repeat_n(0.0, pv - 1));
    init.push((0.5 * s2_ols).ln());
    init.push((0.5 * s2_ols).ln());
    let (theta, ll, neg_h) = optimize_mle_nr(init, &eval_ll, &eval_grad_exact, 100)?;
    let vcov = invert_matrix(&neg_h)?;
    let ses = diag_sqrt(&vcov);

    let mut full_names = Vec::with_capacity(d_mle);
    for nm in &x_names { full_names.push(format!("{depvar_name}:{nm}")); }
    if !nc_x { full_names.push(format!("{depvar_name}:_cons")); }
    if has_vhet {
        for nm in &zv_names { full_names.push(format!("lnsig2v:{nm}")); }
        full_names.push("lnsig2v:_cons".to_string());
        full_names.push("lnsig2u:_cons".to_string());
    } else {
        full_names.push("/lnsig2v".to_string());
        full_names.push("/lnsig2u".to_string());
    }

    let df_m = x_terms.len();
    let chi2_opt = if df_m > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; df_m];
        for j in 0..df_m { r_mat[j][j] = 1.0; }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; df_m]).ok()
    } else {
        None
    };
    let chibar2 = (2.0 * (ll - ll_ols)).max(0.0);
    let p_chibar2 = if chibar2 > 0.0 { 0.5 * chi2_sf(chibar2, 1.0) } else { 1.0 };

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("frontier".to_string()));
    extra_e.insert("dist".to_string(), Cell::String(if is_exp { "exponential" } else { "hnormal" }.to_string()));
    extra_e.insert("cost".to_string(), Cell::Number(if is_cost { 1.0 } else { 0.0 }));
    extra_e.insert("has_vhet".to_string(), Cell::Number(if has_vhet { 1.0 } else { 0.0 }));
    extra_e.insert("chi2_c".to_string(), Cell::Number(chibar2));
    extra_e.insert("p_c".to_string(), Cell::Number(p_chibar2));
    extra_e.insert("sigma_u".to_string(), Cell::Number((0.5 * theta[lu_idx]).exp()));

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: nc_x,
        sample_mask,
        n_obs: n,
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
        ll_0: Some(ll_ols),
        chi2: chi2_opt,
        r2_p: None,
        rank: d_mle,
        vce,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Battese–Coelli (1995) truncated-normal and conditional-mean stochastic frontier
/// (`[R] frontier, distribution(tnormal)` and `cm(varlist [, noconstant])`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
fn fit_frontier_tnormal(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    is_cost: bool,
    x_names: Vec<String>,
    x_terms: Vec<DesignTerm>,
    nc_x: bool,
    cm_names: Vec<String>,
    cm_terms: Vec<DesignTerm>,
    nc_cm: bool,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let has_cm = !cm_terms.is_empty();
    let px = x_terms.len() + if nc_x { 0 } else { 1 };
    let pm = if has_cm {
        cm_terms.len() + if nc_cm { 0 } else { 1 }
    } else {
        1
    };
    if px == 0 {
        return Err("frontier: model requires at least one regressor or constant".to_string());
    }
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut cm_rows: Vec<Vec<f64>> = Vec::new();
    let mut y_vals: Vec<f64> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells[depvar_col].as_number() else { continue; };
        let mut ok = true;
        let mut xr = Vec::with_capacity(px);
        for t in &x_terms {
            if let Some(v) = t.eval(cells) { xr.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        if !nc_x { xr.push(1.0); }
        if has_cm {
            let mut cmr = Vec::with_capacity(pm);
            for t in &cm_terms {
                if let Some(v) = t.eval(cells) { cmr.push(v); } else { ok = false; break; }
            }
            if !ok { continue; }
            if !nc_cm { cmr.push(1.0); }
            cm_rows.push(cmr);
        }
        x_rows.push(xr);
        y_vals.push(yv);
        sample_mask[row_idx] = true;
    }

    let n = y_vals.len();
    let d_mle = px + pm + 2;
    let l_idx = px + pm;
    let g_idx = px + pm + 1;
    if n <= d_mle {
        return Err("frontier: insufficient observations".to_string());
    }
    let sgn = if is_cost { -1.0 } else { 1.0 };

    // OLS starting values, comparison log-likelihood, and Coelli (1995) third-moment test
    let mut xtx = vec![vec![0.0; px]; px];
    let mut xty = vec![0.0; px];
    for i in 0..n {
        for j in 0..px {
            xty[j] += x_rows[i][j] * y_vals[i];
            for k in 0..px { xtx[j][k] += x_rows[i][j] * x_rows[i][k]; }
        }
    }
    let b_ols = solve_linear_system(&xtx, &xty)?;
    let r_ols: Vec<f64> = (0..n)
        .map(|i| {
            let xb: f64 = x_rows[i].iter().zip(&b_ols).map(|(a, b)| a * b).sum();
            y_vals[i] - xb
        })
        .collect();
    let rss: f64 = r_ols.iter().map(|&e| e * e).sum();
    let s2_ols = (rss / (n as f64)).max(1e-8);
    let s_ols = s2_ols.sqrt();
    let ll_ols = -0.5 * (n as f64) * ((2.0 * std::f64::consts::PI).ln() + 1.0 + s2_ols.ln());

    let r_mean = r_ols.iter().sum::<f64>() / (n as f64);
    let m2 = r_ols.iter().map(|&e| (e - r_mean).powi(2)).sum::<f64>() / (n as f64);
    let m3 = r_ols.iter().map(|&e| (e - r_mean).powi(3)).sum::<f64>() / (n as f64);
    let se_m3 = (6.0 * m2 * m2 * m2 / (n as f64)).sqrt();
    let z_coelli = if se_m3 > 0.0 && se_m3.is_finite() { (-sgn) * m3 / se_m3 } else { 0.0 };
    let p_z = 1.0 - normal_cdf(z_coelli);

    let sigmoid = |x: f64| -> f64 {
        if x >= 0.0 {
            let e = (-x).exp();
            1.0 / (1.0 + e)
        } else {
            let e = x.exp();
            e / (1.0 + e)
        }
    };
    let tn_ln_cdf = |z: f64| -> f64 {
        if z > -25.0 {
            normal_cdf(z).max(1e-300).ln()
        } else {
            let inv_z2 = 1.0 / (z * z);
            let series = 1.0 - inv_z2 + 3.0 * inv_z2 * inv_z2 - 15.0 * inv_z2 * inv_z2 * inv_z2;
            -0.5 * (2.0 * std::f64::consts::PI).ln()
                - 0.5 * z * z
                - (-z).ln()
                + series.max(1e-12).ln()
        }
    };
    let tn_inv_mills = |z: f64| -> f64 {
        if z > -25.0 {
            normal_pdf(z) / normal_cdf(z).max(1e-300)
        } else {
            let inv_z = 1.0 / z;
            let inv_z2 = inv_z * inv_z;
            -z - inv_z + 2.0 * inv_z * inv_z2 - 10.0 * inv_z * inv_z2 * inv_z2
        }
    };

    let ln_2pi_half = 0.5 * (2.0 * std::f64::consts::PI).ln();

    // Parameters: [beta (px), mu (1) or delta (pm), lnsigma2, lgtgamma]
    let eval_ll = |th: &[f64]| -> f64 {
        let l = th[l_idx];
        let g = th[g_idx];
        if !l.is_finite() || !g.is_finite() || l.abs() > 25.0 || g.abs() > 20.0 {
            return f64::NEG_INFINITY;
        }
        let s_s = (0.5 * l).exp();
        let inv_s = 1.0 / s_s;
        let gam = sigmoid(g);
        let inv_sqrt_gam = 1.0 / gam.sqrt();
        let exp_hg = (0.5 * g).exp();
        let exp_mhg = (-0.5 * g).exp();
        let mut ll = -(n as f64) * (ln_2pi_half + 0.5 * l);
        for i in 0..n {
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let mu_i: f64 = if has_cm {
                cm_rows[i].iter().zip(&th[px..l_idx]).map(|(a, b)| a * b).sum()
            } else {
                th[px]
            };
            let e = y_vals[i] - xb;
            let a = mu_i * inv_s * inv_sqrt_gam;
            let b = (mu_i * exp_mhg - sgn * e * exp_hg) * inv_s;
            let c = (e + sgn * mu_i) * inv_s;
            ll += -tn_ln_cdf(a) + tn_ln_cdf(b) - 0.5 * c * c;
        }
        ll
    };

    let eval_grad = |th: &[f64]| -> Vec<f64> {
        let l = th[l_idx].clamp(-25.0, 25.0);
        let g = th[g_idx].clamp(-20.0, 20.0);
        let s_s = (0.5 * l).exp();
        let inv_s = 1.0 / s_s;
        let gam = sigmoid(g);
        let omgam = sigmoid(-g);
        let inv_sqrt_gam = 1.0 / gam.sqrt();
        let exp_hg = (0.5 * g).exp();
        let exp_mhg = (-0.5 * g).exp();
        let mut grad = vec![0.0; d_mle];
        for i in 0..n {
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let mu_i: f64 = if has_cm {
                cm_rows[i].iter().zip(&th[px..l_idx]).map(|(a, b)| a * b).sum()
            } else {
                th[px]
            };
            let e = y_vals[i] - xb;
            let a = mu_i * inv_s * inv_sqrt_gam;
            let b = (mu_i * exp_mhg - sgn * e * exp_hg) * inv_s;
            let c = (e + sgn * mu_i) * inv_s;
            let ma = tn_inv_mills(a);
            let mb = tn_inv_mills(b);
            let d_beta_scale = (sgn * exp_hg * mb + c) * inv_s;
            for j in 0..px {
                grad[j] += x_rows[i][j] * d_beta_scale;
            }
            let d_mu = (-inv_sqrt_gam * ma + exp_mhg * mb - sgn * c) * inv_s;
            if has_cm {
                for j in 0..pm {
                    grad[px + j] += cm_rows[i][j] * d_mu;
                }
            } else {
                grad[px] += d_mu;
            }
            grad[l_idx] += -0.5 + 0.5 * a * ma - 0.5 * b * mb + 0.5 * c * c;
            grad[g_idx] += 0.5 * omgam * a * ma
                - 0.5 * mb * (mu_i * exp_mhg + sgn * e * exp_hg) * inv_s;
        }
        grad
    };

    let bfgs_maximize = |init: Vec<f64>, max_iter: usize| -> (Vec<f64>, f64) {
        let mut theta = init;
        let mut cur_ll = eval_ll(&theta);
        let mut cur_g = eval_grad(&theta);
        let mut h_inv = vec![vec![0.0; d_mle]; d_mle];
        for i in 0..d_mle {
            h_inv[i][i] = 1.0;
        }
        for _iter in 0..max_iter {
            let g_norm = cur_g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if !g_norm.is_finite() || g_norm < 1e-7 {
                break;
            }
            let mut dir = vec![0.0; d_mle];
            for i in 0..d_mle {
                for j in 0..d_mle {
                    dir[i] += h_inv[i][j] * cur_g[j];
                }
            }
            let mut slope: f64 = dir.iter().zip(&cur_g).map(|(a, b)| a * b).sum();
            if !slope.is_finite() || slope <= 0.0 {
                dir.copy_from_slice(&cur_g);
                for i in 0..d_mle {
                    for j in 0..d_mle {
                        h_inv[i][j] = if i == j { 1.0 } else { 0.0 };
                    }
                }
                slope = cur_g.iter().map(|v| v * v).sum();
            }
            if !slope.is_finite() || slope <= 0.0 {
                break;
            }
            let mut alpha = 1.0;
            let mut next_theta = theta.clone();
            let mut next_ll = cur_ll;
            let mut accepted = false;
            for _ls in 0..40 {
                for i in 0..d_mle {
                    next_theta[i] = theta[i] + alpha * dir[i];
                }
                let cand_ll = eval_ll(&next_theta);
                if cand_ll.is_finite() && cand_ll >= cur_ll + 1e-4 * alpha * slope {
                    next_ll = cand_ll;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                let mut sa_accepted = false;
                let scale = 1.0 / g_norm.max(1.0);
                let mut a = 1.0;
                for _ls in 0..30 {
                    for i in 0..d_mle {
                        next_theta[i] = theta[i] + a * scale * cur_g[i];
                    }
                    let cand_ll = eval_ll(&next_theta);
                    if cand_ll.is_finite() && cand_ll > cur_ll {
                        next_ll = cand_ll;
                        sa_accepted = true;
                        break;
                    }
                    a *= 0.5;
                }
                if !sa_accepted {
                    break;
                }
                for i in 0..d_mle {
                    for j in 0..d_mle {
                        h_inv[i][j] = if i == j { 1.0 } else { 0.0 };
                    }
                }
            }
            let next_g = eval_grad(&next_theta);
            if next_g.iter().any(|v| !v.is_finite()) {
                break;
            }
            let s: Vec<f64> = (0..d_mle).map(|i| next_theta[i] - theta[i]).collect();
            let y: Vec<f64> = (0..d_mle).map(|i| cur_g[i] - next_g[i]).collect();
            let sy: f64 = s.iter().zip(&y).map(|(a, b)| a * b).sum();
            if sy > 1e-12 {
                let rho = 1.0 / sy;
                let mut hy = vec![0.0; d_mle];
                for i in 0..d_mle {
                    for j in 0..d_mle {
                        hy[i] += h_inv[i][j] * y[j];
                    }
                }
                let yhy: f64 = y.iter().zip(&hy).map(|(a, b)| a * b).sum();
                let coeff = rho * (1.0 + rho * yhy);
                for i in 0..d_mle {
                    for j in 0..d_mle {
                        h_inv[i][j] += coeff * s[i] * s[j] - rho * (s[i] * hy[j] + hy[i] * s[j]);
                    }
                }
            }
            let ll_diff = (next_ll - cur_ll).abs();
            let step_norm = s.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            theta = next_theta;
            cur_ll = next_ll;
            cur_g = next_g;
            if step_norm < 1e-10 && ll_diff < 1e-12 {
                break;
            }
        }
        (theta, cur_ll)
    };

    // Evaluate a small grid of starting values and pick the best finite log-likelihood
    let mut best_init = vec![0.0; d_mle];
    best_init[..px].copy_from_slice(&b_ols);
    best_init[l_idx] = s2_ols.ln().clamp(-20.0, 20.0);
    best_init[g_idx] = 0.0;
    let mut best_init_ll = eval_ll(&best_init);

    let mu_cands: &[f64] = if has_cm && nc_cm { &[0.0] } else { &[0.0, 0.5 * s_ols, s_ols] };
    for &gam in &[0.15_f64, 0.5, 0.8] {
        let l_init = (s2_ols / (1.0 - 0.5 * gam).max(0.1)).max(1e-8).ln().clamp(-20.0, 20.0);
        let g_init = (gam / (1.0 - gam)).ln();
        for &mu0 in mu_cands {
            let shifts: &[f64] = if !nc_x && mu0 > 0.0 { &[0.0, sgn * mu0] } else { &[0.0] };
            for &shift in shifts {
                let mut cand = vec![0.0; d_mle];
                cand[..px].copy_from_slice(&b_ols);
                if !nc_x {
                    cand[px - 1] += shift;
                }
                if !has_cm || !nc_cm {
                    cand[l_idx - 1] = mu0;
                }
                cand[l_idx] = l_init;
                cand[g_idx] = g_init;
                let cll = eval_ll(&cand);
                if cll.is_finite() && cll > best_init_ll {
                    best_init_ll = cll;
                    best_init = cand;
                }
            }
        }
    }

    let mut fallback_init = vec![0.0; d_mle];
    fallback_init[..px].copy_from_slice(&b_ols);
    fallback_init[l_idx] = s2_ols.ln().clamp(-20.0, 20.0);
    fallback_init[g_idx] = 0.0;

    let try_opt = |start: Vec<f64>| -> OptResult {
        let (th_bfgs, _) = bfgs_maximize(start, 300);
        let (th, ll, neg_h) = optimize_mle_nr(th_bfgs, &eval_ll, &eval_grad, 100)?;
        let vcov = invert_matrix(&neg_h)?;
        if (0..d_mle).all(|j| vcov[j][j].is_finite() && vcov[j][j] > 0.0) {
            Ok::<_, String>((th, ll, vcov))
        } else {
            Err("frontier: non-positive-definite covariance matrix".to_string())
        }
    };

    let (theta, ll, vcov) = match try_opt(best_init.clone()) {
        Ok(res) => res,
        Err(first_err) => try_opt(fallback_init).or_else(|_| {
            // Fall back to returning the NR result even if inversion gives a warning-free error
            let (th_bfgs, _) = bfgs_maximize(best_init, 300);
            let (th, ll, neg_h) = optimize_mle_nr(th_bfgs, &eval_ll, &eval_grad, 100)?;
            let vcov = invert_matrix(&neg_h).map_err(|_| first_err)?;
            Ok::<_, String>((th, ll, vcov))
        })?,
    };
    let ses = diag_sqrt(&vcov);

    let mut full_names = Vec::with_capacity(d_mle);
    for nm in &x_names { full_names.push(format!("{depvar_name}:{nm}")); }
    if !nc_x { full_names.push(format!("{depvar_name}:_cons")); }
    if has_cm {
        for nm in &cm_names { full_names.push(format!("mu:{nm}")); }
        if !nc_cm { full_names.push("mu:_cons".to_string()); }
    } else {
        full_names.push("/mu".to_string());
    }
    full_names.push("/lnsigma2".to_string());
    full_names.push("/lgtgamma".to_string());

    let df_m = x_terms.len();
    let chi2_opt = if df_m > 0 {
        let mut r_mat = vec![vec![0.0; d_mle]; df_m];
        for j in 0..df_m { r_mat[j][j] = 1.0; }
        wald_stat(&theta, &vcov, &r_mat, &vec![0.0; df_m]).ok()
    } else {
        None
    };

    let s2 = theta[l_idx].exp();
    let gam = sigmoid(theta[g_idx]);
    let omgam = sigmoid(-theta[g_idx]);
    let su2 = gam * s2;
    let sv2 = omgam * s2;

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("frontier".to_string()));
    extra_e.insert("dist".to_string(), Cell::String("tnormal".to_string()));
    extra_e.insert(
        "function".to_string(),
        Cell::String(if is_cost { "cost" } else { "production" }.to_string()),
    );
    extra_e.insert("cost".to_string(), Cell::Number(if is_cost { 1.0 } else { 0.0 }));
    extra_e.insert("has_cm".to_string(), Cell::Number(if has_cm { 1.0 } else { 0.0 }));
    extra_e.insert("has_vhet".to_string(), Cell::Number(0.0));
    extra_e.insert("sigma2".to_string(), Cell::Number(s2));
    extra_e.insert("gamma".to_string(), Cell::Number(gam));
    extra_e.insert("sigma_u2".to_string(), Cell::Number(su2));
    extra_e.insert("sigma_v2".to_string(), Cell::Number(sv2));
    extra_e.insert("sigma_u".to_string(), Cell::Number(su2.sqrt()));
    extra_e.insert("sigma_v".to_string(), Cell::Number(sv2.sqrt()));
    if !has_cm {
        extra_e.insert("z".to_string(), Cell::Number(z_coelli));
        extra_e.insert("p_z".to_string(), Cell::Number(p_z));
    }

    Ok(FittedRegression {
        kind: ModelKind::Ols,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: x_terms,
        coefs: theta,
        ses,
        vcov,
        noconstant: nc_x,
        sample_mask,
        n_obs: n,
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
        ll_0: Some(ll_ols),
        chi2: chi2_opt,
        r2_p: None,
        rank: d_mle,
        vce,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Box-Cox regression (`[R] boxcox`: theta, lhsonly, rhsonly, lambda models).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub struct BoxCoxResult {
    pub n_obs: usize,
    pub df_m: usize,
    pub ll: f64,
    pub chi2_model: f64,
    pub p_model: f64,
    pub depvar: String,
    pub lambda: Option<(f64, f64)>,
    pub theta: Option<(f64, f64)>,
    pub lam_hat: f64,
    pub th_hat: f64,
    pub beta_full: Vec<f64>,
    pub notrans_coefs: Vec<(String, f64, Option<f64>)>,
    pub trans_coefs: Vec<(String, f64, Option<f64>)>,
    pub cons: f64,
    pub sigma: f64,
    pub lr_tests: Vec<(String, f64, f64, f64)>,
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_boxcox(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    trans_cols: &[usize],
    trans_names: &[String],
    notrans_cols: &[usize],
    notrans_names: &[String],
    model: &str,
    want_lrtest: bool,
    row_indices: &[usize],
) -> Result<BoxCoxResult, String> {
    let mut y_v: Vec<f64> = Vec::new();
    let mut ln_y_sum = 0.0;
    let mut x_t: Vec<Vec<f64>> = Vec::new();
    let mut x_n: Vec<Vec<f64>> = Vec::new();
    for &r in row_indices {
        let row = &dataset.rows[r];
        let Some(yv) = row[depvar_col].as_number() else { continue; };
        if yv <= 0.0 { continue; }
        let mut ok = true;
        let mut rt = Vec::with_capacity(trans_cols.len());
        for &c in trans_cols {
            match row[c].as_number() {
                Some(v) if v > 0.0 => rt.push(v),
                _ => { ok = false; break; }
            }
        }
        if !ok { continue; }
        let mut rn = Vec::with_capacity(notrans_cols.len());
        for &c in notrans_cols {
            match row[c].as_number() {
                Some(v) => rn.push(v),
                _ => { ok = false; break; }
            }
        }
        if !ok { continue; }
        y_v.push(yv);
        ln_y_sum += yv.ln();
        x_t.push(rt);
        x_n.push(rn);
    }
    let n = y_v.len();
    if n == 0 { return Err("no observations".to_string()); }
    let bc = |v: f64, l: f64| -> f64 {
        if l.abs() < 1e-8 { v.ln() } else { (v.powf(l) - 1.0) / l }
    };
    let kt = trans_cols.len();
    let kn = notrans_cols.len();
    let ln_2pi_p1 = (2.0 * std::f64::consts::PI).ln() + 1.0;

    let eval_profile = |lam: f64, th: f64, drop_t: Option<usize>, drop_n: Option<usize>| -> Result<(f64, Vec<f64>, f64), String> {
        let p_t = kt - if drop_t.is_some() { 1 } else { 0 };
        let p_n = kn - if drop_n.is_some() { 1 } else { 0 };
        let p = p_t + p_n + 1;
        let mut xtx = vec![vec![0.0; p]; p];
        let mut xty = vec![0.0; p];
        let mut row_w = vec![0.0; p];
        let mut yy_sum2 = 0.0;
        let use_th = model != "rhsonly";
        let th_eff = if use_th { th } else { 1.0 };
        for i in 0..n {
            let yi = if use_th { bc(y_v[i], th_eff) } else { y_v[i] };
            let mut idx = 0usize;
            for j in 0..kt {
                if drop_t == Some(j) { continue; }
                row_w[idx] = bc(x_t[i][j], lam);
                idx += 1;
            }
            for j in 0..kn {
                if drop_n == Some(j) { continue; }
                row_w[idx] = x_n[i][j];
                idx += 1;
            }
            row_w[idx] = 1.0;
            yy_sum2 += yi * yi;
            for a in 0..p {
                xty[a] += row_w[a] * yi;
                for b in 0..p { xtx[a][b] += row_w[a] * row_w[b]; }
            }
        }
        let beta = solve_linear_system(&xtx, &xty)?;
        let btxty: f64 = beta.iter().zip(&xty).map(|(a, b)| a * b).sum();
        let rss = (yy_sum2 - btxty).max(1e-30);
        let s2 = rss / (n as f64);
        let ll = -0.5 * (n as f64) * (ln_2pi_p1 + s2.ln()) + if use_th { (th_eff - 1.0) * ln_y_sum } else { 0.0 };
        Ok((ll, beta, s2.sqrt()))
    };

    let opt_1d = |f: &dyn Fn(f64) -> f64, lo: f64, hi: f64| -> (f64, f64) {
        let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut a, mut b) = (lo, hi);
        let mut c = b - phi * (b - a);
        let mut d = a + phi * (b - a);
        let (mut fc, mut fd) = (f(c), f(d));
        for _ in 0..80 {
            if (b - a).abs() < 1e-10 { break; }
            if fc > fd {
                b = d; d = c; fd = fc; c = b - phi * (b - a); fc = f(c);
            } else {
                a = c; c = d; fc = fd; d = a + phi * (b - a); fd = f(d);
            }
        }
        let x = 0.5 * (a + b);
        (x, f(x))
    };
    let opt_2d = |drop_t: Option<usize>, drop_n: Option<usize>| -> Result<(f64, f64, f64), String> {
        let (mut lam, mut th) = (0.5, 0.2);
        for _ in 0..100 {
            let (nl, _) = opt_1d(&|l| eval_profile(l, th, drop_t, drop_n).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.5, 2.5);
            let (nt, _) = opt_1d(&|t| eval_profile(nl, t, drop_t, drop_n).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.0, 2.0);
            if (nl - lam).abs() < 1e-10 && (nt - th).abs() < 1e-10 { lam = nl; th = nt; break; }
            lam = nl; th = nt;
        }
        let ll = eval_profile(lam, th, drop_t, drop_n)?.0;
        Ok((lam, th, ll))
    };

    let (lam_hat, th_hat, ll_full, lam_se, th_se) = match model {
        "lhsonly" => {
            let (th, ll) = opt_1d(&|t| eval_profile(1.0, t, None, None).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.0, 2.0);
            let h = 1e-2;
            let lp = eval_profile(1.0, th + h, None, None)?.0;
            let lm = eval_profile(1.0, th - h, None, None)?.0;
            let d2 = -(lp - 2.0 * ll + lm) / (h * h);
            (1.0, th, ll, None, Some((1.0 / d2.max(1e-12)).sqrt()))
        }
        "rhsonly" => {
            let (lam, ll) = opt_1d(&|l| eval_profile(l, 1.0, None, None).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.5, 2.5);
            let h = 1e-2;
            let lp = eval_profile(lam + h, 1.0, None, None)?.0;
            let lm = eval_profile(lam - h, 1.0, None, None)?.0;
            let d2 = -(lp - 2.0 * ll + lm) / (h * h);
            (lam, 1.0, ll, Some((1.0 / d2.max(1e-12)).sqrt()), None)
        }
        "lambda" => {
            let (lam, ll) = opt_1d(&|l| eval_profile(l, l, None, None).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.0, 2.0);
            let h = 1e-2;
            let lp = eval_profile(lam + h, lam + h, None, None)?.0;
            let lm = eval_profile(lam - h, lam - h, None, None)?.0;
            let d2 = -(lp - 2.0 * ll + lm) / (h * h);
            (lam, lam, ll, Some((1.0 / d2.max(1e-12)).sqrt()), None)
        }
        _ => {
            let (lam, th, ll) = opt_2d(None, None)?;
            let hl = 1e-3;
            let ht = 1e-3;
            let fpp = eval_profile(lam + hl, th + ht, None, None)?.0;
            let fpm = eval_profile(lam + hl, th - ht, None, None)?.0;
            let fmp = eval_profile(lam - hl, th + ht, None, None)?.0;
            let fmm = eval_profile(lam - hl, th - ht, None, None)?.0;
            let flp = eval_profile(lam + hl, th, None, None)?.0;
            let flm = eval_profile(lam - hl, th, None, None)?.0;
            let ftp = eval_profile(lam, th + ht, None, None)?.0;
            let ftm = eval_profile(lam, th - ht, None, None)?.0;
            let h11 = -(flp - 2.0 * ll + flm) / (hl * hl);
            let h22 = -(ftp - 2.0 * ll + ftm) / (ht * ht);
            let h12 = -(fpp - fpm - fmp + fmm) / (4.0 * hl * ht);
            let det = (h11 * h22 - h12 * h12).max(1e-12);
            (lam, th, ll, Some((h22 / det).max(0.0).sqrt()), Some((h11 / det).max(0.0).sqrt()))
        }
    };

    let (_, beta, sigma) = eval_profile(lam_hat, th_hat, None, None)?;
    // Null model (constant-only with same LHS transform parameterization)
    let ll_null = if model == "rhsonly" {
        let ym = y_v.iter().sum::<f64>() / (n as f64);
        let s2 = y_v.iter().map(|&y| (y - ym).powi(2)).sum::<f64>() / (n as f64);
        -0.5 * (n as f64) * (ln_2pi_p1 + s2.ln())
    } else {
        let (_, ll0) = opt_1d(&|t| {
            let mut s = 0.0;
            let mut s2 = 0.0;
            for &y in &y_v { let v = bc(y, t); s += v; s2 += v * v; }
            let m = s / (n as f64);
            let var = ((s2 / (n as f64)) - m * m).max(1e-30);
            -0.5 * (n as f64) * (ln_2pi_p1 + var.ln()) + (t - 1.0) * ln_y_sum
        }, -2.0, 2.0);
        ll0
    };
    let df_m = kt + kn + if model == "theta" || model == "rhsonly" { 1 } else { 0 };
    let chi2_model = (2.0 * (ll_full - ll_null)).max(0.0);
    let p_model = chi2_sf(chi2_model, df_m as f64);

    let mut trans_coefs = Vec::with_capacity(kt);
    for j in 0..kt {
        let c2 = if want_lrtest {
            let lr_r = match model {
                "lhsonly" => opt_1d(&|t| eval_profile(1.0, t, Some(j), None).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.0, 2.0).1,
                "rhsonly" => opt_1d(&|l| eval_profile(l, 1.0, Some(j), None).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.5, 2.5).1,
                _ => opt_2d(Some(j), None)?.2,
            };
            Some((2.0 * (ll_full - lr_r)).max(0.0))
        } else { None };
        trans_coefs.push((trans_names[j].clone(), beta[j], c2));
    }
    let mut notrans_coefs = Vec::with_capacity(kn);
    for j in 0..kn {
        let c2 = if want_lrtest {
            let lr_r = match model {
                "lhsonly" => opt_1d(&|t| eval_profile(1.0, t, None, Some(j)).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.0, 2.0).1,
                "rhsonly" => opt_1d(&|l| eval_profile(l, 1.0, None, Some(j)).map(|r| r.0).unwrap_or(f64::NEG_INFINITY), -2.5, 2.5).1,
                _ => opt_2d(None, Some(j))?.2,
            };
            Some((2.0 * (ll_full - lr_r)).max(0.0))
        } else { None };
        notrans_coefs.push((notrans_names[j].clone(), beta[kt + j], c2));
    }
    let cons = beta[kt + kn];

    let mut lr_tests = Vec::new();
    for val in [-1.0_f64, 0.0, 1.0] {
        let (lbl, l0) = match model {
            "lhsonly" => (format!("theta = {val:.0}"), eval_profile(1.0, val, None, None)?.0),
            "rhsonly" => (format!("lambda = {val:.0}"), eval_profile(val, 1.0, None, None)?.0),
            _ => (format!("theta=lambda = {val:.0}"), eval_profile(val, val, None, None)?.0),
        };
        let stat = (2.0 * (ll_full - l0)).max(0.0);
        lr_tests.push((lbl, l0, stat, chi2_sf(stat, if model == "theta" { 2.0 } else { 1.0 })));
    }

    Ok(BoxCoxResult {
        n_obs: n,
        df_m,
        ll: ll_full,
        chi2_model,
        p_model,
        depvar: depvar_name,
        lambda: lam_se.map(|se| (lam_hat, se)),
        theta: th_se.map(|se| (th_hat, se)),
        lam_hat,
        th_hat,
        beta_full: beta,
        notrans_coefs,
        trans_coefs,
        cons,
        sigma,
        lr_tests,
    })
}

/// Probit model with endogenous regressors (`[R] ivprobit`: MLE and Newey two-step).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_ivprobit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    endog_col: usize,
    endog_name: String,
    exog_names: Vec<String>,
    exog_terms: Vec<DesignTerm>,
    inst_names: Vec<String>,
    inst_terms: Vec<DesignTerm>,
    twostep: bool,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    fit_ivprobit_inner(
        dataset, depvar_col, depvar_name, endog_col, endog_name,
        exog_names, exog_terms, inst_names, inst_terms, twostep, false, row_indices, vce,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn fit_ivfprobit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    endog_col: usize,
    endog_name: String,
    exog_names: Vec<String>,
    exog_terms: Vec<DesignTerm>,
    inst_names: Vec<String>,
    inst_terms: Vec<DesignTerm>,
    row_indices: &[usize],
) -> Result<FittedRegression, String> {
    fit_ivprobit_inner(
        dataset, depvar_col, depvar_name, endog_col, endog_name,
        exog_names, exog_terms, inst_names, inst_terms, false, true, row_indices, VceMode::Robust,
    )
}

#[allow(clippy::too_many_arguments)]
fn fit_ivprobit_inner(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    endog_col: usize,
    endog_name: String,
    exog_names: Vec<String>,
    exog_terms: Vec<DesignTerm>,
    inst_names: Vec<String>,
    inst_terms: Vec<DesignTerm>,
    twostep: bool,
    fractional: bool,
    row_indices: &[usize],
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let k_ex = exog_terms.len();
    let k_in = inst_terms.len();
    let px = 1 + k_ex + 1; // [endog, exog..., _cons]
    let pz = k_ex + k_in + 1; // [exog..., inst..., _cons]

    let mut y1_v: Vec<f64> = Vec::new();
    let mut y2_v: Vec<f64> = Vec::new();
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut z_rows: Vec<Vec<f64>> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &r in row_indices {
        let row = &dataset.rows[r];
        let (Some(y1), Some(y2)) = (row[depvar_col].as_number(), row[endog_col].as_number()) else { continue; };
        let mut ok = true;
        let mut ex_v = Vec::with_capacity(k_ex);
        for t in &exog_terms { if let Some(v) = t.eval(row) { ex_v.push(v); } else { ok = false; break; } }
        if !ok { continue; }
        let mut in_v = Vec::with_capacity(k_in);
        for t in &inst_terms { if let Some(v) = t.eval(row) { in_v.push(v); } else { ok = false; break; } }
        if !ok { continue; }
        let mut xr = Vec::with_capacity(px);
        xr.push(y2);
        xr.extend_from_slice(&ex_v);
        xr.push(1.0);
        let mut zr = Vec::with_capacity(pz);
        zr.extend_from_slice(&ex_v);
        zr.extend_from_slice(&in_v);
        zr.push(1.0);
        y1_v.push(if fractional { y1 } else if y1 != 0.0 { 1.0 } else { -1.0 });
        y2_v.push(y2);
        x_rows.push(xr);
        z_rows.push(zr);
        sample_mask[r] = true;
    }
    let n = y1_v.len();
    if n <= pz { return Err("ivprobit: insufficient observations".to_string()); }

    // First-stage OLS: y2 = Z * pi + v
    let mut ztz = vec![vec![0.0; pz]; pz];
    let mut zty2 = vec![0.0; pz];
    for i in 0..n {
        for j in 0..pz {
            zty2[j] += z_rows[i][j] * y2_v[i];
            for k in 0..pz { ztz[j][k] += z_rows[i][j] * z_rows[i][k]; }
        }
    }
    let pi0 = solve_linear_system(&ztz, &zty2)?;
    let v_hat: Vec<f64> = (0..n).map(|i| {
        let zpi: f64 = z_rows[i].iter().zip(&pi0).map(|(a, b)| a * b).sum();
        y2_v[i] - zpi
    }).collect();
    let s2_v = v_hat.iter().map(|v| v * v).sum::<f64>() / (n as f64);
    let sig0 = s2_v.max(1e-8).sqrt();

    if twostep {
        // Rivers-Vuong / Newey (1987) two-step control-function estimator:
        // Step 2: probit y1 on [y2, X, v_hat, _cons] with Murphy-Topel covariance correction.
        let mut w_rows: Vec<Vec<f64>> = Vec::with_capacity(n);
        let pw = px + 1;
        for i in 0..n {
            let mut wr = x_rows[i].clone();
            wr.push(v_hat[i]);
            w_rows.push(wr);
        }
        let (b_cf, _, neg_hw) = optimize_mle_nr(
            vec![0.0; pw],
            &|th| {
                let mut l = 0.0;
                for i in 0..n {
                    let eta: f64 = w_rows[i].iter().zip(th).map(|(a, b)| a * b).sum();
                    l += ln_normal_cdf(y1_v[i] * eta);
                }
                l
            },
            &|th| {
                let mut g = vec![0.0; pw];
                for i in 0..n {
                    let eta: f64 = w_rows[i].iter().zip(th).map(|(a, b)| a * b).sum();
                    let s = y1_v[i] * inv_mills(y1_v[i] * eta);
                    for j in 0..pw { g[j] += s * w_rows[i][j]; }
                }
                g
            },
            60,
        )?;
        let vw_cf = invert_matrix(&neg_hw)?;
        let lam_cf = b_cf[px];
        let se_lam = vw_cf[px][px].max(1e-18).sqrt();
        // Exact Newey/Murphy-Topel covariance for step-2 probit:
        // d(ll_i)/d(pi) = -lam_cf * d(ll_i)/d(eta_i) * z_i, so H_{w,pi} = -lam_cf * sum_i h_i * w_i z_i'
        // V_w = V_cf + V_cf * (H_{w,pi} * V_pi * H_{w,pi}') * V_cf
        let s_v = (n as f64 / (n - pz) as f64) * s2_v;
        let ztz_inv = invert_matrix(&ztz)?;
        let mut h_wpi = vec![vec![0.0; pz]; pw];
        for i in 0..n {
            let eta: f64 = w_rows[i].iter().zip(&b_cf).map(|(a, b)| a * b).sum();
            let q = y1_v[i];
            let im = inv_mills(q * eta);
            let h_i = im * (q * eta + im); // -d2(ln Phi(q*eta))/d(eta)^2
            let wt = -lam_cf * h_i;
            for j in 0..pw {
                for k in 0..pz {
                    h_wpi[j][k] += wt * w_rows[i][j] * z_rows[i][k];
                }
            }
        }
        // M = H_{w,pi} * (s_v * (Z'Z)^-1) * H_{w,pi}'
        let mut tmp = vec![vec![0.0; pz]; pw];
        for j in 0..pw {
            for k in 0..pz {
                let mut s = 0.0;
                for m in 0..pz { s += h_wpi[j][m] * ztz_inv[m][k]; }
                tmp[j][k] = s * s_v;
            }
        }
        let mut m_mat = vec![vec![0.0; pw]; pw];
        for i in 0..pw {
            for j in 0..pw {
                let mut s = 0.0;
                for k in 0..pz { s += tmp[i][k] * h_wpi[j][k]; }
                m_mat[i][j] = s;
            }
        }
        let mt_add = sandwich_matrix(&vw_cf, &m_mat, 1.0);
        let mut v_2s = vec![vec![0.0; px]; px];
        for i in 0..px {
            for j in 0..px { v_2s[i][j] = vw_cf[i][j] + mt_add[i][j]; }
        }
        let b_2s = b_cf[..px].to_vec();
        let ses = diag_sqrt(&v_2s);
        let mut names = vec![endog_name.clone()];
        names.extend(exog_names);
        names.push("_cons".to_string());
        let chi2_exog = (lam_cf / se_lam).powi(2);
        let mut r_m = vec![vec![0.0; px]; px - 1];
        for (j, row) in r_m.iter_mut().enumerate() { row[j] = 1.0; }
        let chi2_opt = wald_stat(&b_2s, &v_2s, &r_m, &vec![0.0; px - 1]).ok();
        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("ivprobit".to_string()));
        extra_e.insert("method".to_string(), Cell::String("twostep".to_string()));
        extra_e.insert("chi2_exog".to_string(), Cell::Number(chi2_exog));
        extra_e.insert("p_exog".to_string(), Cell::Number(chi2_sf(chi2_exog, 1.0)));
        extra_e.insert("endog".to_string(), Cell::String(endog_name));
        extra_e.insert("exog".to_string(), Cell::String(names[1..px - 1].iter().chain(inst_names.iter()).cloned().collect::<Vec<_>>().join(" ")));
        return Ok(FittedRegression {
            kind: ModelKind::Probit,
            depvar_col,
            depvar_name,
            term_names: names,
            terms: Vec::new(),
            coefs: b_2s,
            ses,
            vcov: v_2s,
            noconstant: false,
            sample_mask,
            n_obs: n,
            df_m: px - 1,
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
            chi2: chi2_opt,
            r2_p: None,
            rank: px,
            vce,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        });
    }

    // Exact conditional MLE: [beta (px), pi (pz), athrho, lnsigma]
    let d_mle = px + pz + 2;
    let ar_idx = px + pz;
    let ls_idx = ar_idx + 1;
    let ln_2pi_half = 0.5 * (2.0 * std::f64::consts::PI).ln();
    let eval_ll = |th: &[f64]| -> f64 {
        let ar = th[ar_idx];
        let ls = th[ls_idx];
        if ar.abs() > 10.0 || ls.abs() > 15.0 { return f64::NEG_INFINITY; }
        let rho = ar.tanh();
        let sig = ls.exp();
        let omr2 = (1.0 / ar.cosh()).max(1e-12);
        let mut ll = 0.0;
        for i in 0..n {
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let zp: f64 = z_rows[i].iter().zip(&th[px..ar_idx]).map(|(a, b)| a * b).sum();
            let v = y2_v[i] - zp;
            let vs = v / sig;
            let arg = (xb + rho * vs) / omr2;
            let b_ll = if fractional {
                y1_v[i] * ln_normal_cdf(arg) + (1.0 - y1_v[i]) * ln_normal_cdf(-arg)
            } else {
                ln_normal_cdf(y1_v[i] * arg)
            };
            ll += b_ll - ln_2pi_half - ls - 0.5 * vs * vs;
        }
        ll
    };
    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let ar = th[ar_idx].clamp(-10.0, 10.0);
        let ls = th[ls_idx].clamp(-15.0, 15.0);
        let rho = ar.tanh();
        let sig = ls.exp();
        let ch = ar.cosh();
        let sh = ar.sinh();
        let mut sc = vec![vec![0.0; d_mle]; n];
        for i in 0..n {
            let xb: f64 = x_rows[i].iter().zip(&th[..px]).map(|(a, b)| a * b).sum();
            let zp: f64 = z_rows[i].iter().zip(&th[px..ar_idx]).map(|(a, b)| a * b).sum();
            let v = y2_v[i] - zp;
            let vs = v / sig;
            let arg = xb * ch + vs * sh;
            let im = if fractional {
                let y = y1_v[i];
                y * inv_mills(arg) - (1.0 - y) * inv_mills(-arg)
            } else {
                let q = y1_v[i];
                q * inv_mills(q * arg)
            };
            let d_xb = im * ch;
            let d_zp = -im * sh / sig + vs / sig;
            let d_ar = im * (xb * sh + vs * ch);
            let d_ls = -im * sh * vs - 1.0 + vs * vs;
            let _ = rho;
            for j in 0..px { sc[i][j] = d_xb * x_rows[i][j]; }
            for j in 0..pz { sc[i][px + j] = d_zp * z_rows[i][j]; }
            sc[i][ar_idx] = d_ar;
            sc[i][ls_idx] = d_ls;
        }
        sc
    };
    let mut init = vec![0.0; d_mle];
    init[px..px + pz].copy_from_slice(&pi0[..pz]);
    init[ls_idx] = sig0.ln();
    let (theta, ll, neg_h) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_mle];
            for r in &sc { for j in 0..d_mle { g[j] += r[j]; } }
            g
        },
        80,
    )?;
    let h_inv = invert_matrix(&neg_h)?;
    let vcov = if fractional || matches!(vce, VceMode::Robust) {
        let sc = eval_scores(&theta);
        let mut meat = vec![vec![0.0; d_mle]; d_mle];
        for r in &sc {
            for a in 0..d_mle {
                for b in 0..d_mle {
                    meat[a][b] += r[a] * r[b];
                }
            }
        }
        let scale = (n as f64) / ((n - 1).max(1) as f64);
        sandwich_matrix(&h_inv, &meat, scale)
    } else {
        h_inv
    };
    let ses = diag_sqrt(&vcov);
    let mut names = vec![endog_name.clone()];
    let exog_all: Vec<String> = exog_names.iter().chain(inst_names.iter()).cloned().collect();
    names.extend(exog_names);
    names.push("_cons".to_string());
    let mut full_names = names.clone();
    for j in 0..pz { full_names.push(format!("{endog_name}:z{j}")); }
    full_names.push("/athrho".to_string());
    full_names.push("/lnsigma".to_string());

    let ar = theta[ar_idx];
    let se_ar = ses[ar_idx];
    let chi2_exog = if se_ar > 0.0 && se_ar.is_finite() { (ar / se_ar).powi(2) } else { 0.0 };
    let mut r_m = vec![vec![0.0; d_mle]; px - 1];
    for (j, row) in r_m.iter_mut().enumerate() { row[j] = 1.0; }
    let chi2_opt = wald_stat(&theta, &vcov, &r_m, &vec![0.0; px - 1]).ok();

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String(if fractional { "ivfprobit" } else { "ivprobit" }.to_string()));
    extra_e.insert("method".to_string(), Cell::String("mle".to_string()));
    extra_e.insert("px".to_string(), Cell::Number(px as f64));
    extra_e.insert("pz".to_string(), Cell::Number(pz as f64));
    extra_e.insert("chi2_exog".to_string(), Cell::Number(chi2_exog));
    extra_e.insert("p_exog".to_string(), Cell::Number(chi2_sf(chi2_exog, 1.0)));
    extra_e.insert("endog".to_string(), Cell::String(endog_name));
    extra_e.insert("exog".to_string(), Cell::String(exog_all.join(" ")));
    extra_e.insert("x_vars".to_string(), Cell::String(names[..px - 1].join(" ")));
    extra_e.insert("rho".to_string(), Cell::Number(ar.tanh()));
    extra_e.insert("sigma".to_string(), Cell::Number(theta[ls_idx].exp()));

    Ok(FittedRegression {
        kind: ModelKind::Probit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: Vec::new(),
        coefs: theta,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m: px - 1,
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
        chi2: chi2_opt,
        r2_p: None,
        rank: d_mle,
        vce,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}
