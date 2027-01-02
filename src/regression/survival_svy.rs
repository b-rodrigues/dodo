use super::*;


/// Survey-weighted Taylor-linearized OLS regression (`svy: regress`) following
/// Stata `[SVY] svy: regress` (stratified PSU cluster-robust linearization).
#[allow(clippy::needless_range_loop)]
#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
pub fn fit_svy_regress(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    subpop_mask: Option<&[bool]>,
    psu_var: Option<&str>,
    strata_var: Option<&str>,
    pweight_var: Option<&str>,
) -> Result<(FittedRegression, usize, usize, f64), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let psu_col = match psu_var {
        Some(v) if v != "_n" => Some(dataset.column_index(v)?),
        _ => None,
    };
    let strata_col = match strata_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let pw_col = match pweight_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| {
            let in_sub = subpop_mask.map(|sm| sm[i]).unwrap_or(true);
            if s && in_sub {
                Some(i)
            } else {
                None
            }
        })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();
    let p = k + 1;

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut w_raw: Vec<f64> = Vec::new();
    let mut in_sub_raw: Vec<bool> = Vec::new();
    let mut strat_keys: Vec<String> = Vec::new();
    let mut psu_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let wv = if let Some(wc) = pw_col {
            match cells[wc].as_number() {
                Some(w) if w > 0.0 => w,
                _ => continue,
            }
        } else {
            1.0
        };
        if let Some(sc) = strata_col {
            if cells[sc].is_missing() {
                continue;
            }
        }
        if let Some(pc) = psu_col {
            if cells[pc].is_missing() {
                continue;
            }
        }
        let is_sub = subpop_mask.map(|sm| sm[r]).unwrap_or(true);
        let (yv, xrow) = if is_sub {
            let Some(yv) = cells[depvar_col].as_number() else {
                continue;
            };
            let mut xrow = Vec::with_capacity(p);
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
            xrow.push(1.0);
            (yv, xrow)
        } else {
            (0.0, vec![0.0; p])
        };
        sample_mask[r] = true;
        y_raw.push(yv);
        x_raw.push(xrow);
        w_raw.push(wv);
        in_sub_raw.push(is_sub);
        strat_keys.push(
            strata_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| "1".to_string()),
        );
        psu_keys.push(
            psu_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| r.to_string()),
        );
    }
    let n = y_raw.len();
    let n_sub = in_sub_raw.iter().filter(|&&b| b).count();
    if n_sub <= p {
        return Err("insufficient observations for svy: regress".to_string());
    }
    let pop_size: f64 = w_raw.iter().sum();
    let subpop_size: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i])
        .sum();

    // WLS via sqrt(w) scaling on subpopulation rows
    let mut x_w = Vec::with_capacity(n_sub);
    let mut y_w = Vec::with_capacity(n_sub);
    for i in 0..n {
        if !in_sub_raw[i] {
            continue;
        }
        let sw = w_raw[i].sqrt();
        y_w.push(y_raw[i] * sw);
        x_w.push(x_raw[i].iter().map(|&v| v * sw).collect::<Vec<f64>>());
    }
    let (coefs, r_mat, rank) = solve_ols_qr(x_w, y_w);
    let bread = compute_xtx_inv(&r_mat, p);

    let y_mean_w: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i] * y_raw[i])
        .sum::<f64>()
        / subpop_size;
    let mut rss_w = 0.0;
    let mut tss_w = 0.0;
    let mut resids = vec![0.0; n];
    for i in 0..n {
        if !in_sub_raw[i] {
            continue;
        }
        let yhat: f64 = (0..p).map(|j| x_raw[i][j] * coefs[j]).sum();
        let e = y_raw[i] - yhat;
        resids[i] = e;
        rss_w += w_raw[i] * e * e;
        tss_w += w_raw[i] * (y_raw[i] - y_mean_w).powi(2);
    }
    let r2 = if tss_w > 0.0 { 1.0 - rss_w / tss_w } else { 0.0 };

    // Taylor-linearized stratified PSU variance (all strata/PSUs retained; zero score outside subpop)
    let mut strata_psus: HashMap<String, HashMap<String, Vec<f64>>> = HashMap::new();
    for i in 0..n {
        let psu_map = strata_psus.entry(strat_keys[i].clone()).or_default();
        let z = psu_map
            .entry(psu_keys[i].clone())
            .or_insert_with(|| vec![0.0; p]);
        if in_sub_raw[i] {
            let we = w_raw[i] * resids[i];
            for j in 0..p {
                z[j] += we * x_raw[i][j];
            }
        }
    }
    let n_strata = strata_psus.len();
    let n_psu: usize = strata_psus.values().map(|m| m.len()).sum();
    let df_r = n_psu.saturating_sub(n_strata).max(1);

    let mut meat = vec![vec![0.0; p]; p];
    for psu_map in strata_psus.values() {
        let n_h = psu_map.len();
        if n_h < 2 {
            continue;
        }
        let mut z_bar = vec![0.0; p];
        for z in psu_map.values() {
            for j in 0..p {
                z_bar[j] += z[j];
            }
        }
        for v in &mut z_bar {
            *v /= n_h as f64;
        }
        let mult = (n_h as f64) / ((n_h - 1) as f64);
        for z in psu_map.values() {
            for a in 0..p {
                let da = z[a] - z_bar[a];
                for b in 0..p {
                    meat[a][b] += mult * da * (z[b] - z_bar[b]);
                }
            }
        }
    }
    let vcov = sandwich_matrix(&bread, &meat, 1.0);
    let ses = diag_sqrt(&vcov);

    let df_m = rank.saturating_sub(1);
    let f_stat = if df_m > 0 {
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        // Stata svy adjusted Wald F = (df_r - df_m + 1) / (df_r * df_m) * W
        wald_stat(&coefs, &vcov, &r_ident, &q_zero).ok().map(|w| {
            let num = (df_r as f64) - (df_m as f64) + 1.0;
            if num > 0.0 {
                w * num / ((df_r as f64) * (df_m as f64))
            } else {
                w / (df_m as f64)
            }
        })
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_strata".to_string(), Cell::Number(n_strata as f64));
    extra_e.insert("N_psu".to_string(), Cell::Number(n_psu as f64));
    extra_e.insert("N_pop".to_string(), Cell::Number(pop_size));
    extra_e.insert("df_r".to_string(), Cell::Number(df_r as f64));
    if let Some(f) = f_stat {
        extra_e.insert("F".to_string(), Cell::Number(f));
    }
    if subpop_mask.is_some() {
        extra_e.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
        extra_e.insert("N_subpop".to_string(), Cell::Number(subpop_size));
    }

    let fitted = FittedRegression {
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
        df_r,
        df_a: None,
        absvar: None,
        mss: tss_w - rss_w,
        rss: rss_w,
        r2,
        r2_a: r2,
        rmse: (rss_w / subpop_size).sqrt(),
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce: VceMode::Robust,
        n_clust: Some(n_psu),
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_strata, n_psu, pop_size))
}

#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
pub fn fit_svy_mle(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    subpop_mask: Option<&[bool]>,
    kind: ModelKind,
    psu_var: Option<&str>,
    strata_var: Option<&str>,
    pweight_var: Option<&str>,
) -> Result<(FittedRegression, usize, usize, f64, usize, f64), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let psu_col = match psu_var {
        Some(v) if v != "_n" => Some(dataset.column_index(v)?),
        _ => None,
    };
    let strata_col = match strata_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let pw_col = match pweight_var {
        Some(v) => Some(dataset.column_index(v)?),
        None => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| {
            let in_sub = subpop_mask.map(|sm| sm[i]).unwrap_or(true);
            if s && in_sub {
                Some(i)
            } else {
                None
            }
        })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &sel_rows)?;
    let k = terms.len();
    let p = k + 1;

    let mut sample_mask = vec![false; dataset.row_count()];
    let mut y_raw: Vec<f64> = Vec::new();
    let mut x_raw: Vec<Vec<f64>> = Vec::new();
    let mut w_raw: Vec<f64> = Vec::new();
    let mut in_sub_raw: Vec<bool> = Vec::new();
    let mut strat_keys: Vec<String> = Vec::new();
    let mut psu_keys: Vec<String> = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let wv = if let Some(wc) = pw_col {
            match cells[wc].as_number() {
                Some(w) if w > 0.0 => w,
                _ => continue,
            }
        } else {
            1.0
        };
        if let Some(sc) = strata_col {
            if cells[sc].is_missing() {
                continue;
            }
        }
        if let Some(pc) = psu_col {
            if cells[pc].is_missing() {
                continue;
            }
        }
        let is_sub = subpop_mask.map(|sm| sm[r]).unwrap_or(true);
        let (yv, xrow) = if is_sub {
            let Some(raw_y) = cells[depvar_col].as_number() else {
                continue;
            };
            let yv = match kind {
                ModelKind::Logit | ModelKind::Probit => {
                    if raw_y != 0.0 { 1.0 } else { 0.0 }
                }
                ModelKind::Poisson => {
                    if raw_y < 0.0 {
                        continue;
                    }
                    raw_y
                }
                _ => raw_y,
            };
            let mut xrow = Vec::with_capacity(p);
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
            xrow.push(1.0);
            (yv, xrow)
        } else {
            (0.0, vec![0.0; p])
        };
        sample_mask[r] = true;
        y_raw.push(yv);
        x_raw.push(xrow);
        w_raw.push(wv);
        in_sub_raw.push(is_sub);
        strat_keys.push(
            strata_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| "1".to_string()),
        );
        psu_keys.push(
            psu_col
                .map(|c| cell_key_string(&cells[c]))
                .unwrap_or_else(|| r.to_string()),
        );
    }

    let n = y_raw.len();
    let n_sub = in_sub_raw.iter().filter(|&&b| b).count();
    if n_sub <= p {
        return Err("insufficient observations for svy estimation".to_string());
    }
    let pop_size: f64 = w_raw.iter().sum();
    let subpop_size: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i])
        .sum();

    let mut beta = vec![0.0; p];
    // Initialize intercept to weighted mean link
    let ybar_w: f64 = (0..n)
        .filter(|&i| in_sub_raw[i])
        .map(|i| w_raw[i] * y_raw[i])
        .sum::<f64>()
        / subpop_size;
    beta[p - 1] = match kind {
        ModelKind::Logit => {
            let c = ybar_w.clamp(1e-6, 1.0 - 1e-6);
            (c / (1.0 - c)).ln()
        }
        ModelKind::Probit => 0.0,
        ModelKind::Poisson => ybar_w.max(1e-6).ln(),
        _ => 0.0,
    };

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            if !in_sub_raw[i] {
                continue;
            }
            let eta: f64 = (0..p).map(|j| x_raw[i][j] * b[j]).sum();
            let y = y_raw[i];
            let w = w_raw[i];
            match kind {
                ModelKind::Logit => {
                    let prob = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                    let pc = prob.clamp(1e-15, 1.0 - 1e-15);
                    ll += w * (y * pc.ln() + (1.0 - y) * (1.0 - pc).ln());
                }
                ModelKind::Probit => {
                    let prob = normal_cdf(eta.clamp(-8.0, 8.0)).clamp(1e-15, 1.0 - 1e-15);
                    ll += w * (y * prob.ln() + (1.0 - y) * (1.0 - prob).ln());
                }
                ModelKind::Poisson => {
                    let ec = eta.clamp(-30.0, 30.0);
                    ll += w * (y * ec - ec.exp());
                }
                _ => {}
            }
        }
        ll
    };

    let mut cur_ll = eval_ll(&beta);
    for _iter in 0..50 {
        let mut grad = vec![0.0; p];
        let mut hess = vec![vec![0.0; p]; p];
        for i in 0..n {
            if !in_sub_raw[i] {
                continue;
            }
            let eta: f64 = (0..p).map(|j| x_raw[i][j] * beta[j]).sum();
            let y = y_raw[i];
            let w = w_raw[i];
            let (u, h_w) = match kind {
                ModelKind::Logit => {
                    let prob = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                    (w * (y - prob), w * (prob * (1.0 - prob)).max(1e-12))
                }
                ModelKind::Probit => {
                    let ec = eta.clamp(-8.0, 8.0);
                    let prob = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
                    let phi = normal_pdf(ec);
                    let (u_val, hw_val) = if y > 0.5 {
                        let r = phi / prob;
                        (w * r, w * (r * (ec + r)).max(1e-12))
                    } else {
                        let r = phi / (1.0 - prob);
                        (-w * r, w * (r * (-ec + r)).max(1e-12))
                    };
                    (u_val, hw_val)
                }
                ModelKind::Poisson => {
                    let mu = eta.clamp(-30.0, 30.0).exp();
                    (w * (y - mu), w * mu.max(1e-12))
                }
                _ => (0.0, 1.0),
            };
            for a in 0..p {
                grad[a] += u * x_raw[i][a];
                let hxa = h_w * x_raw[i][a];
                for b in 0..p {
                    hess[a][b] += hxa * x_raw[i][b];
                }
            }
        }
        let Ok(step) = solve_linear_system(&hess, &grad) else {
            break;
        };
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..20 {
            let cand: Vec<f64> = (0..p).map(|j| beta[j] + alpha * step[j]).collect();
            let cand_ll = eval_ll(&cand);
            if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-10 {
                beta = cand;
                cur_ll = cand_ll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || max_step * alpha < 1e-11 {
            break;
        }
    }

    // Final OIM negative Hessian (bread = H^{-1}) and observation scores u_i
    let mut hess = vec![vec![0.0; p]; p];
    let mut scores = vec![0.0; n];
    for i in 0..n {
        if !in_sub_raw[i] {
            continue;
        }
        let eta: f64 = (0..p).map(|j| x_raw[i][j] * beta[j]).sum();
        let y = y_raw[i];
        let w = w_raw[i];
        let (u, h_w) = match kind {
            ModelKind::Logit => {
                let prob = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                (w * (y - prob), w * prob * (1.0 - prob))
            }
            ModelKind::Probit => {
                let ec = eta.clamp(-8.0, 8.0);
                let prob = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
                let phi = normal_pdf(ec);
                if y > 0.5 {
                    let r = phi / prob;
                    (w * r, w * r * (ec + r))
                } else {
                    let r = phi / (1.0 - prob);
                    (-w * r, w * r * (-ec + r))
                }
            }
            ModelKind::Poisson => {
                let mu = eta.clamp(-30.0, 30.0).exp();
                (w * (y - mu), w * mu)
            }
            _ => (0.0, 1.0),
        };
        scores[i] = u;
        for a in 0..p {
            let hxa = h_w * x_raw[i][a];
            for b in 0..p {
                hess[a][b] += hxa * x_raw[i][b];
            }
        }
    }
    let bread = invert_matrix(&hess)?;

    // Taylor-linearized stratified PSU variance
    let mut strata_psus: HashMap<String, HashMap<String, Vec<f64>>> = HashMap::new();
    for i in 0..n {
        let psu_map = strata_psus.entry(strat_keys[i].clone()).or_default();
        let z = psu_map
            .entry(psu_keys[i].clone())
            .or_insert_with(|| vec![0.0; p]);
        if in_sub_raw[i] {
            let u = scores[i];
            for j in 0..p {
                z[j] += u * x_raw[i][j];
            }
        }
    }
    let n_strata = strata_psus.len();
    let n_psu: usize = strata_psus.values().map(|m| m.len()).sum();
    let df_r = n_psu.saturating_sub(n_strata).max(1);

    let mut meat = vec![vec![0.0; p]; p];
    for psu_map in strata_psus.values() {
        let n_h = psu_map.len();
        if n_h < 2 {
            continue;
        }
        let mut z_bar = vec![0.0; p];
        for z in psu_map.values() {
            for j in 0..p {
                z_bar[j] += z[j];
            }
        }
        for v in &mut z_bar {
            *v /= n_h as f64;
        }
        let mult = (n_h as f64) / ((n_h - 1) as f64);
        for z in psu_map.values() {
            for a in 0..p {
                let da = z[a] - z_bar[a];
                for b in 0..p {
                    meat[a][b] += mult * da * (z[b] - z_bar[b]);
                }
            }
        }
    }
    let vcov = sandwich_matrix(&bread, &meat, 1.0);
    let ses = diag_sqrt(&vcov);

    let df_m = k;
    let f_stat = if df_m > 0 {
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        wald_stat(&beta, &vcov, &r_ident, &q_zero).ok().map(|w| {
            let num = (df_r as f64) - (df_m as f64) + 1.0;
            if num > 0.0 {
                w * num / ((df_r as f64) * (df_m as f64))
            } else {
                w / (df_m as f64)
            }
        })
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("N_strata".to_string(), Cell::Number(n_strata as f64));
    extra_e.insert("N_psu".to_string(), Cell::Number(n_psu as f64));
    extra_e.insert("N_pop".to_string(), Cell::Number(pop_size));
    extra_e.insert("df_r".to_string(), Cell::Number(df_r as f64));
    if let Some(f) = f_stat {
        extra_e.insert("F".to_string(), Cell::Number(f));
    }
    if subpop_mask.is_some() {
        extra_e.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
        extra_e.insert("N_subpop".to_string(), Cell::Number(subpop_size));
    }

    let fitted = FittedRegression {
        kind,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: p,
        vce: VceMode::Robust,
        n_clust: Some(n_psu),
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };
    Ok((fitted, n_strata, n_psu, pop_size, n_sub, subpop_size))
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_stcox(
    dataset: &Dataset,
    t_col: usize,
    t0_col: Option<usize>,
    d_col: usize,
    st_col: Option<usize>,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    efron: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p = terms.len();
    if p == 0 {
        return Err("stcox requires at least one covariate".to_string());
    }

    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut t_vec: Vec<f64> = Vec::new();
    let mut t0_vec: Vec<f64> = Vec::new();
    let mut d_vec: Vec<bool> = Vec::new();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        if let Some(sc) = st_col {
            if cells[sc].as_number().unwrap_or(0.0) == 0.0 {
                continue;
            }
        }
        let Some(tv) = cells[t_col].as_number() else {
            continue;
        };
        let t0v = if let Some(c0) = t0_col {
            cells[c0].as_number().unwrap_or(0.0)
        } else {
            0.0
        };
        if tv <= t0v {
            continue;
        }
        let Some(dv) = cells[d_col].as_number() else {
            continue;
        };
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
        x.push(xrow);
        t_vec.push(tv);
        t0_vec.push(t0v);
        d_vec.push(dv != 0.0);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    let n_fail = d_vec.iter().filter(|&&f| f).count();
    if n < 2 || n_fail == 0 {
        return Err("stcox: insufficient observations or no failures".to_string());
    }
    let total_risk: f64 = t_vec.iter().zip(&t0_vec).map(|(t, t0)| t - t0).sum();

    let mut fail_times: Vec<f64> = Vec::new();
    for i in 0..n {
        if d_vec[i] && !fail_times.iter().any(|&ft| (ft - t_vec[i]).abs() < 1e-12) {
            fail_times.push(t_vec[i]);
        }
    }
    fail_times.sort_by(|a, b| a.total_cmp(b));

    let mut events_at: Vec<Vec<usize>> = Vec::with_capacity(fail_times.len());
    let mut risk_at: Vec<Vec<usize>> = Vec::with_capacity(fail_times.len());
    for &ft in &fail_times {
        let ev: Vec<usize> = (0..n)
            .filter(|&i| d_vec[i] && (t_vec[i] - ft).abs() < 1e-12)
            .collect();
        let rk: Vec<usize> = (0..n)
            .filter(|&i| t0_vec[i] < ft && t_vec[i] >= ft - 1e-12)
            .collect();
        events_at.push(ev);
        risk_at.push(rk);
    }

    // Detect collinear covariates via QR so redundant interaction/indicator columns are omitted
    // cleanly (setting beta=0 and V=0 for omitted columns, matching Stata stcox).
    let (_, r_coll, _) = solve_ols_qr(x.clone(), vec![0.0; n]);
    let active_cols: Vec<usize> = (0..p)
        .filter(|&j| r_coll[j][j].abs() > 1e-10)
        .collect();
    let k_act = active_cols.len();
    if k_act == 0 {
        return Err("stcox: all covariates are collinear".to_string());
    }
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let eval_cox_ll = |b: &[f64]| -> f64 {
        let mut ex = vec![0.0; n];
        let mut eta = vec![0.0; n];
        for i in 0..n {
            let mut e = 0.0;
            for j in 0..k_act {
                e += x_sub[i][j] * b[j];
            }
            if e.abs() > 40.0 {
                return f64::NEG_INFINITY;
            }
            eta[i] = e;
            ex[i] = e.exp();
        }
        let mut ll = 0.0;
        for k in 0..fail_times.len() {
            let ev = &events_at[k];
            let rk = &risk_at[k];
            let dk = ev.len();
            let sum_r: f64 = rk.iter().map(|&i| ex[i]).sum();
            let sum_d: f64 = ev.iter().map(|&i| ex[i]).sum();
            for &i in ev {
                ll += eta[i];
            }
            if !efron || dk == 1 {
                ll -= (dk as f64) * sum_r.ln();
            } else {
                for l in 0..dk {
                    let denom = sum_r - ((l as f64) / (dk as f64)) * sum_d;
                    if denom <= 0.0 {
                        return f64::NEG_INFINITY;
                    }
                    ll -= denom.ln();
                }
            }
        }
        ll
    };

    let eval_cox_grad_hess = |b: &[f64]| -> (Vec<f64>, Vec<Vec<f64>>) {
        let mut ex = vec![0.0; n];
        for i in 0..n {
            let mut e = 0.0;
            for j in 0..k_act {
                e += x_sub[i][j] * b[j];
            }
            ex[i] = e.clamp(-40.0, 40.0).exp();
        }
        let mut grad = vec![0.0; k_act];
        let mut hess = vec![vec![0.0; k_act]; k_act];
        for k in 0..fail_times.len() {
            let ev = &events_at[k];
            let rk = &risk_at[k];
            let dk = ev.len();

            let mut s0_r = 0.0;
            let mut s1_r = vec![0.0; k_act];
            let mut s2_r = vec![vec![0.0; k_act]; k_act];
            for &i in rk {
                let w = ex[i];
                s0_r += w;
                for j in 0..k_act {
                    let wx = w * x_sub[i][j];
                    s1_r[j] += wx;
                    for m in j..k_act {
                        s2_r[j][m] += wx * x_sub[i][m];
                    }
                }
            }
            for &i in ev {
                for j in 0..k_act {
                    grad[j] += x_sub[i][j];
                }
            }
            if !efron || dk == 1 {
                let d_f = dk as f64;
                for j in 0..k_act {
                    let xbar_j = s1_r[j] / s0_r;
                    grad[j] -= d_f * xbar_j;
                    for m in j..k_act {
                        let xbar_m = s1_r[m] / s0_r;
                        hess[j][m] += d_f * (s2_r[j][m] / s0_r - xbar_j * xbar_m);
                    }
                }
            } else {
                let mut s0_d = 0.0;
                let mut s1_d = vec![0.0; k_act];
                let mut s2_d = vec![vec![0.0; k_act]; k_act];
                for &i in ev {
                    let w = ex[i];
                    s0_d += w;
                    for j in 0..k_act {
                        let wx = w * x_sub[i][j];
                        s1_d[j] += wx;
                        for m in j..k_act {
                            s2_d[j][m] += wx * x_sub[i][m];
                        }
                    }
                }
                for l in 0..dk {
                    let frac = (l as f64) / (dk as f64);
                    let s0 = s0_r - frac * s0_d;
                    for j in 0..k_act {
                        let xbar_j = (s1_r[j] - frac * s1_d[j]) / s0;
                        grad[j] -= xbar_j;
                        for m in j..k_act {
                            let xbar_m = (s1_r[m] - frac * s1_d[m]) / s0;
                            let s2_jm = s2_r[j][m] - frac * s2_d[j][m];
                            hess[j][m] += s2_jm / s0 - xbar_j * xbar_m;
                        }
                    }
                }
            }
        }
        for j in 0..k_act {
            for m in 0..j {
                hess[j][m] = hess[m][j];
            }
        }
        (grad, hess)
    };

    let ll_0 = eval_cox_ll(&vec![0.0; k_act]);
    let mut beta_sub = vec![0.0; k_act];
    let mut current_ll = ll_0;
    for _iter in 0..60 {
        let (grad, hess) = eval_cox_grad_hess(&beta_sub);
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = 1.0;
        let mut next_b = beta_sub.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..k_act {
                next_b[j] = beta_sub[j] + alpha * step[j];
            }
            let cand = eval_cox_ll(&next_b);
            if cand.is_finite() && cand >= current_ll - 1e-12 {
                next_ll = cand;
                break;
            }
            alpha *= 0.5;
        }
        let diff = (next_ll - current_ll).abs();
        beta_sub = next_b;
        current_ll = next_ll;
        if max_step * alpha < 1e-10 || diff < 1e-12 {
            break;
        }
    }

    let (_, final_hess) = eval_cox_grad_hess(&beta_sub);
    let bread_sub = invert_matrix(&final_hess)?;
    let mut beta = vec![0.0; p];
    let mut bread = vec![vec![0.0; p]; p];
    for (ai, &oi) in active_cols.iter().enumerate() {
        beta[oi] = beta_sub[ai];
        for (aj, &oj) in active_cols.iter().enumerate() {
            bread[oi][oj] = bread_sub[ai][aj];
        }
    }

    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let ex: Vec<f64> = (0..n)
                .map(|i| {
                    x[i].iter()
                        .zip(&beta)
                        .map(|(a, b)| a * b)
                        .sum::<f64>()
                        .clamp(-40.0, 40.0)
                        .exp()
                })
                .collect();
            let mut score_res = vec![vec![0.0; p]; n];
            for k in 0..fail_times.len() {
                let ev = &events_at[k];
                let rk = &risk_at[k];
                let dk = ev.len() as f64;
                let mut s0 = 0.0;
                let mut s1 = vec![0.0; p];
                for &i in rk {
                    s0 += ex[i];
                    for j in 0..p {
                        s1[j] += ex[i] * x[i][j];
                    }
                }
                let xbar: Vec<f64> = s1.iter().map(|&v| v / s0).collect();
                for &i in ev {
                    for j in 0..p {
                        score_res[i][j] += x[i][j] - xbar[j];
                    }
                }
                for &i in rk {
                    let dh = dk * ex[i] / s0;
                    for j in 0..p {
                        score_res[i][j] -= dh * (x[i][j] - xbar[j]);
                    }
                }
            }
            if matches!(vce, VceMode::Robust) {
                let mut meat = vec![vec![0.0; p]; p];
                for s in &score_res {
                    for j in 0..p {
                        for m in 0..p {
                            meat[j][m] += s[j] * s[m];
                        }
                    }
                }
                (sandwich_matrix(&bread, &meat, 1.0), None)
            } else {
                let ccol = cluster_col.unwrap();
                let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
                for (i, &row_idx) in est_rows.iter().enumerate() {
                    let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                    let sc = cscores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                    for j in 0..p {
                        sc[j] += score_res[i][j];
                    }
                }
                let g = cscores.len();
                let mut meat = vec![vec![0.0; p]; p];
                for u in cscores.values() {
                    for j in 0..p {
                        for m in 0..p {
                            meat[j][m] += u[j] * u[m];
                        }
                    }
                }
                let scale = (g as f64) / ((g.saturating_sub(1).max(1)) as f64);
                (sandwich_matrix(&bread, &meat, scale), Some(g))
            }
        }
    };

    let ses = diag_sqrt(&vcov);
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let mut extra_e = HashMap::new();
    extra_e.insert("N_fail".to_string(), Cell::Number(n_fail as f64));
    extra_e.insert("risk".to_string(), Cell::Number(total_risk));
    extra_e.insert(
        "ties".to_string(),
        Cell::String(if efron { "efron" } else { "breslow" }.to_string()),
    );

    Ok(FittedRegression {
        kind: ModelKind::Stcox,
        depvar_col: t_col,
        depvar_name: "_t".to_string(),
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: k_act,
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
        r2_p: None,
        rank: k_act,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}
