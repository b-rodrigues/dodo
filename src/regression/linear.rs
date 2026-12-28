use super::*;


pub fn fit_ols(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    weight: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    fit_ols_with_hascons(dataset, depvar, rhs_tokens, mask, noconstant, false, vce, weight)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_ols_with_hascons(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    hascons: bool,
    vce: VceMode,
    weight: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let effective_vce = match (&weight, vce) {
        (Some(WeightSpec { kind: WeightKind::PWeight, .. }), VceMode::Ols) => VceMode::Robust,
        (_, v) => v,
    };
    let cluster_cols: Vec<usize> = match &effective_vce {
        VceMode::Cluster(cvar) => {
            let mut cols = Vec::new();
            for name in cvar.split_whitespace() {
                cols.push(dataset.column_index(name)?);
            }
            cols
        }
        _ => Vec::new(),
    };

    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut raw_weights = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() {
            continue;
        }
        if cluster_cols.iter().any(|&ccol| row[ccol].is_missing()) {
            continue;
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        let w = if let Some(ws) = weight {
            let Some(wv) = row[ws.col].as_number() else {
                continue;
            };
            if wv == 0.0 {
                continue;
            }
            if wv < 0.0 {
                return Err("weights must be strictly positive".to_string());
            }
            if ws.kind == WeightKind::FWeight && (wv.fract()).abs() > 1e-12 {
                return Err("fweight must be positive integers".to_string());
            }
            wv
        } else {
            1.0
        };
        est_rows.push(row_idx);
        raw_weights.push(w);
        sample_mask[row_idx] = true;
    }

    let n_rows = est_rows.len();
    if n_rows == 0 {
        return Err("no observations".to_string());
    }

    let (term_names, terms) =
        expand_rhs_design_with_cons(dataset, rhs_tokens, &est_rows, !noconstant && !hascons)?;

    // Normalize weights according to weight kind.
    let (eff_n, norm_w): (usize, Vec<f64>) = match weight.map(|w| w.kind) {
        None => (n_rows, vec![1.0; n_rows]),
        Some(WeightKind::AWeight) => {
            let sum_w: f64 = raw_weights.iter().sum();
            let scale = (n_rows as f64) / sum_w;
            (n_rows, raw_weights.iter().map(|&w| w * scale).collect())
        }
        Some(WeightKind::FWeight) => {
            let sum_w: f64 = raw_weights.iter().sum();
            (sum_w.round() as usize, raw_weights.clone())
        }
        Some(WeightKind::PWeight) | Some(WeightKind::IWeight) => (n_rows, raw_weights.clone()),
    };

    // For `hascons`, test whether the constant vector lies in the column span of RHS.
    let mut hascons_false = false;
    let mut eff_noconstant = noconstant;
    let mut centered_anova = !noconstant;
    if hascons && !noconstant {
        centered_anova = true;
        if terms.is_empty() {
            hascons_false = true;
            eff_noconstant = false;
        } else {
            let p_rhs = terms.len();
            let mut a_chk = vec![vec![0.0_f64; p_rhs]; n_rows];
            let mut ones_w = vec![0.0_f64; n_rows];
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let row = &dataset.rows[row_idx];
                let sw = norm_w[i].sqrt();
                ones_w[i] = sw;
                for (j, term) in terms.iter().enumerate() {
                    a_chk[i][j] = term.eval(row).unwrap() * sw;
                }
            }
            let (c_hat, _, _) = solve_ols_qr(a_chk.clone(), ones_w.clone());
            let mut res_sq = 0.0_f64;
            let mut tot_sq = 0.0_f64;
            for i in 0..n_rows {
                let pred: f64 = (0..p_rhs).map(|j| a_chk[i][j] * c_hat[j]).sum();
                let diff = ones_w[i] - pred;
                res_sq += diff * diff;
                tot_sq += ones_w[i] * ones_w[i];
            }
            if res_sq.sqrt() <= 1e-8 * tot_sq.sqrt().max(1.0) {
                eff_noconstant = true;
            } else {
                hascons_false = true;
                eff_noconstant = false;
            }
        }
    }
    let noconstant = eff_noconstant;

    let p = terms.len() + if noconstant { 0 } else { 1 };
    if p == 0 {
        return Err("regress requires at least one regressor or constant".to_string());
    }

    if eff_n == 0 {
        return Err("insufficient observations".to_string());
    }

    // Build unweighted design matrix A and response y, and sqrt(w)-scaled versions for QR.
    let mut a = vec![vec![0.0_f64; p]; n_rows];
    let mut y = vec![0.0_f64; n_rows];
    let mut a_w = vec![vec![0.0_f64; p]; n_rows];
    let mut y_w = vec![0.0_f64; n_rows];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        let sw = norm_w[i].sqrt();
        y[i] = row[depvar_col].as_number().unwrap();
        y_w[i] = y[i] * sw;
        for (j, term) in terms.iter().enumerate() {
            let xij = term.eval(row).unwrap();
            a[i][j] = xij;
            a_w[i][j] = xij * sw;
        }
        if !noconstant {
            a[i][p - 1] = 1.0;
            a_w[i][p - 1] = sw;
        }
    }

    // Place `_cons` first during QR collinearity detection so redundant regressors
    // (e.g. `x = race`) are omitted rather than the intercept, matching Stata.
    let col_order: Vec<usize> = if !noconstant {
        let mut ord = Vec::with_capacity(p);
        ord.push(p - 1);
        ord.extend(0..(p - 1));
        ord
    } else {
        (0..p).collect()
    };
    let a_w_ord: Vec<Vec<f64>> = a_w
        .iter()
        .map(|row| col_order.iter().map(|&c| row[c]).collect())
        .collect();
    let (coefs_ord, r_ord, rank) = solve_ols_qr(a_w_ord, y_w);
    let mut coefs = vec![0.0_f64; p];
    let mut collin_notes: Vec<String> = Vec::new();
    for (pos, &orig_c) in col_order.iter().enumerate() {
        coefs[orig_c] = coefs_ord[pos];
        if r_ord[pos][pos] == 0.0 && orig_c < term_names.len() {
            collin_notes.push(format!("note: {} omitted because of collinearity.", term_names[orig_c]));
        }
    }
    let xtx_inv_ord = compute_xtx_inv(&r_ord, p);
    let mut xtx_inv = vec![vec![0.0_f64; p]; p];
    for (pa, &ca) in col_order.iter().enumerate() {
        for (pb, &cb) in col_order.iter().enumerate() {
            xtx_inv[ca][cb] = xtx_inv_ord[pa][pb];
        }
    }

    let sum_w: f64 = norm_w.iter().sum();
    let y_mean = y.iter().zip(&norm_w).map(|(&yi, &wi)| yi * wi).sum::<f64>() / sum_w;
    let mut rss = 0.0;
    let mut tss = 0.0;
    let mut resids = Vec::with_capacity(n_rows);
    for i in 0..n_rows {
        let mut xb = 0.0;
        for j in 0..p {
            xb += a[i][j] * coefs[j];
        }
        let resid = y[i] - xb;
        resids.push(resid);
        rss += norm_w[i] * resid * resid;
        if !centered_anova {
            tss += norm_w[i] * y[i] * y[i];
        } else {
            let dy = y[i] - y_mean;
            tss += norm_w[i] * dy * dy;
        }
    }
    let mss = (tss - rss).max(0.0);
    let df_m = if !centered_anova { rank } else { rank.saturating_sub(1) };
    let df_r = eff_n.saturating_sub(rank);
    let r2 = if tss > 0.0 { mss / tss } else { 0.0 };
    let r2_a = if df_r > 0 {
        let denom_df = if !centered_anova { eff_n } else { eff_n.saturating_sub(1) };
        if denom_df > 0 {
            1.0 - (1.0 - r2) * (denom_df as f64) / (df_r as f64)
        } else {
            r2
        }
    } else {
        f64::NAN
    };
    let rmse = if df_r > 0 {
        (rss / (df_r as f64)).sqrt()
    } else {
        0.0
    };
    let f_stat = if df_m > 0 && df_r > 0 && rss > 0.0 {
        Some((mss / (df_m as f64)) / (rss / (df_r as f64)))
    } else {
        None
    };

    let mut cluster_comb_counts: Vec<(String, usize)> = Vec::new();
    let (vcov, ses, n_clust) = match &effective_vce {
        VceMode::Ols | VceMode::Oim => {
            let s2 = rmse * rmse;
            let vcov = scale_matrix(&xtx_inv, s2);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, None)
        }
        VceMode::Robust => {
            let scale = if df_r > 0 {
                (eff_n as f64) / (df_r as f64)
            } else {
                1.0
            };
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n_rows {
                let we = norm_w[i] * resids[i];
                let w2e2 = we * we;
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += w2e2 * a[i][j] * a[i][k];
                    }
                }
            }
            let vcov = sandwich_matrix(&xtx_inv, &meat, scale);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, None)
        }
        VceMode::Hc2 | VceMode::Hc3 => {
            let is_hc3 = matches!(effective_vce, VceMode::Hc3);
            let bread = &xtx_inv;
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n_rows {
                let mut h_i = 0.0;
                for j in 0..p {
                    let mut bj = 0.0;
                    for k in 0..p {
                        bj += bread[j][k] * a[i][k];
                    }
                    h_i += a[i][j] * bj;
                }
                h_i *= norm_w[i];
                let denom = (1.0 - h_i).max(1e-12);
                let we = norm_w[i] * resids[i];
                let factor = if is_hc3 {
                    (we * we) / (denom * denom)
                } else {
                    (we * we) / denom
                };
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += factor * a[i][j] * a[i][k];
                    }
                }
            }
            let vcov = sandwich_matrix(bread, &meat, 1.0);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, None)
        }
        VceMode::Cluster(_) => {
            let k_cl = cluster_cols.len();
            if k_cl == 0 || k_cl > 6 {
                return Err("vce(cluster) supports 1 to 6 cluster variables".to_string());
            }
            let bread = &xtx_inv;
            let mut total_meat = vec![vec![0.0; p]; p];
            let mut min_g = usize::MAX;
            for mask_bits in 1usize..(1usize << k_cl) {
                let subset: Vec<usize> = (0..k_cl)
                    .filter(|&b| (mask_bits & (1usize << b)) != 0)
                    .map(|b| cluster_cols[b])
                    .collect();
                let sign = if subset.len() % 2 == 1 { 1.0 } else { -1.0 };
                let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
                for (i, &row_idx) in est_rows.iter().enumerate() {
                    let ckey = if subset.len() == 1 {
                        cell_key_string(&dataset.rows[row_idx][subset[0]])
                    } else {
                        subset
                            .iter()
                            .map(|&c| cell_key_string(&dataset.rows[row_idx][c]))
                            .collect::<Vec<_>>()
                            .join("\x1f")
                    };
                    let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                    let we = norm_w[i] * resids[i];
                    for j in 0..p {
                        score[j] += we * a[i][j];
                    }
                }
                let g = cluster_scores.len();
                if g < 2 {
                    return Err("vce(cluster) requires at least 2 clusters".to_string());
                }
                if subset.len() == 1 {
                    min_g = min_g.min(g);
                }
                if k_cl >= 2 {
                    let comb_label = subset
                        .iter()
                        .map(|&c| dataset.variables[c].name.as_str())
                        .collect::<Vec<_>>()
                        .join("#");
                    cluster_comb_counts.push((comb_label, g));
                }
                let scale = if df_r > 0 {
                    ((g as f64) / ((g - 1) as f64)) * (((eff_n - 1) as f64) / (df_r as f64))
                } else {
                    1.0
                };
                for u in cluster_scores.values() {
                    for j in 0..p {
                        for k in 0..p {
                            total_meat[j][k] += sign * scale * u[j] * u[k];
                        }
                    }
                }
            }
            let vcov = sandwich_matrix(bread, &total_meat, 1.0);
            let ses = diag_sqrt(&vcov);
            (vcov, ses, Some(min_g))
        }
    };

    let reported_df_r = match n_clust {
        Some(g) if g >= 2 => g - 1,
        _ => df_r,
    };

    // For robust/HC2/HC3/cluster VCE, Stata reports the Wald F-statistic
    // F = (1 / df_m) * b_s' * V_ss^{-1} * b_s over non-constant, non-omitted terms.
    let f_stat = if matches!(effective_vce, VceMode::Ols | VceMode::Oim) {
        f_stat
    } else {
        let slope_idx: Vec<usize> = term_names
            .iter()
            .enumerate()
            .filter(|(j, name)| {
                (noconstant || name.as_str() != "_cons")
                    && ses.get(*j).copied().is_some_and(|s| s > 0.0 && s.is_finite())
            })
            .map(|(j, _)| j)
            .collect();
        let m = slope_idx.len();
        if m == 0 || reported_df_r == 0 {
            None
        } else {
            let sub_v: Vec<Vec<f64>> = slope_idx
                .iter()
                .map(|&i| slope_idx.iter().map(|&j| vcov[i][j]).collect())
                .collect();
            let sub_b: Vec<f64> = slope_idx.iter().map(|&i| coefs[i]).collect();
            invert_matrix(&sub_v).ok().map(|v_inv| {
                let mut q = 0.0;
                for i in 0..m {
                    for j in 0..m {
                        q += sub_b[i] * v_inv[i][j] * sub_b[j];
                    }
                }
                (q / (m as f64)).max(0.0)
            })
        }
    };

    let mut extra_e = HashMap::new();
    if !collin_notes.is_empty() {
        extra_e.insert("collin_notes".to_string(), Cell::String(collin_notes.join("\n")));
    }
    if hascons_false {
        extra_e.insert("hascons_false".to_string(), Cell::Number(1.0));
    }
    if !cluster_comb_counts.is_empty() {
        let ct = cluster_comb_counts
            .iter()
            .map(|(nm, cnt)| format!("{nm}={cnt}"))
            .collect::<Vec<_>>()
            .join(";");
        extra_e.insert("cluster_table".to_string(), Cell::String(ct));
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
        noconstant,
        sample_mask,
        n_obs: eff_n,
        df_m,
        df_r: reported_df_r,
        df_a: None,
        absvar: None,
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce: effective_vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

pub fn fit_areg(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    absorb_var: &str,
    mask: &[bool],
    vce: VceMode,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    fit_areg_inner(dataset, depvar, rhs_tokens, absorb_var, mask, vce, false, weights)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn fit_areg_inner(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    absorb_var: &str,
    mask: &[bool],
    vce: VceMode,
    is_xtreg: bool,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let abs_col = dataset.column_index(absorb_var)?;
    let abs_name = dataset.variables[abs_col].name.clone();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let wt_col = weights.map(|w| w.col);
    let wt_kind = weights.map(|w| w.kind);

    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() || row[abs_col].is_missing() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if row[ccol].is_missing() {
                continue;
            }
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        if let Some(wc) = wt_col {
            match row[wc].as_number() {
                Some(w) if w.is_finite() && w > 0.0 => {}
                _ => continue,
            }
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &est_rows)?;
    let k = terms.len();
    if k == 0 {
        return Err("areg requires at least one independent variable".to_string());
    }

    // Group observations by absorbed variable.
    let mut abs_groups: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let key = cell_key_string(&dataset.rows[row_idx][abs_col]);
        abs_groups.entry(key).or_default().push(i);
    }
    let g_abs = abs_groups.len();
    let df_a = g_abs.saturating_sub(1);

    let mut x_raw = vec![vec![0.0_f64; k]; n];
    let mut y_raw = vec![0.0_f64; n];
    let mut wt_raw = vec![1.0_f64; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y_raw[i] = row[depvar_col].as_number().unwrap();
        for (j, term) in terms.iter().enumerate() {
            x_raw[i][j] = term.eval(row).unwrap();
        }
        if let Some(wc) = wt_col {
            wt_raw[i] = row[wc].as_number().unwrap();
        }
    }
    let wt_sum_raw: f64 = wt_raw.iter().sum();
    // Normalize aweights to sum to N (Stata `[R] areg` convention); keep raw weights otherwise.
    let wt: Vec<f64> = match wt_kind {
        Some(WeightKind::AWeight) if wt_sum_raw > 0.0 => {
            let sc = (n as f64) / wt_sum_raw;
            wt_raw.iter().map(|&w| w * sc).collect()
        }
        _ => wt_raw,
    };
    let wt_tot: f64 = wt.iter().sum();

    // Within-group weighted demeaning.
    let mut x_dm = x_raw.clone();
    let mut y_dm = y_raw.clone();
    for members in abs_groups.values() {
        let wg: f64 = members.iter().map(|&i| wt[i]).sum();
        let ym: f64 = members.iter().map(|&i| wt[i] * y_raw[i]).sum::<f64>() / wg;
        for &i in members {
            y_dm[i] -= ym;
        }
        for j in 0..k {
            let xm: f64 = members.iter().map(|&i| wt[i] * x_raw[i][j]).sum::<f64>() / wg;
            for &i in members {
                x_dm[i][j] -= xm;
            }
        }
    }

    // Solve weighted least squares on demeaned variables: min sum_i w_i (y_dm_i - x_dm_i b)^2.
    let x_w: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            let sw = wt[i].sqrt();
            x_dm[i].iter().map(|&v| v * sw).collect()
        })
        .collect();
    let y_w: Vec<f64> = (0..n).map(|i| y_dm[i] * wt[i].sqrt()).collect();
    let (beta_slopes, r_mat, rank_slopes) = solve_ols_qr(x_w, y_w);

    let y_grand = (0..n).map(|i| wt[i] * y_raw[i]).sum::<f64>() / wt_tot;
    let mut x_grand = vec![0.0_f64; k];
    for j in 0..k {
        x_grand[j] = (0..n).map(|i| wt[i] * x_raw[i][j]).sum::<f64>() / wt_tot;
    }
    let mut cons = y_grand;
    for j in 0..k {
        cons -= beta_slopes[j] * x_grand[j];
    }

    let mut resids = Vec::with_capacity(n);
    let mut rss = 0.0;
    let mut tss = 0.0;
    for i in 0..n {
        let mut xb = 0.0;
        for j in 0..k {
            xb += x_dm[i][j] * beta_slopes[j];
        }
        let e = y_dm[i] - xb;
        resids.push(e);
        rss += wt[i] * e * e;
        let dy = y_raw[i] - y_grand;
        tss += wt[i] * dy * dy;
    }

    let df_r_ols = n.saturating_sub(rank_slopes + df_a + 1);
    if df_r_ols == 0 {
        return Err("insufficient degrees of freedom for areg".to_string());
    }
    let tss_within: f64 = (0..n).map(|i| wt[i] * y_dm[i] * y_dm[i]).sum();
    let r2_within = if tss_within > 0.0 {
        (1.0 - rss / tss_within).max(0.0)
    } else {
        0.0
    };
    let mss = (tss - rss).max(0.0);
    let (r2, r2_a) = if is_xtreg {
        let df_w = n.saturating_sub(rank_slopes + 1).max(1) as f64;
        let r2_a_w = 1.0 - (1.0 - r2_within) * ((n - 1) as f64) / df_w;
        (r2_within, r2_a_w)
    } else {
        let r2_o = if tss > 0.0 { mss / tss } else { 0.0 };
        let r2_a_o = 1.0 - (1.0 - r2_o) * ((n - 1) as f64) / (df_r_ols as f64);
        (r2_o, r2_a_o)
    };
    let rmse = (rss / (df_r_ols as f64)).sqrt();

    let (vcov_slopes, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => {
            let xtx_inv = compute_xtx_inv(&r_mat, k);
            (scale_matrix(&xtx_inv, rmse * rmse), None)
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / (df_r_ols as f64);
            let mut meat = vec![vec![0.0; k]; k];
            for i in 0..n {
                let we = wt[i] * resids[i];
                let e2 = we * we;
                for j in 0..k {
                    for l in 0..k {
                        meat[j][l] += e2 * x_dm[i][j] * x_dm[i][l];
                    }
                }
            }
            let bread = compute_xtx_inv(&r_mat, k);
            (sandwich_matrix(&bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; k]);
                let we = wt[i] * resids[i];
                for j in 0..k {
                    score[j] += we * x_dm[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; k]; k];
            for u in cluster_scores.values() {
                for j in 0..k {
                    for l in 0..k {
                        meat[j][l] += u[j] * u[l];
                    }
                }
            }
            let denom = if is_xtreg {
                n.saturating_sub(rank_slopes + 1).max(1) as f64
            } else {
                df_r_ols as f64
            };
            let scale = ((g as f64) / ((g - 1) as f64)) * (((n - 1) as f64) / denom);
            let bread = compute_xtx_inv(&r_mat, k);
            (sandwich_matrix(&bread, &meat, scale), Some(g))
        }
    };
    let df_r = if let Some(g) = n_clust {
        g - 1
    } else {
        df_r_ols
    };

    // Embed slope vcov into (k+1)x(k+1) vcov including _cons (using Var(cons) = rss/(n*df_r) + x_grand' V_slopes x_grand).
    let p = k + 1;
    let mut vcov = vec![vec![0.0; p]; p];
    for j in 0..k {
        for l in 0..k {
            vcov[j][l] = vcov_slopes[j][l];
        }
    }
    let mut var_cons = if is_xtreg && matches!(vce, VceMode::Cluster(_)) {
        0.0
    } else if matches!(vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3) {
        let scale = (n as f64) / (df_r_ols as f64);
        let w_sum: f64 = wt.iter().sum();
        scale * (0..n).map(|i| (wt[i] * resids[i]).powi(2)).sum::<f64>() / (w_sum * w_sum)
    } else {
        (rmse * rmse) / (n as f64)
    };
    let cov_slopes_ebar: Vec<f64> = if matches!(vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3) {
        let scale = (n as f64) / (df_r_ols as f64);
        let w_sum: f64 = wt.iter().sum();
        let bread = compute_xtx_inv(&r_mat, k);
        let mut cross = vec![0.0; k];
        for i in 0..n {
            let w2e2 = (wt[i] * resids[i]).powi(2) / w_sum;
            for j in 0..k {
                cross[j] += x_dm[i][j] * w2e2;
            }
        }
        (0..k)
            .map(|j| scale * (0..k).map(|l| bread[j][l] * cross[l]).sum::<f64>())
            .collect()
    } else {
        vec![0.0; k]
    };
    for j in 0..k {
        let mut cov_j_cons = cov_slopes_ebar[j];
        for l in 0..k {
            cov_j_cons -= vcov_slopes[j][l] * x_grand[l];
            var_cons += x_grand[j] * vcov_slopes[j][l] * x_grand[l];
        }
        var_cons -= 2.0 * x_grand[j] * cov_slopes_ebar[j];
        vcov[j][k] = cov_j_cons;
        vcov[k][j] = cov_j_cons;
    }
    vcov[k][k] = var_cons.max(0.0);

    let mut coefs = beta_slopes;
    coefs.push(cons);
    let ses = diag_sqrt(&vcov);

    let f_stat = if rank_slopes > 0 && rss > 0.0 {
        // Joint Wald F test of all non-absorbed slopes = 0.
        let r_ident: Vec<Vec<f64>> = (0..k)
            .map(|i| {
                let mut row = vec![0.0; p];
                row[i] = 1.0;
                row
            })
            .collect();
        let q_zero = vec![0.0; k];
        wald_stat(&coefs, &vcov, &r_ident, &q_zero).ok().map(|w| w / (k as f64))
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    if is_xtreg {
        extra_e.insert("r2_w".to_string(), Cell::Number(r2_within));
        extra_e.insert("N_g".to_string(), Cell::Number((df_a + 1) as f64));
    }

    Ok(FittedRegression {
        kind: ModelKind::Areg,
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
        df_m: rank_slopes,
        df_r,
        df_a: Some(df_a),
        absvar: Some(abs_name),
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: rank_slopes + 1,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

pub struct LincomResult {
    pub estimate: f64,
    pub se: f64,
    pub stat: f64,
    pub is_t: bool,
    pub df: Option<usize>,
    pub p_value: f64,
    pub lb: f64,
    pub ub: f64,
    pub level: f64,
}

pub fn compute_lincom(
    reg: &FittedRegression,
    weights: &[f64],
    constant: f64,
    level: f64,
    eform: bool,
) -> Result<LincomResult, String> {
    let p = reg.coefs.len();
    if weights.len() != p {
        return Err("internal lincom dimension mismatch".to_string());
    }
    let mut est = constant;
    for (w, b) in weights.iter().zip(&reg.coefs) {
        est += w * b;
    }
    let mut var = 0.0;
    #[allow(clippy::needless_range_loop)]
    for j in 0..p {
        for k in 0..p {
            var += weights[j] * reg.vcov[j][k] * weights[k];
        }
    }
    let se = var.max(0.0).sqrt();
    let stat = if se > 0.0 { est / se } else { f64::NAN };
    let alpha = 1.0 - level / 100.0;
    let (is_t, df, p_value, crit) = match reg.kind {
        ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg | ModelKind::Qreg
            if reg.df_r > 0 =>
        {
            let pval = t_two_sided_p(stat.abs(), reg.df_r as f64);
            let c = t_inv_two_sided(alpha, reg.df_r as f64);
            (true, Some(reg.df_r), pval, c)
        }
        _ => {
            let pval = 2.0 * (1.0 - normal_cdf(stat.abs()));
            let c = normal_inv_cdf(1.0 - alpha / 2.0);
            (false, None, pval, c)
        }
    };
    let (out_est, out_se, lb, ub) = if eform {
        let e = est.exp();
        (e, e * se, (est - crit * se).exp(), (est + crit * se).exp())
    } else {
        (est, se, est - crit * se, est + crit * se)
    };
    Ok(LincomResult {
        estimate: out_est,
        se: out_se,
        stat,
        is_t,
        df,
        p_value,
        lb,
        ub,
        level,
    })
}

pub struct WaldTestResult {
    pub stat: f64,
    pub is_f: bool,
    pub df: usize,
    pub df_r: Option<usize>,
    pub p_value: f64,
}

pub fn compute_wald_test(
    reg: &FittedRegression,
    r_mat: &[Vec<f64>],
    q_vec: &[f64],
) -> Result<WaldTestResult, String> {
    let m = r_mat.len();
    if m == 0 {
        return Err("test requires at least one constraint".to_string());
    }
    let w = wald_stat(&reg.coefs, &reg.vcov, r_mat, q_vec)?;
    match reg.kind {
        ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg | ModelKind::Qreg | ModelKind::Qreg
            if reg.df_r > 0 =>
        {
            let f_val = w / (m as f64);
            let p_val = f_sf(f_val, m as f64, reg.df_r as f64);
            Ok(WaldTestResult {
                stat: f_val,
                is_f: true,
                df: m,
                df_r: Some(reg.df_r),
                p_value: p_val,
            })
        }
        ModelKind::Mlogit
            if reg.df_r > 0
                && matches!(
                    reg.extra_e.get("cmd"),
                    Some(Cell::String(s)) if s == "sureg" || s == "reg3" || s == "mvreg"
                ) =>
        {
            let f_val = w / (m as f64);
            let p_val = f_sf(f_val, m as f64, reg.df_r as f64);
            Ok(WaldTestResult {
                stat: f_val,
                is_f: true,
                df: m,
                df_r: Some(reg.df_r),
                p_value: p_val,
            })
        }
        _ => {
            let p_val = chi2_sf(w, m as f64);
            Ok(WaldTestResult {
                stat: w,
                is_f: false,
                df: m,
                df_r: None,
                p_value: p_val,
            })
        }
    }
}

pub fn wald_stat(
    coefs: &[f64],
    vcov: &[Vec<f64>],
    r_mat: &[Vec<f64>],
    q_vec: &[f64],
) -> Result<f64, String> {
    let m = r_mat.len();
    let p = coefs.len();
    let mut diff = vec![0.0; m];
    for i in 0..m {
        let mut s = -q_vec[i];
        for j in 0..p {
            s += r_mat[i][j] * coefs[j];
        }
        diff[i] = s;
    }
    // M = R V R' (m x m)
    let mut rv = vec![vec![0.0; p]; m];
    for i in 0..m {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += r_mat[i][k] * vcov[k][j];
            }
            rv[i][j] = s;
        }
    }
    let mut rvr = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let mut s = 0.0;
            for k in 0..p {
                s += rv[i][k] * r_mat[j][k];
            }
            rvr[i][j] = s;
        }
    }
    let sol = solve_linear_system(&rvr, &diff)?;
    let mut w = 0.0;
    for i in 0..m {
        w += diff[i] * sol[i];
    }
    Ok(w.max(0.0))
}

#[allow(clippy::too_many_arguments)]
pub fn fit_ivregress_2sls(
    dataset: &Dataset,
    depvar: &str,
    exog_tokens: &[String],
    endog_tokens: &[String],
    instr_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    small: bool,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let mut all_ref_tokens = Vec::new();
    all_ref_tokens.extend_from_slice(exog_tokens);
    all_ref_tokens.extend_from_slice(endog_tokens);
    all_ref_tokens.extend_from_slice(instr_tokens);
    let referenced_cols = collect_referenced_columns(dataset, &all_ref_tokens)?;

    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if row[ccol].is_missing() {
                continue;
            }
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    // Expand endog, exog, and excluded instruments.
    let mut endog_names = Vec::new();
    let mut endog_terms = Vec::new();
    for tok in endog_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !endog_names.contains(&name) {
                endog_names.push(name);
                endog_terms.push(term);
            }
        }
    }
    let mut exog_names = Vec::new();
    let mut exog_terms = Vec::new();
    for tok in exog_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !exog_names.contains(&name) && !endog_names.contains(&name) {
                exog_names.push(name);
                exog_terms.push(term);
            }
        }
    }
    let mut instr_names = Vec::new();
    let mut instr_terms = Vec::new();
    for tok in instr_tokens {
        for (name, term) in expand_rhs_token(dataset, tok, &est_rows)? {
            if !instr_names.contains(&name) && !exog_names.contains(&name) {
                instr_names.push(name);
                instr_terms.push(term);
            }
        }
    }

    let k_endog = endog_terms.len();
    let k_exog = exog_terms.len();
    let k_instr = instr_terms.len();
    if k_endog == 0 || k_instr < k_endog {
        return Err("ivregress 2sls: equation not identified (need at least as many instruments as endogenous variables)".to_string());
    }

    let mut term_names = Vec::with_capacity(k_endog + k_exog);
    let mut terms = Vec::with_capacity(k_endog + k_exog);
    term_names.extend(endog_names);
    term_names.extend(exog_names);
    terms.extend(endog_terms.clone());
    terms.extend(exog_terms.clone());

    let p = terms.len() + if noconstant { 0 } else { 1 };
    let pz = k_exog + k_instr + if noconstant { 0 } else { 1 };
    if n < p.max(pz) {
        return Err(format!("insufficient observations ({n}) for 2SLS"));
    }

    // Build instrument matrix Z = [exog, instr, 1], original X = [endog, exog, 1], and y.
    let mut z_mat = vec![vec![0.0_f64; pz]; n];
    let mut x_orig = vec![vec![0.0_f64; p]; n];
    let mut y = vec![0.0_f64; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y[i] = row[depvar_col].as_number().unwrap();
        for j in 0..k_endog {
            x_orig[i][j] = endog_terms[j].eval(row).unwrap();
        }
        for j in 0..k_exog {
            let v = exog_terms[j].eval(row).unwrap();
            x_orig[i][k_endog + j] = v;
            z_mat[i][j] = v;
        }
        for j in 0..k_instr {
            z_mat[i][k_exog + j] = instr_terms[j].eval(row).unwrap();
        }
        if !noconstant {
            x_orig[i][p - 1] = 1.0;
            z_mat[i][pz - 1] = 1.0;
        }
    }

    // Stage 1: project each endogenous column onto Z.
    let mut x_hat = x_orig.clone();
    for j in 0..k_endog {
        let endog_col: Vec<f64> = (0..n).map(|i| x_orig[i][j]).collect();
        let (gamma, _, _) = solve_ols_qr(z_mat.clone(), endog_col);
        for i in 0..n {
            let mut pred = 0.0;
            for l in 0..pz {
                pred += z_mat[i][l] * gamma[l];
            }
            x_hat[i][j] = pred;
        }
    }

    // Stage 2: OLS of y on X_hat.
    let (coefs, r_mat, rank) = solve_ols_qr(x_hat.clone(), y.clone());

    // Residuals using ORIGINAL X (not X_hat)!
    let y_mean = y.iter().sum::<f64>() / (n as f64);
    let mut rss = 0.0;
    let mut tss = 0.0;
    let mut resids = Vec::with_capacity(n);
    for i in 0..n {
        let mut xb = 0.0;
        for j in 0..p {
            xb += x_orig[i][j] * coefs[j];
        }
        let e = y[i] - xb;
        resids.push(e);
        rss += e * e;
        if noconstant {
            tss += y[i] * y[i];
        } else {
            let dy = y[i] - y_mean;
            tss += dy * dy;
        }
    }
    let mss = (tss - rss).max(0.0);
    let df_m = if noconstant { rank } else { rank.saturating_sub(1) };
    let df_r_ols = n.saturating_sub(rank);
    let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
    let rmse = if small && df_r_ols > 0 {
        (rss / (df_r_ols as f64)).sqrt()
    } else {
        (rss / (n as f64)).sqrt()
    };
    let r2_a = if df_r_ols > 0 {
        1.0 - (1.0 - r2) * ((n - 1) as f64) / (df_r_ols as f64)
    } else {
        f64::NAN
    };

    let bread = compute_xtx_inv(&r_mat, p);
    let (vcov, n_clust, reported_df_r) = match &vce {
        VceMode::Ols | VceMode::Oim => {
            let s2 = rmse * rmse;
            (scale_matrix(&bread, s2), None, if small { df_r_ols } else { 0 })
        }
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = if small && df_r_ols > 0 {
                (n as f64) / (df_r_ols as f64)
            } else {
                1.0
            };
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let e2 = resids[i] * resids[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += e2 * x_hat[i][j] * x_hat[i][k];
                    }
                }
            }
            (
                sandwich_matrix(&bread, &meat, scale),
                None,
                if small { df_r_ols } else { 0 },
            )
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = cell_key_string(&dataset.rows[row_idx][ccol]);
                let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    score[j] += resids[i] * x_hat[i][j];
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
            let (scale, df_r_out) = if small && df_r_ols > 0 {
                (
                    ((g as f64) / ((g - 1) as f64)) * (((n - 1) as f64) / (df_r_ols as f64)),
                    g - 1,
                )
            } else {
                (1.0, 0)
            };
            (sandwich_matrix(&bread, &meat, scale), Some(g), df_r_out)
        }
    };
    let ses = diag_sqrt(&vcov);

    Ok(FittedRegression {
        kind: ModelKind::IvRegress,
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
        df_m,
        df_r: reported_df_r,
        df_a: None,
        absvar: None,
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

pub fn fit_rreg(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    tol: f64,
    max_iter: usize,
) -> Result<(FittedRegression, Vec<Cell>), String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;

    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] || row[depvar_col].as_number().is_none() {
            continue;
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }
    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &est_rows)?;
    let p = terms.len() + 1;
    if n <= p {
        return Err(format!("insufficient observations ({n}) for rreg"));
    }

    let mut x = vec![vec![0.0; p]; n];
    let mut y = vec![0.0; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y[i] = row[depvar_col].as_number().unwrap();
        for (j, term) in terms.iter().enumerate() {
            x[i][j] = term.eval(row).unwrap();
        }
        x[i][p - 1] = 1.0;
    }

    // Initial OLS and Cook's D screening (> 1 dropped).
    let (mut coefs, r_init, _) = solve_ols_qr(x.clone(), y.clone());
    let xtx_inv = compute_xtx_inv(&r_init, p);
    let mut resids: Vec<f64> = (0..n)
        .map(|i| y[i] - (0..p).map(|j| x[i][j] * coefs[j]).sum::<f64>())
        .collect();
    let s2_init = resids.iter().map(|e| e * e).sum::<f64>() / ((n - p) as f64);
    let mut active = vec![true; n];
    for i in 0..n {
        let mut hii = 0.0;
        for j in 0..p {
            for k in 0..p {
                hii += x[i][j] * xtx_inv[j][k] * x[i][k];
            }
        }
        let denom = (1.0 - hii).max(1e-12);
        let cook_d = (resids[i] * resids[i] / ((p as f64) * s2_init.max(1e-30))) * (hii / (denom * denom));
        if cook_d > 1.0 {
            active[i] = false;
            sample_mask[est_rows[i]] = false;
        }
    }

    let mut weights: Vec<f64> = active.iter().map(|&a| if a { 1.0 } else { 0.0 }).collect();
    let mad_scale = |r: &[f64], act: &[bool]| -> f64 {
        let mut active_r: Vec<f64> = r
            .iter()
            .zip(act)
            .filter_map(|(&e, &a)| if a { Some(e) } else { None })
            .collect();
        if active_r.is_empty() {
            return 1.0;
        }
        active_r.sort_by(|a, b| a.total_cmp(b));
        let m = active_r.len() / 2;
        let med_r = if active_r.len().is_multiple_of(2) {
            0.5 * (active_r[m - 1] + active_r[m])
        } else {
            active_r[m]
        };
        let mut abs_dev: Vec<f64> = active_r.iter().map(|&e| (e - med_r).abs()).collect();
        abs_dev.sort_by(|a, b| a.total_cmp(b));
        let med_dev = if abs_dev.len().is_multiple_of(2) {
            0.5 * (abs_dev[m - 1] + abs_dev[m])
        } else {
            abs_dev[m]
        };
        (med_dev / 0.6745).max(1e-12)
    };

    // Phase 1: Huber IRLS (c = 1.345), Phase 2: Tukey biweight IRLS (c = 4.685).
    let mut rank = p;
    for phase in 0..2 {
        for _ in 0..max_iter {
            let s = mad_scale(&resids, &active);
            let mut max_w_diff = 0.0_f64;
            for i in 0..n {
                if !active[i] {
                    weights[i] = 0.0;
                    continue;
                }
                let u = resids[i].abs() / s;
                let new_w = if phase == 0 {
                    if u <= 1.345 { 1.0 } else { 1.345 / u }
                } else if u < 4.685 {
                    let t = u / 4.685;
                    (1.0 - t * t).powi(2)
                } else {
                    0.0
                };
                max_w_diff = max_w_diff.max((new_w - weights[i]).abs());
                weights[i] = new_w;
            }
            let mut x_w = vec![vec![0.0; p]; n];
            let mut y_w = vec![0.0; n];
            for i in 0..n {
                let sw = weights[i].sqrt();
                y_w[i] = y[i] * sw;
                for j in 0..p {
                    x_w[i][j] = x[i][j] * sw;
                }
            }
            let (next_coefs, _, next_rank) = solve_ols_qr(x_w, y_w);
            coefs = next_coefs;
            rank = next_rank;
            for i in 0..n {
                resids[i] = y[i] - (0..p).map(|j| x[i][j] * coefs[j]).sum::<f64>();
            }
            if max_w_diff < tol {
                break;
            }
        }
    }

    let n_active = active.iter().filter(|&&a| a).count();
    let df_r = n_active.saturating_sub(rank);
    let df_m = rank.saturating_sub(1);
    let s_final = mad_scale(&resids, &active);
    let mut sum_psip = 0.0;
    let mut psi_vals = vec![0.0; n];
    for i in 0..n {
        if !active[i] {
            continue;
        }
        let u = resids[i] / (4.685 * s_final);
        if u.abs() < 1.0 {
            let one_minus_u2 = 1.0 - u * u;
            psi_vals[i] = resids[i] * one_minus_u2 * one_minus_u2;
            sum_psip += one_minus_u2 * (1.0 - 5.0 * u * u);
        }
    }
    // Street, Carroll, and Ruppert (1988) pseudovalues approach (Stata [R] rreg):
    // Regress pseudovalues y* = X*b + (K / a) * psi(e) on unweighted active X.
    let a_bar = (sum_psip / (n_active as f64)).max(1e-6);
    let k_corr = 1.0 + ((rank as f64) / (n_active as f64)) * (1.0 - a_bar) / a_bar;
    let scale_psi = k_corr / a_bar;
    let mut x_act = Vec::with_capacity(n_active);
    let mut y_pseudo = Vec::with_capacity(n_active);
    for i in 0..n {
        if !active[i] {
            continue;
        }
        let y_hat = y[i] - resids[i];
        x_act.push(x[i].clone());
        y_pseudo.push(y_hat + scale_psi * psi_vals[i]);
    }
    let (b_pseudo, r_unweighted, _) = solve_ols_qr(x_act.clone(), y_pseudo.clone());
    let rss_pseudo: f64 = (0..n_active)
        .map(|i| {
            let pred: f64 = (0..p).map(|j| x_act[i][j] * b_pseudo[j]).sum();
            let diff = y_pseudo[i] - pred;
            diff * diff
        })
        .sum();
    let s2_pseudo = rss_pseudo / (df_r.max(1) as f64);
    let xtx_inv_final = compute_xtx_inv(&r_unweighted, p);
    let vcov = scale_matrix(&xtx_inv_final, s2_pseudo);
    let ses = diag_sqrt(&vcov);
    let rss = resids
        .iter()
        .zip(&weights)
        .map(|(&e, &w)| w * e * e)
        .sum::<f64>();
    let rmse = s2_pseudo.max(0.0).sqrt();

    let mut genwt_cells = vec![Cell::Missing; dataset.row_count()];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        if active[i] {
            genwt_cells[row_idx] = Cell::Number(weights[i]);
        }
    }

    let f_stat = if df_m > 0 && p > 1 {
        let mut v_ss = vec![vec![0.0; df_m]; df_m];
        for r in 0..df_m {
            for c in 0..df_m {
                v_ss[r][c] = vcov[r][c];
            }
        }
        solve_linear_system(&v_ss, &coefs[..df_m])
            .ok()
            .map(|sol| {
                let q: f64 = coefs[..df_m].iter().zip(&sol).map(|(a, b)| a * b).sum();
                q / (df_m as f64)
            })
    } else {
        None
    };

    let fitted = FittedRegression {
        kind: ModelKind::Rreg,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: false,
        sample_mask,
        n_obs: n_active,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss,
        r2: 0.0,
        r2_a: 0.0,
        rmse,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: HashMap::new(),
    };
    Ok((fitted, genwt_cells))
}

/// Quantile (median) regression via iteratively reweighted least squares (Stata `[R] qreg`).
pub fn fit_qreg(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    quantile: f64,
) -> Result<FittedRegression, String> {
    if !(quantile > 0.0 && quantile < 1.0) {
        return Err(format!("qreg quantile must be between 0 and 1, got {quantile}"));
    }
    let depvar_col = dataset.column_index(depvar)?;
    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] || row[depvar_col].as_number().is_none() {
            continue;
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        sample_mask[row_idx] = true;
        est_rows.push(row_idx);
    }
    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &est_rows)?;
    let p = terms.len() + 1;
    if n <= p {
        return Err(format!("insufficient observations ({n}) for qreg"));
    }
    let mut x = vec![vec![0.0; p]; n];
    let mut y = vec![0.0; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y[i] = row[depvar_col].as_number().unwrap();
        for (j, term) in terms.iter().enumerate() {
            x[i][j] = term.eval(row).unwrap();
        }
        x[i][p - 1] = 1.0;
    }

    let (init_coefs, r_unweighted, _init_rank) = solve_ols_qr(x.clone(), y.clone());
    let run_irls = |init_coefs: &[f64], tau: f64| -> (Vec<f64>, Vec<f64>, usize) {
        let mut b = init_coefs.to_vec();
        let mut r_vec: Vec<f64> = (0..n)
            .map(|i| y[i] - (0..p).map(|j| x[i][j] * b[j]).sum::<f64>())
            .collect();
        let y_scale = r_vec.iter().map(|e| e.abs()).sum::<f64>() / (n as f64);
        let eps = (1e-9 * y_scale).max(1e-12);
        let mut rnk = p;
        for _ in 0..500 {
            let mut x_w = vec![vec![0.0; p]; n];
            let mut y_w = vec![0.0; n];
            for i in 0..n {
                let e = r_vec[i];
                let w = if e >= 0.0 {
                    tau / e.abs().max(eps)
                } else {
                    (1.0 - tau) / e.abs().max(eps)
                };
                let sw = w.sqrt();
                y_w[i] = y[i] * sw;
                for j in 0..p {
                    x_w[i][j] = x[i][j] * sw;
                }
            }
            let (next_b, _, next_rnk) = solve_ols_qr(x_w, y_w);
            let max_diff = b
                .iter()
                .zip(&next_b)
                .map(|(a, c)| (a - c).abs())
                .fold(0.0_f64, f64::max);
            b = next_b;
            rnk = next_rnk;
            for i in 0..n {
                r_vec[i] = y[i] - (0..p).map(|j| x[i][j] * b[j]).sum::<f64>();
            }
            if max_diff < 1e-10 {
                break;
            }
        }
        (b, r_vec, rnk)
    };
    let (coefs, resids, rank) = run_irls(&init_coefs, quantile);

    // Stata 19 default qreg VCE: vce(iid, fitted hsheather).
    // Hall-Sheather bandwidth with alpha = 0.05 (95% level).
    let z_tau = normal_inv_cdf(quantile);
    let phi_tau = (-0.5 * z_tau * z_tau).exp() / (2.0 * std::f64::consts::PI).sqrt();
    let z_alpha = normal_inv_cdf(0.975);
    let hs = (n as f64).powf(-1.0 / 3.0)
        * z_alpha.powf(2.0 / 3.0)
        * (1.5 * phi_tau * phi_tau / (2.0 * z_tau * z_tau + 1.0)).powf(1.0 / 3.0);
    let h = hs.min(quantile - 1e-4).min(1.0 - quantile - 1e-4).max(1e-4);
    let (b_hi, _, _) = run_irls(&coefs, quantile + h);
    let (b_lo, _, _) = run_irls(&coefs, quantile - h);
    let x_bar: Vec<f64> = (0..p)
        .map(|j| x.iter().map(|row| row[j]).sum::<f64>() / (n as f64))
        .collect();
    let q_hi: f64 = x_bar.iter().zip(&b_hi).map(|(a, b)| a * b).sum();
    let q_lo: f64 = x_bar.iter().zip(&b_lo).map(|(a, b)| a * b).sum();
    let sparsity = ((q_hi - q_lo) / (2.0 * h)).abs().max(1e-12);
    let scale = sparsity * sparsity * quantile * (1.0 - quantile);
    let xtx_inv = compute_xtx_inv(&r_unweighted, p);
    let vcov = scale_matrix(&xtx_inv, scale);
    let ses = diag_sqrt(&vcov);
    let df_r = n.saturating_sub(rank);
    let df_m = rank.saturating_sub(1);
    let sum_adev: f64 = resids
        .iter()
        .map(|&e| if e >= 0.0 { quantile * e } else { (quantile - 1.0) * e })
        .sum();
    let mut y_sorted = y.clone();
    y_sorted.sort_by(|a, b| a.total_cmp(b));
    let q_idx = ((quantile * (n as f64)).floor() as usize).min(n - 1);
    let y_q = y_sorted[q_idx];
    let sum_rdev: f64 = y
        .iter()
        .map(|&yv| {
            let e = yv - y_q;
            if e >= 0.0 { quantile * e } else { (quantile - 1.0) * e }
        })
        .sum();
    let pseudo_r2 = if sum_rdev > 0.0 {
        1.0 - sum_adev / sum_rdev
    } else {
        0.0
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("sum_adev".to_string(), Cell::Number(sum_adev));
    extra_e.insert("sum_rdev".to_string(), Cell::Number(sum_rdev));
    extra_e.insert("q".to_string(), Cell::Number(quantile));
    extra_e.insert("q_v".to_string(), Cell::Number(y_q));

    Ok(FittedRegression {
        kind: ModelKind::Qreg,
        depvar_col,
        depvar_name: depvar.to_string(),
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
        mss: 0.0,
        rss: sum_adev,
        r2: pseudo_r2,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: Some(pseudo_r2),
        rank,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Quantile regression with optional Powell/Koenker-Bassett robust sandwich VCE (`vce(robust)`).
#[allow(clippy::needless_range_loop)]
pub fn fit_qreg_robust(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    quantile: f64,
) -> Result<FittedRegression, String> {
    let mut fitted = fit_qreg(dataset, depvar, rhs_tokens, mask, quantile)?;
    let n = fitted.n_obs;
    let p = fitted.coefs.len();
    let mut resids = Vec::with_capacity(n);
    let mut x_rows = Vec::with_capacity(n);
    for (r, &in_s) in fitted.sample_mask.iter().enumerate() {
        if !in_s {
            continue;
        }
        let Some(yv) = dataset.rows[r][fitted.depvar_col].as_number() else {
            continue;
        };
        let mut xr = Vec::with_capacity(p);
        for t in &fitted.terms {
            xr.push(t.eval(&dataset.rows[r]).unwrap_or(0.0));
        }
        if !fitted.noconstant {
            xr.push(1.0);
        }
        let pred: f64 = xr.iter().zip(&fitted.coefs).map(|(a, b)| a * b).sum();
        resids.push(yv - pred);
        x_rows.push(xr);
    }
    let nf = n as f64;
    // Bandwidth per Stata's qreg vce(robust) kernel(epanechnikov) rule
    let mut sorted_e = resids.clone();
    sorted_e.sort_by(|a, b| a.total_cmp(b));
    let mean_e = sorted_e.iter().sum::<f64>() / nf;
    let sd_e = (sorted_e.iter().map(|e| (e - mean_e).powi(2)).sum::<f64>() / (nf - 1.0).max(1.0)).sqrt();
    let q25 = sorted_e[((0.25 * nf).floor() as usize).min(n.saturating_sub(1))];
    let q75 = sorted_e[((0.75 * nf).floor() as usize).min(n.saturating_sub(1))];
    let iqr = (q75 - q25) / 1.349;
    let scale = if iqr > 1e-12 { sd_e.min(iqr) } else { sd_e.max(1e-12) };
    let h = (2.34 * scale * nf.powf(-0.2)).max(1e-9);
    // Powell sandwich: H = (1/n) sum K(e_i / h) / h * x_i x_i', J = tau(1-tau)/n * X'X
    let mut h_mat = vec![vec![0.0; p]; p];
    let mut j_mat = vec![vec![0.0; p]; p];
    let tau_var = quantile * (1.0 - quantile);
    for (xr, &e) in x_rows.iter().zip(&resids) {
        let u = e / h;
        let k_val = if u.abs() < 1.0 { 0.75 * (1.0 - u * u) / h } else { 0.0 };
        for a in 0..p {
            for b in 0..p {
                let xx = xr[a] * xr[b];
                h_mat[a][b] += (k_val * xx) / nf;
                j_mat[a][b] += (tau_var * xx) / nf;
            }
        }
    }
    if let Ok(h_inv) = invert_matrix(&h_mat) {
        let mut tmp = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                let mut s = 0.0;
                for c in 0..p {
                    s += h_inv[a][c] * j_mat[c][b];
                }
                tmp[a][b] = s;
            }
        }
        let mut vcov = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                let mut s = 0.0;
                for c in 0..p {
                    s += tmp[a][c] * h_inv[c][b];
                }
                vcov[a][b] = s / nf;
            }
        }
        fitted.ses = diag_sqrt(&vcov);
        fitted.vcov = vcov;
        fitted.vce = VceMode::Robust;
        fitted.extra_e.insert("vce".to_string(), Cell::String("robust".to_string()));
        fitted.extra_e.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
    }
    Ok(fitted)
}

/// OLS with Newey–West (1987) HAC standard errors (`[TS] newey`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_newey(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    time_col: usize,
    panel_col: Option<usize>,
    lag: usize,
    noconstant: bool,
    weight: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    // First fit standard OLS with vce(robust) to get exact beta, (X'X)^-1, residuals, and sample
    let mut ols = fit_ols(
        dataset,
        depvar,
        rhs_tokens,
        mask,
        noconstant,
        VceMode::Robust,
        weight,
    )?;

    let k = ols.coefs.len();
    let mut est_rows: Vec<usize> = Vec::new();
    let mut x_rows: Vec<Vec<f64>> = Vec::new();
    let mut resids: Vec<f64> = Vec::new();
    let mut w_vals: Vec<f64> = Vec::new();
    let mut times: Vec<i64> = Vec::new();
    let mut panels: Vec<String> = Vec::new();

    for (row_idx, &in_sample) in ols.sample_mask.iter().enumerate() {
        if !in_sample {
            continue;
        }
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(ols.depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let Some(tv) = cells.get(time_col).and_then(Cell::as_number) else {
            continue;
        };
        let pkey = match panel_col {
            Some(pc) => cell_key_string(&cells[pc]),
            None => String::new(),
        };
        let w = match weight {
            Some(WeightSpec { col, .. }) => cells.get(col).and_then(Cell::as_number).unwrap_or(1.0),
            None => 1.0,
        };
        let mut xrow = Vec::with_capacity(k);
        for term in &ols.terms {
            xrow.push(term.eval(cells).unwrap_or(0.0));
        }
        if !noconstant {
            xrow.push(1.0);
        }
        let yhat: f64 = xrow.iter().zip(&ols.coefs).map(|(x, b)| x * b).sum();
        est_rows.push(row_idx);
        x_rows.push(xrow);
        resids.push(yv - yhat);
        w_vals.push(w);
        times.push(tv.round() as i64);
        panels.push(pkey);
    }

    let n = est_rows.len();
    if n <= ols.rank {
        return Err("newey: insufficient observations".to_string());
    }

    // Normalize aweights to mean 1 if provided
    if weight.is_some() {
        let w_mean = w_vals.iter().sum::<f64>() / (n as f64);
        if w_mean > 0.0 {
            for w in &mut w_vals {
                *w /= w_mean;
            }
        }
    }

    // Active (non-omitted) columns: columns with nonzero diagonal in ols.vcov
    let active: Vec<usize> = (0..k).filter(|&j| ols.vcov[j][j] > 0.0).collect();
    let p = active.len();

    // Compute (X' W X)^-1 on active columns
    let mut xtx = vec![vec![0.0; p]; p];
    for i in 0..n {
        let wi = w_vals[i];
        for a in 0..p {
            let xa = x_rows[i][active[a]];
            for b in a..p {
                xtx[a][b] += wi * xa * x_rows[i][active[b]];
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            xtx[a][b] = xtx[b][a];
        }
    }
    let bread = invert_matrix(&xtx).map_err(|_| "newey: singular X'X matrix".to_string())?;

    // Compute Newey-West meat: S_0 + sum_{l=1..lag} (1 - l/(lag+1)) sum_t (u_t u_{t-l}' + u_{t-l} u_t')
    // where u_t = w_t * e_t * x_t
    let mut meat = vec![vec![0.0; p]; p];
    let mut time_lookup: HashMap<(String, i64), usize> = HashMap::with_capacity(n);
    for i in 0..n {
        time_lookup.insert((panels[i].clone(), times[i]), i);
        let u_scale = w_vals[i] * resids[i];
        for a in 0..p {
            let ua = u_scale * x_rows[i][active[a]];
            for b in a..p {
                meat[a][b] += ua * (u_scale * x_rows[i][active[b]]);
            }
        }
    }
    for l in 1..=lag {
        let bartlett = 1.0 - (l as f64) / ((lag + 1) as f64);
        for i in 0..n {
            if let Some(&prev) = time_lookup.get(&(panels[i].clone(), times[i] - (l as i64))) {
                let ut_s = w_vals[i] * resids[i];
                let up_s = w_vals[prev] * resids[prev];
                for a in 0..p {
                    let uta = ut_s * x_rows[i][active[a]];
                    let upa = up_s * x_rows[prev][active[a]];
                    for b in a..p {
                        let utb = ut_s * x_rows[i][active[b]];
                        let upb = up_s * x_rows[prev][active[b]];
                        meat[a][b] += bartlett * (uta * upb + upa * utb);
                    }
                }
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            meat[a][b] = meat[b][a];
        }
    }

    let df_r = n - p;
    let scale = (n as f64) / (df_r as f64);
    let vcov_act = sandwich_matrix(&bread, &meat, scale);

    let mut vcov_full = vec![vec![0.0; k]; k];
    for (a, &ca) in active.iter().enumerate() {
        for (b, &cb) in active.iter().enumerate() {
            vcov_full[ca][cb] = vcov_act[a][b];
        }
    }
    ols.ses = diag_sqrt(&vcov_full);
    ols.vcov = vcov_full;

    // Recompute model F statistic using the Newey-West VCE on non-constant active slopes
    let slope_idx: Vec<usize> = active
        .iter()
        .copied()
        .filter(|&j| noconstant || j + 1 < k)
        .collect();
    let df_m = slope_idx.len();
    ols.df_m = df_m;
    ols.df_r = df_r;
    if df_m > 0 {
        let mut vs = vec![vec![0.0; df_m]; df_m];
        let mut bs = vec![0.0; df_m];
        for (a, &ca) in slope_idx.iter().enumerate() {
            bs[a] = ols.coefs[ca];
            for (b, &cb) in slope_idx.iter().enumerate() {
                vs[a][b] = ols.vcov[ca][cb];
            }
        }
        if let Ok(vsinv) = invert_matrix(&vs) {
            let mut q = 0.0;
            for a in 0..df_m {
                for b in 0..df_m {
                    q += bs[a] * vsinv[a][b] * bs[b];
                }
            }
            ols.f_stat = Some((q / (df_m as f64)).max(0.0));
        }
    }
    ols.extra_e
        .insert("cmd".to_string(), Cell::String("newey".to_string()));
    ols.extra_e
        .insert("lag".to_string(), Cell::Number(lag as f64));
    ols.extra_e
        .insert("vcetype".to_string(), Cell::String("Newey-West".to_string()));
    Ok(ols)
}

/// Prais–Winsten and Cochrane–Orcutt AR(1) GLS regression (`[TS] prais`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_prais(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    time_col: usize,
    corc: bool,
    twostep: bool,
    noconstant: bool,
    rhotype: &str,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_x = terms.len();
    let k = if noconstant { p_x } else { p_x + 1 };

    let mut obs: Vec<(i64, usize, f64, Vec<f64>)> = Vec::new();
    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let Some(tv) = cells.get(time_col).and_then(Cell::as_number) else {
            continue;
        };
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
        if !noconstant {
            xrow.push(1.0);
        }
        obs.push((tv.round() as i64, row_idx, yv, xrow));
    }
    obs.sort_by_key(|o| o.0);
    let n_orig = obs.len();
    if n_orig <= k + 1 {
        return Err("prais: insufficient observations".to_string());
    }

    let solve_normal = |xmat: &[Vec<f64>], yvec: &[f64]| -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
        let m = xmat.len();
        let mut xtx = vec![vec![0.0; k]; k];
        let mut xty = vec![0.0; k];
        for i in 0..m {
            let yi = yvec[i];
            for a in 0..k {
                let xa = xmat[i][a];
                xty[a] += xa * yi;
                for b in a..k {
                    xtx[a][b] += xa * xmat[i][b];
                }
            }
        }
        for a in 0..k {
            for b in 0..a {
                xtx[a][b] = xtx[b][a];
            }
        }
        let inv = invert_matrix(&xtx).map_err(|_| "prais: singular X'X matrix".to_string())?;
        let mut beta = vec![0.0; k];
        for a in 0..k {
            for b in 0..k {
                beta[a] += inv[a][b] * xty[b];
            }
        }
        Ok((beta, inv))
    };

    let y_orig: Vec<f64> = obs.iter().map(|o| o.2).collect();
    let x_orig: Vec<Vec<f64>> = obs.iter().map(|o| o.3.clone()).collect();

    let dw_stat = |res: &[f64]| -> f64 {
        let num: f64 = res.windows(2).map(|w| (w[1] - w[0]).powi(2)).sum();
        let den: f64 = res.iter().map(|r| r * r).sum();
        if den > 0.0 {
            num / den
        } else {
            0.0
        }
    };

    // Iteration 0: OLS on untransformed data
    let (mut beta, _) = solve_normal(&x_orig, &y_orig)?;
    let mut u: Vec<f64> = (0..n_orig)
        .map(|i| {
            let yhat: f64 = x_orig[i].iter().zip(&beta).map(|(x, b)| x * b).sum();
            y_orig[i] - yhat
        })
        .collect();
    let dw_0 = dw_stat(&u);

    let est_rho = |res: &[f64]| -> f64 {
        let m = res.len();
        match rhotype {
            "freg" => {
                let num: f64 = (1..m).map(|t| res[t] * res[t - 1]).sum();
                let den: f64 = (1..m).map(|t| res[t] * res[t]).sum();
                if den > 0.0 { num / den } else { 0.0 }
            }
            "tscorr" => {
                let num: f64 = (1..m).map(|t| res[t] * res[t - 1]).sum();
                let den: f64 = res.iter().map(|r| r * r).sum();
                if den > 0.0 { num / den } else { 0.0 }
            }
            "dw" => 1.0 - 0.5 * dw_stat(res),
            _ => {
                // default "regress": u_t = rho * u_{t-1} + e_t
                let num: f64 = (1..m).map(|t| res[t] * res[t - 1]).sum();
                let den: f64 = (0..(m - 1)).map(|t| res[t] * res[t]).sum();
                if den > 0.0 { num / den } else { 0.0 }
            }
        }
    };

    let mut rho = 0.0;
    let max_iter = if twostep { 1 } else { 100 };
    let mut x_tr: Vec<Vec<f64>> = Vec::new();
    let mut y_tr: Vec<f64> = Vec::new();
    let mut xtx_inv = vec![vec![0.0; k]; k];

    for _ in 0..max_iter {
        let new_rho = est_rho(&u).clamp(-0.999999, 0.999999);
        let diff = (new_rho - rho).abs();
        rho = new_rho;

        x_tr.clear();
        y_tr.clear();
        if !corc {
            let s = (1.0 - rho * rho).max(0.0).sqrt();
            y_tr.push(s * y_orig[0]);
            x_tr.push(x_orig[0].iter().map(|&v| s * v).collect());
        }
        for t in 1..n_orig {
            y_tr.push(y_orig[t] - rho * y_orig[t - 1]);
            x_tr.push(
                (0..k)
                    .map(|j| x_orig[t][j] - rho * x_orig[t - 1][j])
                    .collect(),
            );
        }

        let (new_beta, inv) = solve_normal(&x_tr, &y_tr)?;
        beta = new_beta;
        xtx_inv = inv;

        // Recompute untransformed residuals u_t = y_t - X_t beta
        for i in 0..n_orig {
            let yhat: f64 = x_orig[i].iter().zip(&beta).map(|(x, b)| x * b).sum();
            u[i] = y_orig[i] - yhat;
        }
        if diff < 1e-8 {
            break;
        }
    }

    let n_eff = y_tr.len();
    let df_m = if noconstant { k } else { k.saturating_sub(1) };
    let df_r = n_eff.saturating_sub(k);
    let e_tr: Vec<f64> = (0..n_eff)
        .map(|i| {
            let yhat: f64 = x_tr[i].iter().zip(&beta).map(|(x, b)| x * b).sum();
            y_tr[i] - yhat
        })
        .collect();
    let rss: f64 = e_tr.iter().map(|r| r * r).sum();
    let y_mean = y_tr.iter().sum::<f64>() / (n_eff as f64);
    let tss: f64 = if noconstant {
        y_tr.iter().map(|&y| y * y).sum()
    } else {
        y_tr.iter().map(|&y| (y - y_mean).powi(2)).sum()
    };
    let mss = (tss - rss).max(0.0);
    let r2 = if tss > 0.0 { mss / tss } else { 0.0 };
    let r2_a = if df_r > 0 && n_eff > 1 {
        1.0 - (1.0 - r2) * ((n_eff - 1) as f64) / (df_r as f64)
    } else {
        r2
    };
    let s2 = if df_r > 0 { rss / (df_r as f64) } else { 0.0 };
    let rmse = s2.sqrt();
    let dw = dw_stat(&e_tr);

    let vcov = match vce {
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let mut meat = vec![vec![0.0; k]; k];
            for i in 0..n_eff {
                let ei2 = e_tr[i] * e_tr[i];
                for a in 0..k {
                    for b in 0..k {
                        meat[a][b] += ei2 * x_tr[i][a] * x_tr[i][b];
                    }
                }
            }
            let scale = (n_eff as f64) / (df_r.max(1) as f64);
            sandwich_matrix(&xtx_inv, &meat, scale)
        }
        _ => xtx_inv
            .iter()
            .map(|row| row.iter().map(|&v| v * s2).collect())
            .collect(),
    };
    let ses = diag_sqrt(&vcov);
    let f_stat = if df_m > 0 && df_r > 0 && s2 > 0.0 {
        Some((mss / (df_m as f64)) / s2)
    } else {
        None
    };

    let mut sample_mask = vec![false; dataset.rows.len()];
    let start_i = if corc { 1 } else { 0 };
    for o in obs.iter().skip(start_i) {
        sample_mask[o.1] = true;
    }

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("prais".to_string()));
    extra_e.insert("rho".to_string(), Cell::Number(rho));
    extra_e.insert("dw_0".to_string(), Cell::Number(dw_0));
    extra_e.insert("dw".to_string(), Cell::Number(dw));

    Ok(FittedRegression {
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
        n_obs: n_eff,
        df_m,
        df_r,
        df_a: None,
        absvar: None,
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: k,
        vce,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

/// Equation specification for `[R] sureg`.
pub struct SuregEqSpec {
    pub eq_name: String,
    pub depvar_col: usize,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub noconstant: bool,
}

/// Zellner's Seemingly Unrelated Regressions (`[R] sureg`, FGLS & iterated `isure`).
pub type SuregResult = (FittedRegression, Vec<Vec<f64>>, f64, usize);

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_sureg(
    dataset: &Dataset,
    equations: Vec<SuregEqSpec>,
    row_indices: &[usize],
    isure: bool,
    dfk: bool,
    dfk2: bool,
    small: bool,
) -> Result<SuregResult, String> {
    let m = equations.len();
    if m == 0 {
        return Err("sureg requires at least one equation".to_string());
    }

    // Build common nonmissing estimation sample across all equations
    let mut est_rows: Vec<usize> = Vec::new();
    let mut y_eqs: Vec<Vec<f64>> = vec![Vec::new(); m];
    let mut x_eqs: Vec<Vec<Vec<f64>>> = vec![Vec::new(); m];

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let mut row_ys = Vec::with_capacity(m);
        let mut row_xs = Vec::with_capacity(m);
        let mut ok = true;
        for eq in &equations {
            let Some(yv) = cells.get(eq.depvar_col).and_then(Cell::as_number) else {
                ok = false;
                break;
            };
            let mut xrow = Vec::with_capacity(eq.terms.len() + usize::from(!eq.noconstant));
            for term in &eq.terms {
                if let Some(xv) = term.eval(cells) {
                    xrow.push(xv);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                break;
            }
            if !eq.noconstant {
                xrow.push(1.0);
            }
            row_ys.push(yv);
            row_xs.push(xrow);
        }
        if ok {
            est_rows.push(row_idx);
            for eq_i in 0..m {
                y_eqs[eq_i].push(row_ys[eq_i]);
                x_eqs[eq_i].push(row_xs[eq_i].clone());
            }
        }
    }

    let n = est_rows.len();
    let k_eq: Vec<usize> = equations
        .iter()
        .map(|eq| eq.terms.len() + usize::from(!eq.noconstant))
        .collect();
    let k_total: usize = k_eq.iter().sum();
    if n <= k_eq.iter().copied().max().unwrap_or(0) {
        return Err("sureg: insufficient observations".to_string());
    }

    let mut eq_offsets: Vec<usize> = Vec::with_capacity(m);
    let mut off = 0usize;
    for &ki in &k_eq {
        eq_offsets.push(off);
        off += ki;
    }

    // Step 1: OLS each equation separately to get initial residuals
    let mut resids: Vec<Vec<f64>> = vec![vec![0.0; n]; m];
    let mut beta_all = vec![0.0; k_total];
    for eq_i in 0..m {
        let ki = k_eq[eq_i];
        let mut xtx = vec![vec![0.0; ki]; ki];
        let mut xty = vec![0.0; ki];
        for r in 0..n {
            let yr = y_eqs[eq_i][r];
            for a in 0..ki {
                let xa = x_eqs[eq_i][r][a];
                xty[a] += xa * yr;
                for b in a..ki {
                    xtx[a][b] += xa * x_eqs[eq_i][r][b];
                }
            }
        }
        for a in 0..ki {
            for b in 0..a {
                xtx[a][b] = xtx[b][a];
            }
        }
        let inv = invert_matrix(&xtx).map_err(|_| format!("sureg: singular X'X in equation {}", equations[eq_i].eq_name))?;
        let mut b_i = vec![0.0; ki];
        for a in 0..ki {
            for b in 0..ki {
                b_i[a] += inv[a][b] * xty[b];
            }
            beta_all[eq_offsets[eq_i] + a] = b_i[a];
        }
        for r in 0..n {
            let yhat: f64 = x_eqs[eq_i][r].iter().zip(&b_i).map(|(x, b)| x * b).sum();
            resids[eq_i][r] = y_eqs[eq_i][r] - yhat;
        }
    }

    // Precompute cross-equation X_i' X_j and X_i' y_j
    let mut xtx_blocks: Vec<Vec<Vec<Vec<f64>>>> = vec![vec![Vec::new(); m]; m];
    let mut xty_blocks: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); m]; m];
    for i in 0..m {
        for j in 0..m {
            let ki = k_eq[i];
            let kj = k_eq[j];
            let mut blk = vec![vec![0.0; kj]; ki];
            let mut rhs = vec![0.0; ki];
            for r in 0..n {
                let yj = y_eqs[j][r];
                for a in 0..ki {
                    let xa = x_eqs[i][r][a];
                    rhs[a] += xa * yj;
                    for b in 0..kj {
                        blk[a][b] += xa * x_eqs[j][r][b];
                    }
                }
            }
            xtx_blocks[i][j] = blk;
            xty_blocks[i][j] = rhs;
        }
    }

    let mean_df: f64 = k_eq.iter().map(|&ki| (n - ki) as f64).sum::<f64>() / (m as f64);
    let max_iter = if isure { 200 } else { 1 };
    let mut sigma = vec![vec![0.0; m]; m];
    let mut vcov = vec![vec![0.0; k_total]; k_total];

    for _ in 0..max_iter {
        for i in 0..m {
            for j in i..m {
                let dot: f64 = (0..n).map(|r| resids[i][r] * resids[j][r]).sum();
                let div = if dfk {
                    (((n - k_eq[i]) as f64) * ((n - k_eq[j]) as f64)).sqrt()
                } else if dfk2 {
                    mean_df
                } else {
                    n as f64
                };
                sigma[i][j] = dot / div;
                sigma[j][i] = sigma[i][j];
            }
        }
        let sigma_inv = invert_matrix(&sigma)
            .map_err(|_| "sureg: residual covariance matrix Sigma is singular".to_string())?;

        // Assemble full normal equations A * beta = rhs
        let mut a_mat = vec![vec![0.0; k_total]; k_total];
        let mut rhs_vec = vec![0.0; k_total];
        for i in 0..m {
            let oi = eq_offsets[i];
            let ki = k_eq[i];
            for j in 0..m {
                let oj = eq_offsets[j];
                let kj = k_eq[j];
                let sij = sigma_inv[i][j];
                for a in 0..ki {
                    rhs_vec[oi + a] += sij * xty_blocks[i][j][a];
                    for b in 0..kj {
                        a_mat[oi + a][oj + b] = sij * xtx_blocks[i][j][a][b];
                    }
                }
            }
        }
        let a_inv = invert_matrix(&a_mat)
            .map_err(|_| "sureg: normal equations matrix is singular".to_string())?;
        let mut new_beta = vec![0.0; k_total];
        for a in 0..k_total {
            for b in 0..k_total {
                new_beta[a] += a_inv[a][b] * rhs_vec[b];
            }
        }
        let max_diff = beta_all
            .iter()
            .zip(&new_beta)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        beta_all = new_beta;
        vcov = a_inv;

        // Update residuals
        for i in 0..m {
            let oi = eq_offsets[i];
            let ki = k_eq[i];
            for r in 0..n {
                let mut yhat = 0.0;
                for a in 0..ki {
                    yhat += x_eqs[i][r][a] * beta_all[oi + a];
                }
                resids[i][r] = y_eqs[i][r] - yhat;
            }
        }
        if max_diff < 1e-10 {
            break;
        }
    }

    // Breusch-Pagan test of independence uses the Sigma used in the GLS step
    // (first-stage OLS residuals for 1-step sure; converged Sigma for isure).
    let mut chi2_bp = 0.0;
    for i in 1..m {
        for j in 0..i {
            if sigma[i][i] > 0.0 && sigma[j][j] > 0.0 {
                let r_ij = sigma[i][j] / (sigma[i][i] * sigma[j][j]).sqrt();
                chi2_bp += (n as f64) * r_ij * r_ij;
            }
        }
    }
    // Update final residual covariance from the GLS residuals for the summary table.
    let mut final_sigma = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in i..m {
            let dot: f64 = (0..n).map(|r| resids[i][r] * resids[j][r]).sum();
            let div = if dfk {
                (((n - k_eq[i]) as f64) * ((n - k_eq[j]) as f64)).sqrt()
            } else if dfk2 {
                mean_df
            } else {
                n as f64
            };
            final_sigma[i][j] = dot / div;
            final_sigma[j][i] = final_sigma[i][j];
        }
    }
    let df_bp = m * (m.saturating_sub(1)) / 2;

    let mut full_names = Vec::with_capacity(k_total);
    let mut eq_names = Vec::with_capacity(m);
    for eq in &equations {
        eq_names.push(eq.eq_name.clone());
        for tname in &eq.term_names {
            full_names.push(format!("{}:{tname}", eq.eq_name));
        }
        if !eq.noconstant {
            full_names.push(format!("{}:_cons", eq.eq_name));
        }
    }
    let ses = diag_sqrt(&vcov);
    let mut sample_mask = vec![false; dataset.rows.len()];
    for &r in &est_rows {
        sample_mask[r] = true;
    }

    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String("sureg".to_string()));
    extra_e.insert(
        "method".to_string(),
        Cell::String(if isure { "isure" } else { "sure" }.to_string()),
    );
    extra_e.insert("eqnames".to_string(), Cell::String(eq_names.join(" ")));
    extra_e.insert("k_eq".to_string(), Cell::Number(m as f64));
    extra_e.insert("chi2_bp".to_string(), Cell::Number(chi2_bp));
    extra_e.insert("df_bp".to_string(), Cell::Number(df_bp as f64));
    if small {
        extra_e.insert("small".to_string(), Cell::String("small".to_string()));
    }

    let fitted = FittedRegression {
        kind: ModelKind::Mlogit, // uses full_names as-is (eq:var format)
        depvar_col: equations[0].depvar_col,
        depvar_name: eq_names.join(" "),
        term_names: full_names,
        terms: Vec::new(),
        coefs: beta_all,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: k_total.saturating_sub(m),
        df_r: if small { k_eq.iter().map(|&ki| n.saturating_sub(ki)).sum() } else { 0 },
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
        rank: k_total,
        vce: VceMode::Oim,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    };

    Ok((fitted, final_sigma, chi2_bp, df_bp))
}
