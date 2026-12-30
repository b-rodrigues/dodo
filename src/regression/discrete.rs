use super::*;


#[allow(clippy::too_many_arguments)]
pub fn fit_binary_mle(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    kind: ModelKind,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    fit_binary_mle_impl(dataset, depvar, rhs_tokens, mask, noconstant, vce, kind, weights, false, false, None)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_binary_mle_with_offset(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    kind: ModelKind,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
    offset_is_log: bool,
) -> Result<FittedRegression, String> {
    let offset = offset_col.map(|c| (c, offset_is_log));
    fit_binary_mle_impl(dataset, depvar, rhs_tokens, mask, noconstant, vce, kind, weights, false, false, offset)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_binary_mle_asis(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    kind: ModelKind,
    weights: Option<WeightSpec>,
    asis: bool,
) -> Result<FittedRegression, String> {
    fit_binary_mle_impl(dataset, depvar, rhs_tokens, mask, noconstant, vce, kind, weights, false, asis, None)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_fractional_mle(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    kind: ModelKind,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    fit_binary_mle_impl(dataset, depvar, rhs_tokens, mask, noconstant, vce, kind, weights, true, false, None)
}

#[allow(clippy::too_many_arguments)]
fn fit_binary_mle_impl(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
    kind: ModelKind,
    weights: Option<WeightSpec>,
    fractional: bool,
    asis: bool,
    offset: Option<(usize, bool)>,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let wt_col = weights.map(|w| w.col);
    let wt_kind = weights.map(|w| w.kind);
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
        if let Some(wc) = wt_col {
            match row[wc].as_number() {
                Some(w) if w > 0.0 => {}
                _ => continue,
            }
        }
        if let Some((ocol, is_log)) = offset {
            let Some(ov) = row[ocol].as_number() else {
                continue;
            };
            if is_log && ov <= 0.0 {
                continue;
            }
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    let mut wt: Vec<f64> = est_rows
        .iter()
        .map(|&r| wt_col.and_then(|c| dataset.rows[r][c].as_number()).unwrap_or(1.0))
        .collect();
    let n_w: f64 = wt.iter().sum();
    let (term_names, terms) =
        expand_rhs_design_with_cons(dataset, rhs_tokens, &est_rows, !noconstant)?;

    let p = terms.len() + if noconstant { 0 } else { 1 };
    if p == 0 {
        return Err("model requires at least one regressor or constant".to_string());
    }
    if n < p {
        return Err(format!("insufficient observations ({n}) for {p} parameters"));
    }

    let mut x = vec![vec![0.0_f64; p]; n];
    let mut y = vec![0.0_f64; n];
    let mut off_vec = vec![0.0_f64; n];
    let mut n_pos = 0usize;
    let mut n_pos_w = 0.0_f64;
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        let yv = row[depvar_col].as_number().unwrap();
        if let Some((ocol, is_log)) = offset {
            let ov = row[ocol].as_number().unwrap();
            off_vec[i] = if is_log { ov.ln() } else { ov };
        }
        if fractional {
            if !(0.0..=1.0).contains(&yv) {
                return Err(crate::errors::rc_err(
                    459,
                    "dependent variable must be between 0 and 1",
                ));
            }
            y[i] = yv;
            if yv > 0.0 {
                n_pos += 1;
            }
            n_pos_w += wt[i] * yv;
        } else if yv != 0.0 {
            y[i] = 1.0;
            n_pos += 1;
            n_pos_w += wt[i];
        }
        for (j, term) in terms.iter().enumerate() {
            x[i][j] = term.eval(row).unwrap();
        }
        if !noconstant {
            x[i][p - 1] = 1.0;
        }
    }
    if fractional {
        if n_pos_w <= 0.0 || n_pos_w >= n_w {
            return Err("outcome does not vary".to_string());
        }
    } else if n_pos == 0 || n_pos == n {
        return Err("outcome does not vary; remember: 0 = negative outcome, all other nonmissing values = positive outcome".to_string());
    }

    // Detect perfect-prediction indicator terms (e.g. `1.repair` predicting `foreign == 0`
    // in `repair.dta`) when not in `asis` or `fractional` mode, matching Stata's logit/probit.
    let mut pp_rules: Vec<(usize, f64)> = Vec::new();
    let mut pp_notes: Vec<String> = Vec::new();
    let mut dropped_term_cols: Vec<usize> = Vec::new();
    if !fractional && !asis && matches!(kind, ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog) {
        let mut keep_row = vec![true; n];
        loop {
            let mut found_any = false;
            for j in 0..terms.len() {
                if dropped_term_cols.contains(&j) {
                    continue;
                }
                let is_indicator = matches!(terms[j], DesignTerm::Indicator { .. });
                if !is_indicator {
                    continue;
                }
                let mut cnt1 = 0usize;
                let mut pos1 = 0usize;
                for i in 0..n {
                    if keep_row[i] && (x[i][j] - 1.0).abs() < 1e-12 {
                        cnt1 += 1;
                        if y[i] > 0.5 {
                            pos1 += 1;
                        }
                    }
                }
                if cnt1 > 0 && (pos1 == 0 || pos1 == cnt1) {
                    let pred_val = if pos1 == 0 { 0.0 } else { 1.0 };
                    let outcome_lbl = if pos1 == 0 { "failure" } else { "success" };
                    let tname = &term_names[j];
                    pp_notes.push(format!(
                        "note: {tname} != 0 predicts {outcome_lbl} perfectly;\n      {tname} omitted and {cnt1} obs not used."
                    ));
                    pp_rules.push((j, pred_val));
                    dropped_term_cols.push(j);
                    for i in 0..n {
                        if keep_row[i] && (x[i][j] - 1.0).abs() < 1e-12 {
                            keep_row[i] = false;
                            sample_mask[est_rows[i]] = false;
                        }
                    }
                    found_any = true;
                }
            }
            if !found_any {
                break;
            }
        }
        if !dropped_term_cols.is_empty() {
            let mut new_rows = Vec::new();
            let mut new_x = Vec::new();
            let mut new_y = Vec::new();
            let mut new_wt = Vec::new();
            let mut new_off = Vec::new();
            for i in 0..n {
                if keep_row[i] {
                    new_rows.push(est_rows[i]);
                    new_x.push(x[i].clone());
                    new_y.push(y[i]);
                    new_wt.push(wt[i]);
                    new_off.push(off_vec[i]);
                }
            }
            est_rows = new_rows;
            x = new_x;
            y = new_y;
            wt = new_wt;
            off_vec = new_off;
        }
    }
    let n = est_rows.len();
    debug_assert_eq!(off_vec.len(), n);
    let n_w: f64 = wt.iter().sum();
    let n_pos_w: f64 = y.iter().zip(&wt).map(|(&yi, &wi)| yi * wi).sum();
    if n == 0 || n_pos_w <= 0.0 || n_pos_w >= n_w {
        return Err("outcome does not vary; remember: 0 = negative outcome, all other nonmissing values = positive outcome".to_string());
    }

    let p_bar = n_pos_w / n_w;
    let ll_0 = n_pos_w * p_bar.ln() + (n_w - n_pos_w) * (1.0 - p_bar).ln();

    // Newton-Raphson / Fisher scoring with step-halving.
    // Identify full-rank columns before Newton-Raphson (keeping _cons first so
    // redundant dummies are omitted rather than the intercept, matching Stata).
    let col_order: Vec<usize> = if !noconstant {
        let mut ord = Vec::with_capacity(p);
        ord.push(p - 1);
        for c in 0..(p - 1) {
            if !dropped_term_cols.contains(&c) {
                ord.push(c);
            }
        }
        ord
    } else {
        (0..p).filter(|c| !dropped_term_cols.contains(c)).collect()
    };
    let x_ordered: Vec<Vec<f64>> = x
        .iter()
        .map(|row| col_order.iter().map(|&c| row[c]).collect())
        .collect();
    let (_, r_coll, _) = solve_ols_qr(x_ordered, vec![0.0; n]);
    let mut active_cols: Vec<usize> = Vec::new();
    for (pos, &orig_col) in col_order.iter().enumerate() {
        if r_coll[pos][pos] != 0.0 {
            active_cols.push(orig_col);
        } else if orig_col < term_names.len() {
            pp_notes.push(format!(
                "note: {} omitted because of collinearity.",
                term_names[orig_col]
            ));
        }
    }
    active_cols.sort_unstable();
    let k_act = active_cols.len();
    if k_act == 0 {
        return Err("all predictors are collinear".to_string());
    }
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let mut beta_sub = vec![0.0; k_act];
    if !noconstant {
        if let Some(cons_pos) = active_cols.iter().position(|&c| c == p - 1) {
            beta_sub[cons_pos] = match kind {
                ModelKind::Logit => (p_bar / (1.0 - p_bar)).ln(),
                ModelKind::Probit => normal_inv_cdf(p_bar),
                ModelKind::Cloglog => (-(1.0 - p_bar).ln()).ln(),
                _ => 0.0,
            };
        }
    }

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = off_vec[i];
            for j in 0..k_act {
                eta += x_sub[i][j] * b[j];
            }
            let pr = match kind {
                ModelKind::Logit => logistic(eta),
                ModelKind::Probit => normal_cdf(eta),
                ModelKind::Cloglog => 1.0 - (-eta.clamp(-30.0, 10.0).exp()).exp(),
                _ => 0.5,
            }
            .clamp(1e-15, 1.0 - 1e-15);
            ll += wt[i] * (y[i] * pr.ln() + (1.0 - y[i]) * (1.0 - pr).ln());
        }
        ll
    };

    let mut current_ll = eval_ll(&beta_sub);
    let mut converged = false;
    let mut info_sub: Vec<Vec<f64>>;
    let mut row_scores = vec![0.0; n];

    for _iter in 0..100 {
        info_sub = vec![vec![0.0; k_act]; k_act];
        let mut grad = vec![0.0; k_act];
        for i in 0..n {
            let mut eta = off_vec[i];
            for j in 0..k_act {
                eta += x_sub[i][j] * beta_sub[j];
            }
            let (s_i, w_i) = match kind {
                ModelKind::Logit => {
                    let pr = logistic(eta).clamp(1e-15, 1.0 - 1e-15);
                    (y[i] - pr, pr * (1.0 - pr))
                }
                ModelKind::Probit => {
                    let pr = normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                    let phi = normal_pdf(eta);
                    let denom = (pr * (1.0 - pr)).max(1e-15);
                    ((y[i] - pr) * phi / denom, (phi * phi) / denom)
                }
                ModelKind::Cloglog => {
                    let e = eta.clamp(-30.0, 10.0).exp();
                    let om = (-e).exp();
                    let pr = (1.0 - om).clamp(1e-15, 1.0 - 1e-15);
                    if y[i] > 0.5 {
                        let s = e * om / pr;
                        let w = (e * om * (e - pr) / (pr * pr)).max(1e-12);
                        (s, w)
                    } else {
                        (-e, e.max(1e-12))
                    }
                }
                _ => (0.0, 1.0),
            };
            row_scores[i] = s_i;
            for j in 0..k_act {
                grad[j] += wt[i] * s_i * x_sub[i][j];
                let wx = wt[i] * w_i * x_sub[i][j];
                for k in j..k_act {
                    info_sub[j][k] += wx * x_sub[i][k];
                }
            }
        }
        #[allow(clippy::needless_range_loop)]
        for j in 0..k_act {
            for k in 0..j {
                info_sub[j][k] = info_sub[k][j];
            }
        }

        let step = match solve_linear_system(&info_sub, &grad) {
            Ok(s) => s,
            Err(e) => {
                if asis && _iter > 0 {
                    converged = true;
                    break;
                }
                if _iter > 0 && matches!(kind, ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog) {
                    break;
                }
                return Err(e);
            }
        };
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_beta = beta_sub.clone();
        let mut next_ll = current_ll;
        for _ in 0..25 {
            for j in 0..k_act {
                next_beta[j] = beta_sub[j] + alpha * step[j];
            }
            next_ll = eval_ll(&next_beta);
            if next_ll >= current_ll - 1e-12 {
                break;
            }
            alpha *= 0.5;
        }
        beta_sub = next_beta;
        let ll_diff = (next_ll - current_ll).abs();
        let ll_rel = ll_diff / (current_ll.abs() + 1.0);
        current_ll = next_ll;
        if max_step < 1e-9
            || (max_step < 1e-7 && ll_rel < 1e-12)
            || (max_step < 1e-6 && ll_rel < 1e-14)
            || (asis && ll_diff < 1e-10)
        {
            converged = true;
            break;
        }
    }

    if !converged && !asis && !matches!(kind, ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog) {
        return Err("maximum likelihood estimation did not converge".to_string());
    }

    // Recompute final Fisher information & observation scores at converged beta.
    info_sub = vec![vec![0.0; k_act]; k_act];
    for i in 0..n {
        let mut eta = off_vec[i];
        for j in 0..k_act {
            eta += x_sub[i][j] * beta_sub[j];
        }
        let (s_i, w_i) = match kind {
            ModelKind::Logit => {
                let pr = logistic(eta).clamp(1e-15, 1.0 - 1e-15);
                (y[i] - pr, pr * (1.0 - pr))
            }
            ModelKind::Probit => {
                let pr = normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                let phi = normal_pdf(eta);
                let denom = (pr * (1.0 - pr)).max(1e-15);
                let score = (y[i] - pr) * phi / denom;
                let w = {
                    // Exact observed negative Hessian weight (Stata default OIM).
                    let _ = fractional;
                    let r1 = phi / pr;
                    let r0 = phi / (1.0 - pr);
                    y[i] * r1 * (r1 + eta) + (1.0 - y[i]) * r0 * (r0 - eta)
                };
                (score, w)
            }
            ModelKind::Cloglog => {
                let e = eta.clamp(-30.0, 10.0).exp();
                let om = (-e).exp();
                let pr = (1.0 - om).clamp(1e-15, 1.0 - 1e-15);
                if y[i] > 0.5 {
                    let s = e * om / pr;
                    let w = (e * om * (e - pr) / (pr * pr)).max(1e-12);
                    (s, w)
                } else {
                    (-e, e.max(1e-12))
                }
            }
            _ => (0.0, 1.0),
        };
        row_scores[i] = s_i;
        for j in 0..k_act {
            let wx = wt[i] * w_i * x_sub[i][j];
            for k in 0..k_act {
                info_sub[j][k] += wx * x_sub[i][k];
            }
        }
    }
    let bread_sub = match invert_matrix(&info_sub) {
        Ok(inv) => inv,
        Err(e) => {
            if !asis && converged {
                return Err(e);
            }
            let good: Vec<usize> = (0..k_act)
                .filter(|&j| info_sub[j][j] > 1e-10)
                .collect();
            let mut full_inv = vec![vec![0.0; k_act]; k_act];
            if !good.is_empty() {
                let sub: Vec<Vec<f64>> = good
                    .iter()
                    .map(|&r| good.iter().map(|&c| info_sub[r][c]).collect())
                    .collect();
                if let Ok(sub_inv) = invert_matrix(&sub) {
                    for (ri, &r) in good.iter().enumerate() {
                        for (ci, &c) in good.iter().enumerate() {
                            full_inv[r][c] = sub_inv[ri][ci];
                        }
                    }
                }
            }
            full_inv
        }
    };
    let mut beta = vec![0.0; p];
    let mut bread = vec![vec![0.0; p]; p];
    for (ai, &orig_i) in active_cols.iter().enumerate() {
        beta[orig_i] = beta_sub[ai];
        for (aj, &orig_j) in active_cols.iter().enumerate() {
            bread[orig_i][orig_j] = bread_sub[ai][aj];
        }
    }

    // pweights imply a robust (sandwich) variance, as in Stata
    let vce = if matches!(wt_kind, Some(WeightKind::PWeight)) && vce == VceMode::Oim { VceMode::Robust } else { vce };
    let (vcov, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let n_scale = if matches!(wt_kind, Some(WeightKind::FWeight)) { n_w } else { n as f64 };
            let scale = n_scale / (n_scale - 1.0);
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let wq = if matches!(wt_kind, Some(WeightKind::FWeight)) { wt[i] } else { wt[i] * wt[i] };
                let s2 = wq * row_scores[i] * row_scores[i];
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
                    sc[j] += wt[i] * row_scores[i] * x[i][j];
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

    let mut extra_e = HashMap::new();
    if !pp_rules.is_empty() {
        let rules_str = pp_rules
            .iter()
            .map(|(j, pv)| format!("{j}={pv:.0}"))
            .collect::<Vec<_>>()
            .join(";");
        extra_e.insert("pp_rules".to_string(), Cell::String(rules_str));
    }
    if !pp_notes.is_empty() {
        extra_e.insert("pp_notes".to_string(), Cell::String(pp_notes.join("\n")));
    }
    // Count completely determined failures/successes (Stata e(N_cdf) / e(N_cds)).
    let mut n_cdf = 0usize;
    let mut n_cds = 0usize;
    if matches!(kind, ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog) {
        for (i, row) in x_sub.iter().enumerate().take(n) {
            let mut eta = off_vec[i];
            for (x, b) in row.iter().zip(beta_sub.iter().take(k_act)) {
                eta += x * b;
            }
            let pr = match kind {
                ModelKind::Logit => logistic(eta),
                ModelKind::Probit => normal_cdf(eta),
                _ => 1.0 - (-eta.clamp(-40.0, 40.0).exp()).exp(),
            };
            // Stata flags completely determined outcomes at |xb| >= 18 (p <= 1/(1+e^18) ≈ 1.523e-8).
            if pr <= 1.523e-8 {
                n_cdf += 1;
            } else if pr >= 1.0 - 1.523e-8 {
                n_cds += 1;
            }
        }
    }
    extra_e.insert("N_cdf".to_string(), Cell::Number(n_cdf as f64));
    extra_e.insert("N_cds".to_string(), Cell::Number(n_cds as f64));
    extra_e.insert("converged".to_string(), Cell::Number(if converged || asis { 1.0 } else { 0.0 }));

    Ok(FittedRegression {
        kind,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs: beta,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: if matches!(wt_kind, Some(WeightKind::FWeight | WeightKind::IWeight)) { n_w.round() as usize } else { n },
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
        offset_col: offset.map(|(c, _)| c),
        offset_is_log: offset.is_some_and(|(_, is_log)| is_log),
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_ologit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let p_x = terms.len();
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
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
        let ov = if let Some(ocol) = offset_col {
            let Some(raw) = cells[ocol].as_number() else {
                continue;
            };
            raw
        } else {
            0.0
        };
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p_x);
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
        x.push(xrow);
        y_raw.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y_raw.len();
    if n < 3 {
        return Err("insufficient observations".to_string());
    }

    // Collect distinct sorted categories
    let mut categories: Vec<f64> = Vec::new();
    for &yv in &y_raw {
        if !categories.iter().any(|&c| (c - yv).abs() < 1e-9) {
            categories.push(yv);
        }
    }
    categories.sort_by(|a, b| a.total_cmp(b));
    let n_cats = categories.len();
    if n_cats < 2 {
        return Err("ologit: outcome does not vary".to_string());
    }
    let n_cuts = n_cats - 1;
    let y_idx: Vec<usize> = y_raw
        .iter()
        .map(|&yv| {
            categories
                .iter()
                .position(|&c| (c - yv).abs() < 1e-9)
                .unwrap()
        })
        .collect();

    // Null log-likelihood and empirical cutpoints
    let mut cat_w = vec![0.0; n_cats];
    let mut sum_w = 0.0;
    for i in 0..n {
        cat_w[y_idx[i]] += w_vec[i];
        sum_w += w_vec[i];
    }
    let ll_0: f64 = cat_w
        .iter()
        .filter(|&&cw| cw > 0.0)
        .map(|&cw| cw * (cw / sum_w).ln())
        .sum();

    // Collinearity detection on X with constant column first (so constant-collinear regressors are dropped)
    let mut active_x: Vec<usize> = Vec::new();
    if p_x > 0 {
        let a_qr: Vec<Vec<f64>> = x
            .iter()
            .map(|row| {
                let mut r = Vec::with_capacity(p_x + 1);
                r.push(1.0);
                r.extend_from_slice(row);
                r
            })
            .collect();
        let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
        for j in 0..p_x {
            let qr_col = j + 1;
            if qr_col < r_qr.len() && r_qr[qr_col][qr_col].abs() > 1e-10 {
                active_x.push(j);
            }
        }
    }
    let k_x = active_x.len();
    let d_act = k_x + n_cuts;

    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_x.iter().map(|&c| row[c]).collect())
        .collect();

    // Initialize theta = [0..0, empirical log-odds cutpoints]
    let mut theta = vec![0.0; d_act];
    let mut cum = 0.0;
    for c in 0..n_cuts {
        cum += cat_w[c] / sum_w;
        let cp = cum.clamp(1e-6, 1.0 - 1e-6);
        theta[k_x + c] = (cp / (1.0 - cp)).ln();
    }

    let eval_ll = |th: &[f64]| -> f64 {
        for c in 1..n_cuts {
            if th[k_x + c] <= th[k_x + c - 1] + 1e-12 {
                return f64::NEG_INFINITY;
            }
        }
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * th[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts {
                logistic(th[k_x + k] - eta)
            } else {
                1.0
            };
            let f_l = if k > 0 {
                logistic(th[k_x + k - 1] - eta)
            } else {
                0.0
            };
            let prob = f_u - f_l;
            if prob <= 1e-15 {
                return f64::NEG_INFINITY;
            }
            ll += w_vec[i] * prob.ln();
        }
        ll
    };

    let mut current_ll = eval_ll(&theta);
    let mut converged = false;
    for _iter in 0..80 {
        let mut grad = vec![0.0; d_act];
        let mut hess = vec![vec![0.0; d_act]; d_act];
        for i in 0..n {
            let wi = w_vec[i];
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * theta[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts {
                logistic(theta[k_x + k] - eta)
            } else {
                1.0
            };
            let f_l = if k > 0 {
                logistic(theta[k_x + k - 1] - eta)
            } else {
                0.0
            };
            let prob = (f_u - f_l).max(1e-15);
            let d_u = if k < n_cuts { f_u * (1.0 - f_u) } else { 0.0 };
            let d_l = if k > 0 { f_l * (1.0 - f_l) } else { 0.0 };
            let dp_u = d_u * (1.0 - 2.0 * f_u);
            let dp_l = d_l * (1.0 - 2.0 * f_l);

            // Gradient: dl/d(eta) = F_u + F_l - 1
            let g_eta = wi * (f_u + f_l - 1.0);
            for j in 0..k_x {
                grad[j] += g_eta * x_sub[i][j];
            }
            if k < n_cuts {
                grad[k_x + k] += wi * (d_u / prob);
            }
            if k > 0 {
                grad[k_x + k - 1] -= wi * (d_l / prob);
            }

            // Negative Hessian
            let h_ee = wi * (d_u + d_l);
            for j in 0..k_x {
                let xij = x_sub[i][j];
                for m in j..k_x {
                    hess[j][m] += h_ee * xij * x_sub[i][m];
                }
                if k < n_cuts {
                    hess[j][k_x + k] -= wi * d_u * xij;
                }
                if k > 0 {
                    hess[j][k_x + k - 1] -= wi * d_l * xij;
                }
            }
            if k < n_cuts {
                hess[k_x + k][k_x + k] += wi * ((d_u * d_u) / (prob * prob) - dp_u / prob);
            }
            if k > 0 {
                hess[k_x + k - 1][k_x + k - 1] += wi * ((d_l * d_l) / (prob * prob) + dp_l / prob);
            }
            if k > 0 && k < n_cuts {
                let cross = -wi * (d_u * d_l) / (prob * prob);
                hess[k_x + k - 1][k_x + k] += cross;
            }
        }
        for j in 0..d_act {
            for m in 0..j {
                hess[j][m] = hess[m][j];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_theta = theta.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..d_act {
                next_theta[j] = theta[j] + alpha * step[j];
            }
            let cand_ll = eval_ll(&next_theta);
            if cand_ll.is_finite() && cand_ll >= current_ll - 1e-12 {
                next_ll = cand_ll;
                break;
            }
            alpha *= 0.5;
        }
        let ll_diff = (next_ll - current_ll).abs();
        theta = next_theta;
        current_ll = next_ll;
        if max_step * alpha < 1e-10 || ll_diff < 1e-12 {
            converged = true;
            break;
        }
    }
    if !converged {
        return Err("ologit did not converge".to_string());
    }

    // Final negative Hessian and per-observation score vectors
    let mut hess_sub = vec![vec![0.0; d_act]; d_act];
    let mut obs_scores = vec![vec![0.0; d_act]; n];
    for i in 0..n {
        let wi = w_vec[i];
        let mut eta = o_vec[i];
        for j in 0..k_x {
            eta += x_sub[i][j] * theta[j];
        }
        let k = y_idx[i];
        let f_u = if k < n_cuts {
            logistic(theta[k_x + k] - eta)
        } else {
            1.0
        };
        let f_l = if k > 0 {
            logistic(theta[k_x + k - 1] - eta)
        } else {
            0.0
        };
        let prob = (f_u - f_l).max(1e-15);
        let d_u = if k < n_cuts { f_u * (1.0 - f_u) } else { 0.0 };
        let d_l = if k > 0 { f_l * (1.0 - f_l) } else { 0.0 };
        let dp_u = d_u * (1.0 - 2.0 * f_u);
        let dp_l = d_l * (1.0 - 2.0 * f_l);

        let g_eta = wi * (f_u + f_l - 1.0);
        for j in 0..k_x {
            obs_scores[i][j] = g_eta * x_sub[i][j];
        }
        if k < n_cuts {
            obs_scores[i][k_x + k] = wi * (d_u / prob);
        }
        if k > 0 {
            obs_scores[i][k_x + k - 1] = -wi * (d_l / prob);
        }

        let h_ee = wi * (d_u + d_l);
        for j in 0..k_x {
            let xij = x_sub[i][j];
            for m in j..k_x {
                hess_sub[j][m] += h_ee * xij * x_sub[i][m];
            }
            if k < n_cuts {
                hess_sub[j][k_x + k] -= wi * d_u * xij;
            }
            if k > 0 {
                hess_sub[j][k_x + k - 1] -= wi * d_l * xij;
            }
        }
        if k < n_cuts {
            hess_sub[k_x + k][k_x + k] += wi * ((d_u * d_u) / (prob * prob) - dp_u / prob);
        }
        if k > 0 {
            hess_sub[k_x + k - 1][k_x + k - 1] += wi * ((d_l * d_l) / (prob * prob) + dp_l / prob);
        }
        if k > 0 && k < n_cuts {
            hess_sub[k_x + k - 1][k_x + k] -= wi * (d_u * d_l) / (prob * prob);
        }
    }
    for j in 0..d_act {
        for m in 0..j {
            hess_sub[j][m] = hess_sub[m][j];
        }
    }
    let bread_sub = invert_matrix(&hess_sub)?;

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for m in 0..d_act {
                        meat[j][m] += s[j] * s[m];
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
                    for m in 0..d_act {
                        meat[j][m] += u[j] * u[m];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    // Expand back to full p_x + n_cuts parameter vector
    let d_full = p_x + n_cuts;
    let mut full_map = Vec::with_capacity(d_act);
    for &c in &active_x {
        full_map.push(c);
    }
    for c in 0..n_cuts {
        full_map.push(p_x + c);
    }
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for (ai, &fi) in full_map.iter().enumerate() {
        coefs[fi] = theta[ai];
        for (aj, &fj) in full_map.iter().enumerate() {
            vcov[fi][fj] = vcov_sub[ai][aj];
        }
    }
    let ses = diag_sqrt(&vcov);

    let mut full_names = term_names;
    for c in 1..=n_cuts {
        full_names.push(format!("/cut{c}"));
    }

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
        kind: ModelKind::Ologit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: effective_n,
        df_m: k_x,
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
        offset_is_log: false,
        categories,
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_mlogit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    noconstant: bool,
    base_outcome_opt: Option<f64>,
    vce: VceMode,
    weights: Option<WeightSpec>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    let k_per_eq = terms.len() + if noconstant { 0 } else { 1 };
    if k_per_eq == 0 {
        return Err("mlogit requires at least one regressor or constant".to_string());
    }

    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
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
        let mut xrow = Vec::with_capacity(k_per_eq);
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
        y_raw.push(yv);
        w_vec.push(wv);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y_raw.len();
    if n < 3 {
        return Err("insufficient observations".to_string());
    }

    let mut categories: Vec<f64> = Vec::new();
    for &yv in &y_raw {
        if !categories.iter().any(|&c| (c - yv).abs() < 1e-9) {
            categories.push(yv);
        }
    }
    categories.sort_by(|a, b| a.total_cmp(b));
    let n_cats = categories.len();
    if n_cats < 2 {
        return Err("mlogit: outcome does not vary".to_string());
    }

    let mut cat_w = vec![0.0; n_cats];
    let mut sum_w = 0.0;
    for i in 0..n {
        let pos = categories
            .iter()
            .position(|&c| (c - y_raw[i]).abs() < 1e-9)
            .unwrap();
        cat_w[pos] += w_vec[i];
        sum_w += w_vec[i];
    }

    let base_idx = if let Some(req) = base_outcome_opt {
        categories
            .iter()
            .position(|&c| (c - req).abs() < 1e-9)
            .ok_or_else(|| format!("baseoutcome({req}) not found in {depvar_name}"))?
    } else {
        // Default: most frequent outcome (tie-break smallest value)
        let mut best_idx = 0;
        let mut best_w = cat_w[0];
        for (idx, &cw) in cat_w.iter().enumerate().skip(1) {
            if cw > best_w {
                best_w = cw;
                best_idx = idx;
            }
        }
        best_idx
    };
    let base_outcome = categories[base_idx];
    let non_base: Vec<f64> = categories
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != base_idx)
        .map(|(_, &c)| c)
        .collect();
    let n_eq = non_base.len();

    // Map each observation to Some(eq_idx) if non-base, None if base
    let y_eq: Vec<Option<usize>> = y_raw
        .iter()
        .map(|&yv| {
            if (yv - base_outcome).abs() < 1e-9 {
                None
            } else {
                non_base.iter().position(|&c| (c - yv).abs() < 1e-9)
            }
        })
        .collect();

    let ll_0: f64 = if !noconstant {
        cat_w
            .iter()
            .filter(|&&cw| cw > 0.0)
            .map(|&cw| cw * (cw / sum_w).ln())
            .sum()
    } else {
        -sum_w * (n_cats as f64).ln()
    };

    // Collinearity detection on X putting _cons first
    let mut qr_order: Vec<usize> = Vec::with_capacity(k_per_eq);
    if !noconstant {
        qr_order.push(k_per_eq - 1);
        qr_order.extend(0..(k_per_eq - 1));
    } else {
        qr_order.extend(0..k_per_eq);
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
        return Err("mlogit: all regressors are collinear".to_string());
    }
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_cols.iter().map(|&c| row[c]).collect())
        .collect();

    let d_act = n_eq * k_act;
    let mut beta_sub = vec![0.0; d_act];
    if !noconstant {
        if let Some(cpos) = active_cols.iter().position(|&c| c == k_per_eq - 1) {
            let base_w = cat_w[base_idx].max(1e-12);
            for (m, &cat_val) in non_base.iter().enumerate() {
                let cidx = categories
                    .iter()
                    .position(|&c| (c - cat_val).abs() < 1e-9)
                    .unwrap();
                beta_sub[m * k_act + cpos] = (cat_w[cidx].max(1e-12) / base_w).ln();
            }
        }
    }

    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        let mut etas = vec![0.0; n_eq];
        for i in 0..n {
            let mut max_eta = 0.0_f64;
            for m in 0..n_eq {
                let mut e = 0.0;
                for j in 0..k_act {
                    e += x_sub[i][j] * b[m * k_act + j];
                }
                if e > max_eta {
                    max_eta = e;
                }
                etas[m] = e;
            }
            let mut denom = (-max_eta).exp();
            for m in 0..n_eq {
                denom += (etas[m] - max_eta).exp();
            }
            let log_denom = max_eta + denom.ln();
            let chosen_eta = match y_eq[i] {
                Some(m) => etas[m],
                None => 0.0,
            };
            ll += w_vec[i] * (chosen_eta - log_denom);
        }
        ll
    };

    let mut current_ll = eval_ll(&beta_sub);
    let mut converged = false;
    let mut probs = vec![0.0; n_eq];
    for _iter in 0..80 {
        let mut grad = vec![0.0; d_act];
        let mut hess = vec![vec![0.0; d_act]; d_act];
        for i in 0..n {
            let wi = w_vec[i];
            let mut max_eta = 0.0_f64;
            for m in 0..n_eq {
                let mut e = 0.0;
                for j in 0..k_act {
                    e += x_sub[i][j] * beta_sub[m * k_act + j];
                }
                if e > max_eta {
                    max_eta = e;
                }
                probs[m] = e;
            }
            let mut denom = (-max_eta).exp();
            for m in 0..n_eq {
                let ex = (probs[m] - max_eta).exp();
                probs[m] = ex;
                denom += ex;
            }
            for m in 0..n_eq {
                probs[m] /= denom;
            }
            for m in 0..n_eq {
                let ind = if y_eq[i] == Some(m) { 1.0 } else { 0.0 };
                let s = wi * (ind - probs[m]);
                let m_off = m * k_act;
                for j in 0..k_act {
                    grad[m_off + j] += s * x_sub[i][j];
                }
                for l in m..n_eq {
                    let h_ml = wi * probs[m] * (if m == l { 1.0 } else { 0.0 } - probs[l]);
                    let l_off = l * k_act;
                    for j in 0..k_act {
                        let xij = x_sub[i][j];
                        for k in 0..k_act {
                            hess[m_off + j][l_off + k] += h_ml * xij * x_sub[i][k];
                        }
                    }
                }
            }
        }
        for r in 0..d_act {
            for c in 0..r {
                hess[r][c] = hess[c][r];
            }
        }
        let step = solve_linear_system(&hess, &grad)?;
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

        let mut alpha = 1.0;
        let mut next_beta = beta_sub.clone();
        let mut next_ll = current_ll;
        while alpha >= 1e-6 {
            for j in 0..d_act {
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
        return Err("mlogit did not converge".to_string());
    }

    // Final negative Hessian and per-observation scores
    let mut hess_sub = vec![vec![0.0; d_act]; d_act];
    let mut obs_scores = vec![vec![0.0; d_act]; n];
    for i in 0..n {
        let wi = w_vec[i];
        let mut max_eta = 0.0_f64;
        for m in 0..n_eq {
            let mut e = 0.0;
            for j in 0..k_act {
                e += x_sub[i][j] * beta_sub[m * k_act + j];
            }
            if e > max_eta {
                max_eta = e;
            }
            probs[m] = e;
        }
        let mut denom = (-max_eta).exp();
        for m in 0..n_eq {
            let ex = (probs[m] - max_eta).exp();
            probs[m] = ex;
            denom += ex;
        }
        for m in 0..n_eq {
            probs[m] /= denom;
        }
        for m in 0..n_eq {
            let ind = if y_eq[i] == Some(m) { 1.0 } else { 0.0 };
            let s = wi * (ind - probs[m]);
            let m_off = m * k_act;
            for j in 0..k_act {
                obs_scores[i][m_off + j] = s * x_sub[i][j];
            }
            for l in m..n_eq {
                let h_ml = wi * probs[m] * (if m == l { 1.0 } else { 0.0 } - probs[l]);
                let l_off = l * k_act;
                for j in 0..k_act {
                    let xij = x_sub[i][j];
                    for k in 0..k_act {
                        hess_sub[m_off + j][l_off + k] += h_ml * xij * x_sub[i][k];
                    }
                }
            }
        }
    }
    for r in 0..d_act {
        for c in 0..r {
            hess_sub[r][c] = hess_sub[c][r];
        }
    }
    let bread_sub = invert_matrix(&hess_sub)?;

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

    // Expand back to full n_eq * k_per_eq
    let d_full = n_eq * k_per_eq;
    let mut coefs = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    for m in 0..n_eq {
        for (ai, &orig_i) in active_cols.iter().enumerate() {
            let sub_i = m * k_act + ai;
            let full_i = m * k_per_eq + orig_i;
            coefs[full_i] = beta_sub[sub_i];
            for l in 0..n_eq {
                for (aj, &orig_j) in active_cols.iter().enumerate() {
                    let sub_j = l * k_act + aj;
                    let full_j = l * k_per_eq + orig_j;
                    vcov[full_i][full_j] = vcov_sub[sub_i][sub_j];
                }
            }
        }
    }
    let ses = diag_sqrt(&vcov);

    let mut eq_term_names = Vec::with_capacity(d_full);
    for &cat_val in &non_base {
        let cat_lbl = if (cat_val - cat_val.round()).abs() < 1e-9 {
            format!("{}", cat_val.round() as i64)
        } else {
            format!("{cat_val}")
        };
        for t in &term_names {
            eq_term_names.push(format!("{cat_lbl}:{t}"));
        }
        if !noconstant {
            eq_term_names.push(format!("{cat_lbl}:_cons"));
        }
    }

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
    let df_per_eq = if noconstant {
        k_act
    } else {
        k_act.saturating_sub(1)
    };

    Ok(FittedRegression {
        kind: ModelKind::Mlogit,
        depvar_col,
        depvar_name,
        term_names: eq_term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant,
        sample_mask,
        n_obs: effective_n,
        df_m: n_eq * df_per_eq,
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
        offset_col: None,
        offset_is_log: false,
        categories,
        base_outcome: Some(base_outcome),
        extra_e: HashMap::new(),
    })
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_oprobit_mle(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    vce: VceMode,
    weights: Option<WeightSpec>,
    offset_col: Option<usize>,
) -> Result<FittedRegression, String> {
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };
    let p_x = terms.len();
    let mut x: Vec<Vec<f64>> = Vec::new();
    let mut y_raw: Vec<f64> = Vec::new();
    let mut w_vec: Vec<f64> = Vec::new();
    let mut o_vec: Vec<f64> = Vec::new();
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
        let ov = offset_col
            .and_then(|c| cells[c].as_number())
            .unwrap_or(0.0);
        if let Some(ccol) = cluster_col {
            if cells[ccol].is_missing() {
                continue;
            }
        }
        let mut xrow = Vec::with_capacity(p_x);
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
        y_raw.push(yv);
        w_vec.push(wv);
        o_vec.push(ov);
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = y_raw.len();
    if n < 3 {
        return Err("insufficient observations".to_string());
    }
    let mut categories: Vec<f64> = Vec::new();
    for &yv in &y_raw {
        if !categories.iter().any(|&c| (c - yv).abs() < 1e-9) {
            categories.push(yv);
        }
    }
    categories.sort_by(|a, b| a.total_cmp(b));
    let n_cats = categories.len();
    if n_cats < 2 {
        return Err("oprobit: outcome does not vary".to_string());
    }
    let n_cuts = n_cats - 1;
    let y_idx: Vec<usize> = y_raw
        .iter()
        .map(|&yv| categories.iter().position(|&c| (c - yv).abs() < 1e-9).unwrap())
        .collect();

    let mut cat_w = vec![0.0; n_cats];
    let mut sum_w = 0.0;
    for i in 0..n {
        cat_w[y_idx[i]] += w_vec[i];
        sum_w += w_vec[i];
    }
    let ll_0: f64 = cat_w
        .iter()
        .filter(|&&cw| cw > 0.0)
        .map(|&cw| cw * (cw / sum_w).ln())
        .sum();

    let mut active_x: Vec<usize> = Vec::new();
    if p_x > 0 {
        let a_qr: Vec<Vec<f64>> = x
            .iter()
            .map(|row| {
                let mut r = Vec::with_capacity(p_x + 1);
                r.push(1.0);
                r.extend_from_slice(row);
                r
            })
            .collect();
        let (_, r_qr, _) = solve_ols_qr(a_qr, vec![0.0; n]);
        for j in 0..p_x {
            let qr_col = j + 1;
            if qr_col < r_qr.len() && r_qr[qr_col][qr_col].abs() > 1e-10 {
                active_x.push(j);
            }
        }
    }
    let k_x = active_x.len();
    let d_act = k_x + n_cuts;
    let x_sub: Vec<Vec<f64>> = x
        .iter()
        .map(|row| active_x.iter().map(|&c| row[c]).collect())
        .collect();

    let mut init = vec![0.0; d_act];
    let mut cum = 0.0;
    for c in 0..n_cuts {
        cum += cat_w[c] / sum_w;
        init[k_x + c] = normal_inv_cdf(cum.clamp(1e-6, 1.0 - 1e-6));
    }

    let eval_ll = |th: &[f64]| -> f64 {
        for c in 1..n_cuts {
            if th[k_x + c] <= th[k_x + c - 1] + 1e-12 {
                return f64::NEG_INFINITY;
            }
        }
        let mut ll = 0.0;
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * th[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts { normal_cdf(th[k_x + k] - eta) } else { 1.0 };
            let f_l = if k > 0 { normal_cdf(th[k_x + k - 1] - eta) } else { 0.0 };
            let pr = f_u - f_l;
            if pr <= 1e-15 {
                return f64::NEG_INFINITY;
            }
            ll += w_vec[i] * pr.ln();
        }
        ll
    };

    let eval_scores = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut scores = vec![vec![0.0; d_act]; n];
        for i in 0..n {
            let mut eta = o_vec[i];
            for j in 0..k_x {
                eta += x_sub[i][j] * th[j];
            }
            let k = y_idx[i];
            let f_u = if k < n_cuts { normal_cdf(th[k_x + k] - eta) } else { 1.0 };
            let f_l = if k > 0 { normal_cdf(th[k_x + k - 1] - eta) } else { 0.0 };
            let pr = (f_u - f_l).max(1e-15);
            let d_u = if k < n_cuts { normal_pdf(th[k_x + k] - eta) } else { 0.0 };
            let d_l = if k > 0 { normal_pdf(th[k_x + k - 1] - eta) } else { 0.0 };
            let g_eta = w_vec[i] * (d_l - d_u) / pr;
            for j in 0..k_x {
                scores[i][j] = g_eta * x_sub[i][j];
            }
            if k < n_cuts {
                scores[i][k_x + k] = w_vec[i] * d_u / pr;
            }
            if k > 0 {
                scores[i][k_x + k - 1] = -w_vec[i] * d_l / pr;
            }
        }
        scores
    };

    let (theta_sub, current_ll, neg_h_sub) = optimize_mle_nr(
        init,
        &eval_ll,
        &|th| {
            let sc = eval_scores(th);
            let mut g = vec![0.0; d_act];
            for row in &sc {
                for j in 0..d_act {
                    g[j] += row[j];
                }
            }
            g
        },
        80,
    )?;
    let bread_sub = invert_matrix(&neg_h_sub)?;
    let obs_scores = eval_scores(&theta_sub);

    let (vcov_sub, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread_sub, None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
            let scale = (n as f64) / ((n - 1) as f64);
            let mut meat = vec![vec![0.0; d_act]; d_act];
            for s in &obs_scores {
                for j in 0..d_act {
                    for m in 0..d_act {
                        meat[j][m] += s[j] * s[m];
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
                let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; d_act]);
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
                    for m in 0..d_act {
                        meat[j][m] += u[j] * u[m];
                    }
                }
            }
            let scale = (g as f64) / ((g - 1) as f64);
            (sandwich_matrix(&bread_sub, &meat, scale), Some(g))
        }
    };

    let d_full = p_x + n_cuts;
    let mut full_map = active_x.clone();
    for c in 0..n_cuts {
        full_map.push(p_x + c);
    }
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
    for c in 1..=n_cuts {
        full_names.push(format!("/cut{c}"));
    }
    let chi2 = (2.0 * (current_ll - ll_0)).max(0.0);
    let r2_p = if ll_0.abs() > 0.0 { 1.0 - current_ll / ll_0 } else { 0.0 };

    Ok(FittedRegression {
        kind: ModelKind::Oprobit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n,
        df_m: k_x,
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
        offset_is_log: false,
        categories,
        base_outcome: None,
        extra_e: HashMap::new(),
    })
}

/// Conditional (fixed-effects) logistic regression (`[R] clogit`) using the exact
/// Krailo–Pike / Gail recursive denominator algorithm and analytical 1st/2nd derivatives.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_clogit(
    dataset: &Dataset,
    depvar_col: usize,
    depvar_name: String,
    group_col: usize,
    group_name: String,
    term_names: Vec<String>,
    terms: Vec<DesignTerm>,
    row_indices: &[usize],
    offset_col: Option<usize>,
    weight: Option<(WeightKind, usize)>,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let p_full = terms.len();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    struct GroupObs {
        row_idx: usize,
        y: bool,
        x: Vec<f64>,
        offset: f64,
        weight: f64,
        cluster_key: String,
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut groups_map: HashMap<String, Vec<GroupObs>> = HashMap::new();

    for &row_idx in row_indices {
        let cells = &dataset.rows[row_idx];
        let Some(yv) = cells.get(depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let gcell = match cells.get(group_col) {
            Some(c) if !c.is_missing() => c,
            _ => continue,
        };
        let offset = if let Some(oc) = offset_col {
            match cells.get(oc).and_then(Cell::as_number) {
                Some(v) => v,
                None => continue,
            }
        } else {
            0.0
        };
        let w = if let Some((wkind, wc)) = weight {
            match cells.get(wc).and_then(Cell::as_number) {
                Some(v) if v > 0.0 => {
                    if wkind == WeightKind::FWeight && (v - v.round()).abs() > 1e-9 {
                        return Err("frequency weights must be integers".to_string());
                    }
                    v
                }
                _ => continue,
            }
        } else {
            1.0
        };
        let cluster_key = if let Some(cc) = cluster_col {
            match cells.get(cc) {
                Some(c) if !c.is_missing() => cell_key_string(c),
                _ => continue,
            }
        } else {
            cell_key_string(gcell)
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
        groups_map.entry(gkey).or_default().push(GroupObs {
            row_idx,
            y: yv != 0.0,
            x: xrow,
            offset,
            weight: w,
            cluster_key,
        });
    }

    struct KeptGroup {
        obs: Vec<GroupObs>,
        k1: usize,
        weight: f64,
        cluster_key: String,
    }
    let mut kept_groups: Vec<KeptGroup> = Vec::new();
    let mut n_drop: usize = 0;
    let mut n_group_drop: usize = 0;
    let mut has_multiple_pos = false;
    let mut sample_mask = vec![false; dataset.rows.len()];
    let mut n_obs_eff: f64 = 0.0;
    let is_fweight = matches!(weight, Some((WeightKind::FWeight, _)));

    for gkey in &group_order {
        let obs = groups_map.remove(gkey).unwrap_or_default();
        if obs.is_empty() {
            continue;
        }
        let w0 = obs[0].weight;
        if weight.is_some() && obs.iter().any(|o| (o.weight - w0).abs() > 1e-9) {
            return Err("weights must be constant within group()".to_string());
        }
        let k1 = obs.iter().filter(|o| o.y).count();
        if k1 == 0 || k1 == obs.len() {
            n_group_drop += 1;
            n_drop += obs.len();
            continue;
        }
        if k1 > 1 {
            has_multiple_pos = true;
        }
        for o in &obs {
            sample_mask[o.row_idx] = true;
        }
        n_obs_eff += if is_fweight {
            (obs.len() as f64) * w0
        } else {
            obs.len() as f64
        };
        let ckey = obs[0].cluster_key.clone();
        kept_groups.push(KeptGroup {
            obs,
            k1,
            weight: w0,
            cluster_key: ckey,
        });
    }

    if kept_groups.is_empty() {
        return Err(
            "no observations (all groups have all positive or all negative outcomes)".to_string(),
        );
    }

    let mut active_cols: Vec<usize> = Vec::new();
    let mut omitted_within: Vec<String> = Vec::new();
    for j in 0..p_full {
        let mut varies = false;
        for g in &kept_groups {
            let x0 = g.obs[0].x[j];
            if g.obs.iter().any(|o| (o.x[j] - x0).abs() > 1e-12) {
                varies = true;
                break;
            }
        }
        if varies {
            active_cols.push(j);
        } else if let Some(nm) = term_names.get(j) {
            omitted_within.push(nm.clone());
        }
    }
    let p = active_cols.len();

    type ClogitEval = (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>);
    let eval_clogit = |beta: &[f64]| -> ClogitEval {
        let mut total_ll = 0.0;
        let mut total_grad = vec![0.0; p];
        let mut total_info = vec![vec![0.0; p]; p];
        let mut group_scores = Vec::with_capacity(kept_groups.len());

        for g in &kept_groups {
            let t_len = g.obs.len();
            let k1 = g.k1;
            let k2 = t_len - k1;
            let flip = k1 > k2;
            let k = if flip { k2 } else { k1 };
            let sign = if flip { -1.0 } else { 1.0 };

            let mut etas = Vec::with_capacity(t_len);
            let mut ys = Vec::with_capacity(t_len);
            let mut xs = Vec::with_capacity(t_len);
            for o in &g.obs {
                let mut eta = o.offset;
                let mut x_act = Vec::with_capacity(p);
                for (a, &col) in active_cols.iter().enumerate() {
                    let xv = o.x[col];
                    eta += xv * beta[a];
                    x_act.push(sign * xv);
                }
                etas.push(sign * eta);
                ys.push(if flip { !o.y } else { o.y });
                xs.push(x_act);
            }
            let eta_mean = etas.iter().sum::<f64>() / (t_len as f64);
            let mut num_eta = 0.0;
            let mut sum_x_y = vec![0.0; p];
            for t in 0..t_len {
                etas[t] -= eta_mean;
                if ys[t] {
                    num_eta += etas[t];
                    for a in 0..p {
                        sum_x_y[a] += xs[t][a];
                    }
                }
            }

            let mut f = vec![0.0; k + 1];
            let mut df = vec![vec![0.0; p]; k + 1];
            let mut d2f = vec![vec![vec![0.0; p]; p]; k + 1];
            f[0] = 1.0;
            let mut log_scale = 0.0;

            for t in 0..t_len {
                let e = etas[t].exp();
                let xt = &xs[t];
                let s_max = (t + 1).min(k);
                for s in (1..=s_max).rev() {
                    let f_prev = f[s - 1];
                    f[s] += e * f_prev;
                    for a in 0..p {
                        let g_prev_a = df[s - 1][a];
                        let xa = xt[a];
                        df[s][a] += e * (g_prev_a + f_prev * xa);
                        for b in a..p {
                            let xb = xt[b];
                            let val = e
                                * (d2f[s - 1][a][b]
                                    + g_prev_a * xb
                                    + df[s - 1][b] * xa
                                    + f_prev * xa * xb);
                            d2f[s][a][b] += val;
                            if b != a {
                                d2f[s][b][a] = d2f[s][a][b];
                            }
                        }
                    }
                }
                let max_f = f.iter().copied().fold(0.0_f64, f64::max);
                if max_f > 1e100 {
                    let inv = 1.0 / max_f;
                    log_scale += max_f.ln();
                    for s in 0..=k {
                        f[s] *= inv;
                        for a in 0..p {
                            df[s][a] *= inv;
                            for b in 0..p {
                                d2f[s][a][b] *= inv;
                            }
                        }
                    }
                }
            }

            let fk = f[k];
            let ll_i = num_eta - (log_scale + fk.ln());
            total_ll += g.weight * ll_i;

            let mut mu = vec![0.0; p];
            let mut sc = vec![0.0; p];
            for a in 0..p {
                mu[a] = df[k][a] / fk;
                sc[a] = sum_x_y[a] - mu[a];
                total_grad[a] += g.weight * sc[a];
            }
            for a in 0..p {
                for b in a..p {
                    let info_ab = d2f[k][a][b] / fk - mu[a] * mu[b];
                    total_info[a][b] += g.weight * info_ab;
                    if b != a {
                        total_info[b][a] = total_info[a][b];
                    }
                }
            }
            group_scores.push(sc);
        }

        (total_ll, total_grad, total_info, group_scores)
    };

    let mut beta_act = vec![0.0; p];
    let (ll_0, _, _, _) = eval_clogit(&beta_act);

    if p > 0 {
        for _ in 0..100 {
            let (cur_ll, grad, info, _) = eval_clogit(&beta_act);
            let grad_norm = grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max);
            if grad_norm < 1e-10 {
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
            let max_step = step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max);
            if max_step < 1e-11 {
                break;
            }
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..30 {
                let cand: Vec<f64> = (0..p).map(|a| beta_act[a] + alpha * step[a]).collect();
                let (cand_ll, _, _, _) = eval_clogit(&cand);
                if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                    beta_act = cand;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
    }

    let (ll, _, final_info, group_scores) = eval_clogit(&beta_act);
    let bread = if p > 0 {
        invert_matrix(&final_info)
            .map_err(|_| "clogit information matrix is singular".to_string())?
    } else {
        Vec::new()
    };

    let (vcov_act, n_clust) = match &vce {
        VceMode::Ols | VceMode::Oim => (bread.clone(), None),
        VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
            let mut cscores: HashMap<String, Vec<f64>> = HashMap::new();
            for (gi, g) in kept_groups.iter().enumerate() {
                let sc = cscores
                    .entry(g.cluster_key.clone())
                    .or_insert_with(|| vec![0.0; p]);
                for a in 0..p {
                    sc[a] += g.weight * group_scores[gi][a];
                }
            }
            let m = cscores.len();
            let mut meat = vec![vec![0.0; p]; p];
            for u in cscores.values() {
                for a in 0..p {
                    for b in 0..p {
                        meat[a][b] += u[a] * u[b];
                    }
                }
            }
            let scale = (m as f64) / ((m.saturating_sub(1).max(1)) as f64);
            let nc = if matches!(vce, VceMode::Cluster(_)) {
                Some(m)
            } else {
                None
            };
            (sandwich_matrix(&bread, &meat, scale), nc)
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

    let (chi2, chi2type) = if p == 0 {
        (0.0, "LR")
    } else if matches!(vce, VceMode::Ols | VceMode::Oim) {
        ((2.0 * (ll - ll_0)).max(0.0), "LR")
    } else {
        let w = if let Ok(vinv) = invert_matrix(&vcov_act) {
            let mut q = 0.0;
            for a in 0..p {
                for b in 0..p {
                    q += beta_act[a] * vinv[a][b] * beta_act[b];
                }
            }
            q.max(0.0)
        } else {
            0.0
        };
        (w, "Wald")
    };
    let r2_p = if ll_0.abs() > 1e-15 {
        Some(1.0 - ll / ll_0)
    } else {
        None
    };

    let mut extra_e = HashMap::new();
    extra_e.insert("group".to_string(), Cell::String(group_name));
    extra_e.insert("N_drop".to_string(), Cell::Number(n_drop as f64));
    extra_e.insert("N_group_drop".to_string(), Cell::Number(n_group_drop as f64));
    extra_e.insert("chi2type".to_string(), Cell::String(chi2type.to_string()));
    if has_multiple_pos {
        extra_e.insert("multiple".to_string(), Cell::String("multiple".to_string()));
    }
    if !omitted_within.is_empty() {
        extra_e.insert(
            "omitted_within".to_string(),
            Cell::String(omitted_within.join(" ")),
        );
    }
    if is_fweight {
        extra_e.insert("wtype".to_string(), Cell::String("fweight".to_string()));
    }

    Ok(FittedRegression {
        kind: ModelKind::Clogit,
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs: n_obs_eff.round() as usize,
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
        r2_p,
        rank: p,
        vce,
        n_clust,
        offset_col,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use dta::stata::dta::variable_type::VariableType;

    #[test]
    fn fit_binary_mle_with_offset_aligns_with_missing_rhs() {
        let mut ds_full = Dataset::empty();
        let rows = vec![
            (0.0, Some(0.0), 0.2),
            (1.0, None, -1.5), // missing RHS with non-missing y and offset
            (1.0, Some(1.0), 0.8),
            (0.0, Some(-1.0), 0.4),
            (1.0, Some(2.0), -0.3),
            (0.0, None, 2.0), // missing RHS with non-missing y and offset
            (1.0, Some(0.5), 0.1),
            (0.0, Some(-0.5), -0.6),
            (1.0, Some(1.5), -0.2),
            (0.0, Some(-1.5), 0.5),
            (1.0, Some(0.3), 0.7),
            (0.0, Some(0.1), -0.9),
        ];
        ds_full.rows = vec![Vec::new(); rows.len()];
        ds_full
            .add_variable(
                "y".to_string(),
                VariableType::Double,
                rows.iter().map(|r| Cell::Number(r.0)).collect(),
            )
            .unwrap();
        ds_full
            .add_variable(
                "x".to_string(),
                VariableType::Double,
                rows.iter()
                    .map(|r| r.1.map(Cell::Number).unwrap_or(Cell::Missing))
                    .collect(),
            )
            .unwrap();
        ds_full
            .add_variable(
                "off".to_string(),
                VariableType::Double,
                rows.iter().map(|r| Cell::Number(r.2)).collect(),
            )
            .unwrap();

        let mut ds_clean = Dataset::empty();
        let clean_rows: Vec<_> = rows.iter().filter(|r| r.1.is_some()).copied().collect();
        ds_clean.rows = vec![Vec::new(); clean_rows.len()];
        ds_clean
            .add_variable(
                "y".to_string(),
                VariableType::Double,
                clean_rows.iter().map(|r| Cell::Number(r.0)).collect(),
            )
            .unwrap();
        ds_clean
            .add_variable(
                "x".to_string(),
                VariableType::Double,
                clean_rows
                    .iter()
                    .map(|r| Cell::Number(r.1.unwrap()))
                    .collect(),
            )
            .unwrap();
        ds_clean
            .add_variable(
                "off".to_string(),
                VariableType::Double,
                clean_rows.iter().map(|r| Cell::Number(r.2)).collect(),
            )
            .unwrap();

        let m_full = vec![true; ds_full.row_count()];
        let m_clean = vec![true; ds_clean.row_count()];
        let f_full = fit_binary_mle_with_offset(
            &ds_full,
            "y",
            &["x".to_string()],
            &m_full,
            false,
            VceMode::Oim,
            ModelKind::Logit,
            None,
            Some(2),
            false,
        )
        .unwrap();
        let f_clean = fit_binary_mle_with_offset(
            &ds_clean,
            "y",
            &["x".to_string()],
            &m_clean,
            false,
            VceMode::Oim,
            ModelKind::Logit,
            None,
            Some(2),
            false,
        )
        .unwrap();
        assert_eq!(f_full.n_obs, f_clean.n_obs);
        assert!((f_full.ll.unwrap() - f_clean.ll.unwrap()).abs() < 1e-10);
        for (a, b) in f_full.coefs.iter().zip(&f_clean.coefs) {
            assert!((a - b).abs() < 1e-10);
        }
    }
}
