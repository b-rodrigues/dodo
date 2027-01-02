use crate::dataset::{Cell, Dataset};
use crate::mi::{cholesky_lower, is_soft_missing, MiRng};
use crate::regression::{
    expand_rhs_design, fit_binary_mle_with_offset, fit_intreg_with_offset, fit_mlogit_mle,
    fit_nbreg_mle, fit_ologit_mle, fit_ols, fit_poisson_mle, fit_truncreg_mle_with_offset,
    invert_matrix, normal_cdf, normal_inv_cdf, ModelKind, VceMode, WeightKind, WeightSpec,
};
use dta::stata::dta::variable_type::VariableType;

/// Options passed into univariate imputation engines.
#[derive(Debug, Clone, Default)]
pub struct ImputeOpts {
    pub noconstant: bool,
    pub offset_col: Option<usize>,
    pub offset_is_log: bool,
    pub bootstrap: bool,
    pub augment: bool,
    pub force: bool,
    pub knn: usize,
    pub baseoutcome: Option<f64>,
    pub dispersion_const: bool,
    pub ll_const: Option<f64>,
    pub ul_const: Option<f64>,
    pub ll_col: Option<usize>,
    pub ul_col: Option<usize>,
    pub double: bool,
}

/// Draw from Gamma(shape, scale=1) using Marsaglia & Tsang (2000).
pub fn draw_gamma(shape: f64, rng: &MiRng<'_>) -> f64 {
    if !shape.is_finite() || shape <= 0.0 {
        return 0.0;
    }
    if shape < 1.0 {
        let u = rng.uniform().max(1e-30);
        return draw_gamma(shape + 1.0, rng) * u.powf(1.0 / shape);
    }
    let d = shape - 1.0 / 3.0;
    let c = 1.0 / (9.0 * d).sqrt();
    for _ in 0..10_000 {
        let mut x = rng.normal();
        let mut v = 1.0 + c * x;
        if v <= 0.0 {
            continue;
        }
        v = v * v * v;
        let u = rng.uniform();
        if u < 1.0 - 0.0331 * (x * x) * (x * x) {
            return d * v;
        }
        x *= x;
        if u.ln() < 0.5 * x + d * (1.0 - v + v.ln()) {
            return d * v;
        }
    }
    shape
}

/// Draw from Poisson(lambda).
pub fn draw_poisson(lambda: f64, rng: &MiRng<'_>) -> f64 {
    if !lambda.is_finite() || lambda <= 0.0 {
        return 0.0;
    }
    if lambda > 30.0 {
        return (lambda + lambda.sqrt() * rng.normal()).round().max(0.0);
    }
    let l = (-lambda).exp();
    let mut k = 0.0;
    let mut p = 1.0;
    loop {
        k += 1.0;
        p *= rng.uniform().max(1e-16);
        if p <= l {
            return k - 1.0;
        }
    }
}

/// Draw from Negative Binomial distribution:
/// - NB2 (`dispersion(mean)`): `r = 1/alpha`, `lambda ~ Gamma(r, scale=alpha*mu)`
/// - NB1 (`dispersion(constant)`): `r = mu/delta`, `lambda ~ Gamma(r, scale=delta)`
pub fn draw_negbin(mu: f64, disp: f64, const_disp: bool, rng: &MiRng<'_>) -> f64 {
    if !mu.is_finite() || mu <= 0.0 {
        return 0.0;
    }
    let d = disp.max(1e-8);
    let lambda = if const_disp {
        let r = mu / d;
        draw_gamma(r, rng) * d
    } else {
        let r = 1.0 / d;
        draw_gamma(r, rng) * (d * mu)
    };
    draw_poisson(lambda.min(1e7), rng)
}

/// Draw from N(mu, sigma^2) truncated to (lo, hi).
pub fn draw_truncated_normal(
    mu: f64,
    sigma: f64,
    lo: Option<f64>,
    hi: Option<f64>,
    rng: &MiRng<'_>,
) -> f64 {
    let s = sigma.max(1e-12);
    if lo.is_none() && hi.is_none() {
        return mu + s * rng.normal();
    }
    let a = lo.map(|v| (v - mu) / s).unwrap_or(f64::NEG_INFINITY);
    let b = hi.map(|v| (v - mu) / s).unwrap_or(f64::INFINITY);
    if a >= b {
        return mu + s * 0.5 * (a + b);
    }
    let pa = if a.is_finite() { normal_cdf(a) } else { 0.0 };
    let pb = if b.is_finite() { normal_cdf(b) } else { 1.0 };
    let span = pb - pa;
    if span > 1e-9 {
        let u = (pa + rng.uniform() * span).clamp(1e-15, 1.0 - 1e-15);
        return mu + s * normal_inv_cdf(u);
    }
    // Extreme tail: Robert (1995) shifted exponential accept-reject
    if a > 0.0 && !b.is_finite() {
        let alpha = 0.5 * (a + (a * a + 4.0).sqrt());
        for _ in 0..10_000 {
            let z = a - rng.uniform().ln() / alpha;
            let rho = (-0.5 * (z - alpha).powi(2)).exp();
            if rng.uniform() <= rho {
                return mu + s * z;
            }
        }
        return mu + s * a;
    }
    if b < 0.0 && !a.is_finite() {
        let ab = -b;
        let alpha = 0.5 * (ab + (ab * ab + 4.0).sqrt());
        for _ in 0..10_000 {
            let z = ab - rng.uniform().ln() / alpha;
            let rho = (-0.5 * (z - alpha).powi(2)).exp();
            if rng.uniform() <= rho {
                return mu - s * z;
            }
        }
        return mu + s * b;
    }
    if a.is_finite() && b.is_finite() {
        return mu + s * (a + rng.uniform() * (b - a));
    }
    mu + s * rng.normal()
}

fn draw_mvn_delta(chol: &[Vec<f64>], scale: f64, rng: &MiRng<'_>) -> Vec<f64> {
    let p = chol.len();
    let z: Vec<f64> = (0..p).map(|_| rng.normal()).collect();
    let mut delta = vec![0.0; p];
    for (i, row) in chol.iter().enumerate() {
        let mut s = 0.0;
        for (j, &lij) in row.iter().enumerate().take(i + 1) {
            s += lij * z[j];
        }
        delta[i] = scale * s;
    }
    delta
}

fn make_bootstrap_ds(base: &Dataset, sample_mask: &[bool], rng: &MiRng<'_>) -> Dataset {
    let idx: Vec<usize> = sample_mask
        .iter()
        .enumerate()
        .filter_map(|(r, &m)| if m { Some(r) } else { None })
        .collect();
    let mut sub = base.clone();
    sub.rows = (0..idx.len())
        .map(|_| base.rows[idx[rng.pick_index(idx.len())]].clone())
        .collect();
    sub
}

fn row_offset(row: &[Cell], opts: &ImputeOpts) -> Option<f64> {
    match opts.offset_col {
        None => Some(0.0),
        Some(col) => {
            let v = row[col].as_number()?;
            if opts.offset_is_log {
                if v > 0.0 {
                    Some(v.ln())
                } else {
                    None
                }
            } else {
                Some(v)
            }
        }
    }
}

fn obs_mask_for(
    dataset: &Dataset,
    ivar_col: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
) -> Vec<bool> {
    (0..dataset.row_count())
        .map(|r| {
            sample_mask[r]
                && !dataset.rows[r][ivar_col].is_missing()
                && row_offset(&dataset.rows[r], opts).is_some()
        })
        .collect()
}

/// Detect basic perfect prediction (complete/quasi-complete separation) in a binary/categorical outcome.
fn detect_separation(
    dataset: &Dataset,
    ivar_col: usize,
    terms: &[crate::regression::DesignTerm],
    obs_rows: &[usize],
    is_ordered: bool,
) -> bool {
    if obs_rows.is_empty() || terms.is_empty() {
        return false;
    }
    let mut cats: Vec<i64> = Vec::new();
    for &r in obs_rows {
        if let Some(y) = dataset.rows[r][ivar_col].as_number() {
            let c = y.round() as i64;
            if !cats.contains(&c) {
                cats.push(c);
            }
        }
    }
    if cats.len() < 2 {
        return true;
    }
    cats.sort_unstable();
    let min_cat = cats[0];
    let max_cat = cats[cats.len() - 1];
    for term in terms {
        let mut distinct = std::collections::HashSet::new();
        let mut by_val: std::collections::HashMap<i64, std::collections::HashSet<i64>> =
            std::collections::HashMap::new();
        let mut ok_int = true;
        for &r in obs_rows {
            let (Some(xv), Some(yv)) = (
                term.eval(&dataset.rows[r]),
                dataset.rows[r][ivar_col].as_number(),
            ) else {
                continue;
            };
            let xi = (xv * 1e6).round() as i64;
            distinct.insert(xi);
            if distinct.len() > 2 {
                ok_int = false;
                break;
            }
            by_val.entry(xi).or_default().insert(yv.round() as i64);
        }
        if ok_int && distinct.len() == 2 {
            if is_ordered {
                if by_val
                    .values()
                    .any(|s| s.len() == 1 && (s.contains(&min_cat) || s.contains(&max_cat)))
                {
                    return true;
                }
            } else if by_val.values().any(|s| s.len() < cats.len()) {
                return true;
            }
        }
    }
    false
}

/// Build an augmented dataset per White, Daniel & Royston (2010) to resolve perfect prediction
/// in categorical regression imputation (`logit`, `ologit`, `mlogit`).
fn build_augmented_dataset(
    dataset: &Dataset,
    ivar_col: usize,
    rhs_tokens: &[String],
    obs_rows: &[usize],
) -> Result<(Dataset, Vec<bool>, Vec<f64>), String> {
    let (_, terms) = expand_rhs_design(dataset, rhs_tokens, obs_rows)?;
    let p = terms.len();
    let mut cats: Vec<f64> = Vec::new();
    for &r in obs_rows {
        if let Some(v) = dataset.rows[r][ivar_col].as_number() {
            if !cats.iter().any(|&c| (c - v).abs() < 1e-9) {
                cats.push(v);
            }
        }
    }
    cats.sort_by(|a, b| a.total_cmp(b));
    let k_cat = cats.len().max(1);
    let mut aug = dataset.clone();
    let mut aug_mask: Vec<bool> = vec![false; aug.row_count()];
    for &r in obs_rows {
        aug_mask[r] = true;
    }
    let mut weights: Vec<f64> = vec![1.0; aug.row_count()];

    // Extract deduplicated underlying variable columns from RHS tokens (handling factor/interaction prefixes).
    let mut direct_cols: Vec<usize> = Vec::new();
    let mut factor_cols: std::collections::HashSet<usize> = std::collections::HashSet::new();
    for t in rhs_tokens {
        let in_interaction = t.contains('#');
        for part in t.split('#').filter(|s| !s.is_empty()) {
            let (is_factor, clean) = if let Some((pfx, name)) = part.rsplit_once('.') {
                let segs: Vec<String> = pfx
                    .split('.')
                    .map(|seg| seg.to_ascii_lowercase())
                    .collect();
                let explicit_cont = segs.iter().any(|sl| sl == "c" || sl == "co");
                let explicit_fac = segs.iter().any(|sl| {
                    sl == "i"
                        || sl == "ib"
                        || sl == "ibn"
                        || sl == "b"
                        || sl == "o"
                        || sl.starts_with("ib")
                        || (!sl.is_empty() && sl.chars().all(|ch| ch.is_ascii_digit()))
                        || (sl.starts_with('b')
                            && sl.len() > 1
                            && sl[1..].chars().all(|ch| ch.is_ascii_digit()))
                });
                (explicit_fac || (in_interaction && !explicit_cont), name.trim())
            } else {
                (in_interaction, part.trim())
            };
            if let Some(c) = dataset.variable_index(clean) {
                if !direct_cols.contains(&c) {
                    direct_cols.push(c);
                }
                if is_factor {
                    factor_cols.insert(c);
                }
            }
        }
    }

    let mut baseline_vals = vec![0.0_f64; direct_cols.len()];
    let mut cont_sds = vec![1.0_f64; direct_cols.len()];
    let mut fac_levels: Vec<Option<Vec<f64>>> = vec![None; direct_cols.len()];
    for (j, &c) in direct_cols.iter().enumerate() {
        let vals: Vec<f64> = obs_rows
            .iter()
            .filter_map(|&r| dataset.rows[r][c].as_number())
            .filter(|v| v.is_finite())
            .collect();
        if factor_cols.contains(&c) {
            let mut levels: Vec<f64> = Vec::new();
            let mut counts: Vec<usize> = Vec::new();
            for &v in &vals {
                if let Some(idx) = levels.iter().position(|&lv| (lv - v).abs() < 1e-9) {
                    counts[idx] += 1;
                } else {
                    levels.push(v);
                    counts.push(1);
                }
            }
            if !levels.is_empty() {
                let mut modal_idx = 0usize;
                for i in 1..counts.len() {
                    if counts[i] > counts[modal_idx] {
                        modal_idx = i;
                    }
                }
                baseline_vals[j] = levels[modal_idx];
                levels.sort_by(|a, b| a.total_cmp(b));
                fac_levels[j] = Some(levels);
            }
        } else if !vals.is_empty() {
            let m = vals.iter().sum::<f64>() / (vals.len() as f64);
            let v = vals.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (vals.len() as f64);
            baseline_vals[j] = m;
            cont_sds[j] = v.sqrt().max(1e-6);
        }
    }

    let n_vars = aug.variables.len();
    let base_row = if !obs_rows.is_empty() {
        aug.rows[obs_rows[0]].clone()
    } else {
        vec![Cell::Missing; n_vars]
    };
    let mut added_rows: Vec<Vec<Cell>> = Vec::new();
    for (j, &c) in direct_cols.iter().enumerate() {
        if let Some(ref levels) = fac_levels[j] {
            for &lvl in levels {
                for &cat in &cats {
                    let mut r = base_row.clone();
                    for (jj, &cc) in direct_cols.iter().enumerate() {
                        r[cc] = Cell::Number(baseline_vals[jj]);
                    }
                    r[c] = Cell::Number(lvl);
                    r[ivar_col] = Cell::Number(cat);
                    added_rows.push(r);
                }
            }
        } else {
            for &sign in &[-1.0_f64, 1.0_f64] {
                for &cat in &cats {
                    let mut r = base_row.clone();
                    for (jj, &cc) in direct_cols.iter().enumerate() {
                        r[cc] = Cell::Number(baseline_vals[jj]);
                    }
                    r[c] = Cell::Number(baseline_vals[j] + sign * cont_sds[j]);
                    r[ivar_col] = Cell::Number(cat);
                    added_rows.push(r);
                }
            }
        }
    }
    let _ = k_cat;
    let n_added = added_rows.len();
    let w_each = (((p + 1) as f64) / (n_added.max(1) as f64)).max(1e-4);
    for r in added_rows {
        aug.rows.push(r);
        aug_mask.push(true);
        weights.push(w_each);
    }
    Ok((aug, aug_mask, weights))
}

/// Linear regression imputation (`mi impute regress`).
pub fn impute_regress_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    if opts.offset_col.is_some() {
        return Err(crate::errors::rc_err(
            198,
            "offset()/exposure() not allowed with mi impute regress",
        ));
    }
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask = obs_mask_for(dataset, ivar_col, sample_mask, opts);
    let fitted_base = if !opts.bootstrap {
        Some(fit_ols(
            dataset,
            ivar,
            rhs_tokens,
            &obs_mask,
            opts.noconstant,
            VceMode::Ols,
            None,
        )?)
    } else {
        None
    };

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (beta_star, sigma_star, terms) = if opts.bootstrap {
            let bds = make_bootstrap_ds(dataset, &obs_mask, rng);
            let bmask = vec![true; bds.row_count()];
            let f = fit_ols(
                &bds,
                ivar,
                rhs_tokens,
                &bmask,
                opts.noconstant,
                VceMode::Ols,
                None,
            )?;
            let sig = (f.rss.max(1e-12) / (f.df_r.max(1) as f64)).sqrt();
            (f.coefs, sig, f.terms)
        } else {
            let f = fitted_base.as_ref().unwrap();
            let p = f.coefs.len();
            let df = f.df_r.max(1);
            let rss = f.rss.max(1e-12);
            let sigma2_hat = rss / (df as f64);
            let xtx_inv: Vec<Vec<f64>> = f
                .vcov
                .iter()
                .map(|row| row.iter().map(|&v| v / sigma2_hat.max(1e-30)).collect())
                .collect();
            let chol = cholesky_lower(&xtx_inv);
            let g = rng.chi2(df);
            let sigma_star = (rss / g).sqrt();
            let delta = draw_mvn_delta(&chol, sigma_star, rng);
            let mut b = f.coefs.clone();
            for i in 0..p {
                b[i] += delta[i];
            }
            (b, sigma_star, f.terms.clone())
        };

        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut eta = 0.0;
            let mut ok = true;
            for (j, term) in terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                if !opts.noconstant {
                    eta += *beta_star.last().unwrap_or(&0.0);
                }
                col_vals.push(Cell::Number(eta + sigma_star * rng.normal()));
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Predictive mean matching imputation (`mi impute pmm`).
pub fn impute_pmm_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    if opts.offset_col.is_some() {
        return Err(crate::errors::rc_err(
            198,
            "offset()/exposure() not allowed with mi impute pmm",
        ));
    }
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask = obs_mask_for(dataset, ivar_col, sample_mask, opts);
    let f = fit_ols(
        dataset,
        ivar,
        rhs_tokens,
        &obs_mask,
        opts.noconstant,
        VceMode::Ols,
        None,
    )?;
    let mut donors: Vec<(f64, Cell)> = Vec::new();
    for (r, &is_obs) in f.sample_mask.iter().enumerate() {
        if !is_obs {
            continue;
        }
        if let Some(xb) = f.predict_xb(dataset, r) {
            donors.push((xb, dataset.rows[r][ivar_col].clone()));
        }
    }
    if donors.is_empty() {
        return Err(format!("mi impute pmm: no observed donors for '{ivar}'"));
    }
    let k_donors = opts.knn.max(1).min(donors.len());
    let p = f.coefs.len();
    let df = f.df_r.max(1);
    let rss = f.rss.max(1e-12);
    let sigma2_hat = rss / (df as f64);
    let xtx_inv: Vec<Vec<f64>> = f
        .vcov
        .iter()
        .map(|row| row.iter().map(|&v| v / sigma2_hat.max(1e-30)).collect())
        .collect();
    let chol = cholesky_lower(&xtx_inv);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (beta_star, draw_terms, draw_donors) = if opts.bootstrap {
            let bds = make_bootstrap_ds(dataset, &obs_mask, rng);
            let bmask = vec![true; bds.row_count()];
            let bf = fit_ols(
                &bds,
                ivar,
                rhs_tokens,
                &bmask,
                opts.noconstant,
                VceMode::Ols,
                None,
            )?;
            let mut bd: Vec<(f64, Cell)> = Vec::new();
            for (r, &is_obs) in f.sample_mask.iter().enumerate() {
                if !is_obs {
                    continue;
                }
                if let Some(xb) = bf.predict_xb(dataset, r) {
                    bd.push((xb, dataset.rows[r][ivar_col].clone()));
                }
            }
            if bd.is_empty() {
                bd = donors.clone();
            }
            (bf.coefs, bf.terms, bd)
        } else {
            let g = rng.chi2(df);
            let sigma_star = (rss / g).sqrt();
            let delta = draw_mvn_delta(&chol, sigma_star, rng);
            let mut b = f.coefs.clone();
            for i in 0..p {
                b[i] += delta[i];
            }
            (b, f.terms.clone(), donors.clone())
        };
        let kd = k_donors.min(draw_donors.len());
        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut eta = 0.0;
            let mut ok = true;
            for (j, term) in draw_terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                if !opts.noconstant {
                    eta += *beta_star.last().unwrap_or(&0.0);
                }
                let mut dists: Vec<(f64, usize)> = draw_donors
                    .iter()
                    .enumerate()
                    .map(|(idx, (yh, _))| ((yh - eta).abs(), idx))
                    .collect();
                dists.sort_by(|a, b| a.0.total_cmp(&b.0));
                let d_k = dists[kd - 1].0;
                let mut strict: Vec<usize> = Vec::with_capacity(kd);
                let mut tied: Vec<usize> = Vec::new();
                for &(d, idx) in &dists {
                    if d < d_k - 1e-12 {
                        strict.push(idx);
                    } else if (d - d_k).abs() <= 1e-12 {
                        tied.push(idx);
                    } else {
                        break;
                    }
                }
                // Fisher-Yates shuffle tied donors at d_k for uniform random tie-breaking.
                if tied.len() > 1 {
                    for i in (1..tied.len()).rev() {
                        let j = rng.pick_index(i + 1);
                        tied.swap(i, j);
                    }
                }
                let need = kd.saturating_sub(strict.len());
                strict.extend(tied.into_iter().take(need));
                let chosen = strict[rng.pick_index(strict.len())];
                col_vals.push(draw_donors[chosen].1.clone());
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Binary logistic imputation (`mi impute logit`). Returns `(draws, pp_detected)`.
pub fn impute_logit_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<(Vec<Vec<Cell>>, bool), String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask = obs_mask_for(dataset, ivar_col, sample_mask, opts);
    let obs_rows: Vec<usize> = obs_mask
        .iter()
        .enumerate()
        .filter_map(|(r, &m)| if m { Some(r) } else { None })
        .collect();
    let (_, terms_chk) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let pp = detect_separation(dataset, ivar_col, &terms_chk, &obs_rows, false);
    if pp && !opts.augment && !opts.force {
        return Err(crate::errors::rc_err(
            498,
            format!("perfect prediction detected for '{ivar}'; specify augment or force"),
        ));
    }

    let (mut fit_ds, fit_mask, w_opt) = if pp && opts.augment {
        let (ads, amask, w) = build_augmented_dataset(dataset, ivar_col, rhs_tokens, &obs_rows)?;
        (ads, amask, Some(w))
    } else {
        (dataset.clone(), obs_mask.clone(), None)
    };
    let w_spec = if let Some(weights) = w_opt {
        let w_cells: Vec<Cell> = weights.into_iter().map(Cell::Number).collect();
        let w_col = fit_ds.variables.len();
        fit_ds.add_variable("__mi_aug_w".to_string(), VariableType::Double, w_cells)?;
        Some(WeightSpec {
            kind: WeightKind::IWeight,
            col: w_col,
        })
    } else {
        None
    };
    let fitted = fit_binary_mle_with_offset(
        &fit_ds,
        ivar,
        rhs_tokens,
        &fit_mask,
        opts.noconstant,
        VceMode::Oim,
        ModelKind::Logit,
        w_spec,
        opts.offset_col,
        opts.offset_is_log,
    )?;
    let p = fitted.coefs.len();
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (beta_star, draw_terms) = if opts.bootstrap {
            let bds_raw = make_bootstrap_ds(dataset, &obs_mask, rng);
            let brows: Vec<usize> = (0..bds_raw.row_count()).collect();
            let (_, bterms_chk) = expand_rhs_design(&bds_raw, rhs_tokens, &brows)?;
            let bpp = detect_separation(&bds_raw, ivar_col, &bterms_chk, &brows, false);
            let (mut bds, bmask, bw_opt) = if bpp && opts.augment {
                let (ads, amask, w) =
                    build_augmented_dataset(&bds_raw, ivar_col, rhs_tokens, &brows)?;
                (ads, amask, Some(w))
            } else {
                (bds_raw, vec![true; brows.len()], None)
            };
            let bw_spec = if let Some(weights) = bw_opt {
                let w_cells: Vec<Cell> = weights.into_iter().map(Cell::Number).collect();
                let w_col = bds.variables.len();
                bds.add_variable("__mi_aug_w".to_string(), VariableType::Double, w_cells)?;
                Some(WeightSpec {
                    kind: WeightKind::IWeight,
                    col: w_col,
                })
            } else {
                None
            };
            let bf = fit_binary_mle_with_offset(
                &bds,
                ivar,
                rhs_tokens,
                &bmask,
                opts.noconstant,
                VceMode::Oim,
                ModelKind::Logit,
                bw_spec,
                opts.offset_col,
                opts.offset_is_log,
            )?;
            (bf.coefs, bf.terms)
        } else {
            let delta = draw_mvn_delta(&chol, 1.0, rng);
            let b = (0..p).map(|i| fitted.coefs[i] + delta[i]).collect();
            (b, fitted.terms.clone())
        };
        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let Some(off) = row_offset(row, opts) else {
                if !opts.force {
                    return Err(crate::errors::rc_err(
                        498,
                        format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                    ));
                }
                col_vals.push(Cell::Missing);
                continue;
            };
            let mut eta = off;
            let mut ok = true;
            for (j, term) in draw_terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                if !opts.noconstant {
                    eta += *beta_star.last().unwrap_or(&0.0);
                }
                let pr = 1.0 / (1.0 + (-eta).exp());
                col_vals.push(Cell::Number(if rng.uniform() < pr { 1.0 } else { 0.0 }));
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok((out, pp))
}

/// Ordered logistic imputation (`mi impute ologit`). Returns `(draws, pp_detected)`.
pub fn impute_ologit_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<(Vec<Vec<Cell>>, bool), String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask = obs_mask_for(dataset, ivar_col, sample_mask, opts);
    let obs_rows: Vec<usize> = obs_mask
        .iter()
        .enumerate()
        .filter_map(|(r, &m)| if m { Some(r) } else { None })
        .collect();
    let (term_names_chk, terms_chk) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let pp = detect_separation(dataset, ivar_col, &terms_chk, &obs_rows, true);
    if pp && !opts.augment && !opts.force {
        return Err(crate::errors::rc_err(
            498,
            format!("perfect prediction detected for '{ivar}'; specify augment or force"),
        ));
    }

    let (mut fit_ds, fit_rows, w_opt) = if pp && opts.augment {
        let (ads, amask, w) = build_augmented_dataset(dataset, ivar_col, rhs_tokens, &obs_rows)?;
        let arows: Vec<usize> = amask
            .iter()
            .enumerate()
            .filter_map(|(r, &m)| if m { Some(r) } else { None })
            .collect();
        (ads, arows, Some(w))
    } else {
        (dataset.clone(), obs_rows.clone(), None)
    };
    let w_spec = if let Some(weights) = w_opt {
        let w_cells: Vec<Cell> = weights.into_iter().map(Cell::Number).collect();
        let w_col = fit_ds.variables.len();
        fit_ds.add_variable("__mi_aug_w".to_string(), VariableType::Double, w_cells)?;
        Some(WeightSpec {
            kind: WeightKind::IWeight,
            col: w_col,
        })
    } else {
        None
    };
    let eff_offset_col = if opts.offset_is_log {
        if let Some(oc) = opts.offset_col {
            let lvals: Vec<Cell> = fit_ds
                .rows
                .iter()
                .map(|r| {
                    r[oc]
                        .as_number()
                        .filter(|&v| v > 0.0)
                        .map(|v| Cell::Number(v.ln()))
                        .unwrap_or(Cell::Missing)
                })
                .collect();
            let lc = fit_ds.variables.len();
            fit_ds.add_variable("__mi_log_off".to_string(), VariableType::Double, lvals)?;
            Some(lc)
        } else {
            None
        }
    } else {
        opts.offset_col
    };
    let (fit_tn, fit_t) = if pp && opts.augment {
        expand_rhs_design(&fit_ds, rhs_tokens, &fit_rows)?
    } else {
        (term_names_chk, terms_chk)
    };
    let fitted = fit_ologit_mle(
        &fit_ds,
        ivar_col,
        ivar.to_string(),
        fit_tn,
        fit_t,
        &fit_rows,
        VceMode::Oim,
        w_spec,
        eff_offset_col,
    )?;
    let p_x = fitted.terms.len();
    let n_cats = fitted.categories.len();
    let n_cuts = n_cats.saturating_sub(1);
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (theta_star, draw_terms, draw_cats) = if opts.bootstrap {
            let bds_raw = make_bootstrap_ds(dataset, &obs_mask, rng);
            let brows_raw: Vec<usize> = (0..bds_raw.row_count()).collect();
            let (bn_chk, bt_chk) = expand_rhs_design(&bds_raw, rhs_tokens, &brows_raw)?;
            let bpp = detect_separation(&bds_raw, ivar_col, &bt_chk, &brows_raw, true);
            let (mut bds, brows, bw_opt) = if bpp && opts.augment {
                let (ads, amask, w) =
                    build_augmented_dataset(&bds_raw, ivar_col, rhs_tokens, &brows_raw)?;
                let arows: Vec<usize> = amask
                    .iter()
                    .enumerate()
                    .filter_map(|(r, &m)| if m { Some(r) } else { None })
                    .collect();
                (ads, arows, Some(w))
            } else {
                (bds_raw, brows_raw, None)
            };
            let bw_spec = if let Some(weights) = bw_opt {
                let w_cells: Vec<Cell> = weights.into_iter().map(Cell::Number).collect();
                let w_col = bds.variables.len();
                bds.add_variable("__mi_aug_w".to_string(), VariableType::Double, w_cells)?;
                Some(WeightSpec {
                    kind: WeightKind::IWeight,
                    col: w_col,
                })
            } else {
                None
            };
            let b_off_col = if opts.offset_is_log {
                if let Some(oc) = opts.offset_col {
                    let lvals: Vec<Cell> = bds
                        .rows
                        .iter()
                        .map(|r| {
                            r[oc]
                                .as_number()
                                .filter(|&v| v > 0.0)
                                .map(|v| Cell::Number(v.ln()))
                                .unwrap_or(Cell::Missing)
                        })
                        .collect();
                    let lc = bds.variables.len();
                    bds.add_variable("__mi_log_off".to_string(), VariableType::Double, lvals)?;
                    Some(lc)
                } else {
                    None
                }
            } else {
                opts.offset_col
            };
            let (bn, bt) = if bpp && opts.augment {
                expand_rhs_design(&bds, rhs_tokens, &brows)?
            } else {
                (bn_chk, bt_chk)
            };
            let bf = fit_ologit_mle(
                &bds,
                ivar_col,
                ivar.to_string(),
                bn,
                bt,
                &brows,
                VceMode::Oim,
                bw_spec,
                b_off_col,
            )?;
            (bf.coefs, bf.terms, bf.categories)
        } else {
            let mut ts = fitted.coefs.clone();
            for _ in 0..50 {
                let delta = draw_mvn_delta(&chol, 1.0, rng);
                let cand: Vec<f64> = fitted
                    .coefs
                    .iter()
                    .zip(&delta)
                    .map(|(a, b)| a + b)
                    .collect();
                if (1..n_cuts).all(|c| cand[p_x + c] > cand[p_x + c - 1]) {
                    ts = cand;
                    break;
                }
            }
            (ts, fitted.terms.clone(), fitted.categories.clone())
        };
        let d_px = draw_terms.len();
        let d_ncats = draw_cats.len();
        let d_ncuts = d_ncats.saturating_sub(1);
        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let Some(off) = row_offset(row, opts) else {
                if !opts.force {
                    return Err(crate::errors::rc_err(
                        498,
                        format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                    ));
                }
                col_vals.push(Cell::Missing);
                continue;
            };
            let mut eta = off;
            let mut ok = true;
            for (j, term) in draw_terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * theta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                let u = rng.uniform();
                let mut chosen = draw_cats[d_ncats - 1];
                for c in 0..d_ncuts {
                    let cdf = 1.0 / (1.0 + (-(theta_star[d_px + c] - eta)).exp());
                    if u < cdf {
                        chosen = draw_cats[c];
                        break;
                    }
                }
                col_vals.push(Cell::Number(chosen));
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok((out, pp))
}

/// Multinomial logistic imputation (`mi impute mlogit`). Returns `(draws, pp_detected)`.
pub fn impute_mlogit_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<(Vec<Vec<Cell>>, bool), String> {
    if opts.offset_col.is_some() {
        return Err(crate::errors::rc_err(
            198,
            "offset()/exposure() not allowed with mi impute mlogit",
        ));
    }
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask = obs_mask_for(dataset, ivar_col, sample_mask, opts);
    let obs_rows: Vec<usize> = obs_mask
        .iter()
        .enumerate()
        .filter_map(|(r, &m)| if m { Some(r) } else { None })
        .collect();
    let (term_names_chk, terms_chk) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let pp = detect_separation(dataset, ivar_col, &terms_chk, &obs_rows, false);
    if pp && !opts.augment && !opts.force {
        return Err(crate::errors::rc_err(
            498,
            format!("perfect prediction detected for '{ivar}'; specify augment or force"),
        ));
    }

    let (mut fit_ds, fit_rows, w_opt) = if pp && opts.augment {
        let (ads, amask, w) = build_augmented_dataset(dataset, ivar_col, rhs_tokens, &obs_rows)?;
        let arows: Vec<usize> = amask
            .iter()
            .enumerate()
            .filter_map(|(r, &m)| if m { Some(r) } else { None })
            .collect();
        (ads, arows, Some(w))
    } else {
        (dataset.clone(), obs_rows.clone(), None)
    };
    let w_spec = if let Some(weights) = w_opt {
        let w_cells: Vec<Cell> = weights.into_iter().map(Cell::Number).collect();
        let w_col = fit_ds.variables.len();
        fit_ds.add_variable("__mi_aug_w".to_string(), VariableType::Double, w_cells)?;
        Some(WeightSpec {
            kind: WeightKind::IWeight,
            col: w_col,
        })
    } else {
        None
    };
    let (fit_tn, fit_t) = if pp && opts.augment {
        expand_rhs_design(&fit_ds, rhs_tokens, &fit_rows)?
    } else {
        (term_names_chk, terms_chk)
    };
    let fitted = fit_mlogit_mle(
        &fit_ds,
        ivar_col,
        ivar.to_string(),
        fit_tn,
        fit_t,
        &fit_rows,
        opts.noconstant,
        opts.baseoutcome,
        VceMode::Oim,
        w_spec,
    )?;
    let base = fitted.base_outcome.unwrap_or(fitted.categories[0]);
    let non_base: Vec<f64> = fitted
        .categories
        .iter()
        .copied()
        .filter(|&c| (c - base).abs() >= 1e-9)
        .collect();
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (beta_star, draw_terms, draw_base, draw_non_base) = if opts.bootstrap {
            let bds_raw = make_bootstrap_ds(dataset, &obs_mask, rng);
            let brows_raw: Vec<usize> = (0..bds_raw.row_count()).collect();
            let (bn_chk, bt_chk) = expand_rhs_design(&bds_raw, rhs_tokens, &brows_raw)?;
            let bpp = detect_separation(&bds_raw, ivar_col, &bt_chk, &brows_raw, false);
            let (mut bds, brows, bw_opt) = if bpp && opts.augment {
                let (ads, amask, w) =
                    build_augmented_dataset(&bds_raw, ivar_col, rhs_tokens, &brows_raw)?;
                let arows: Vec<usize> = amask
                    .iter()
                    .enumerate()
                    .filter_map(|(r, &m)| if m { Some(r) } else { None })
                    .collect();
                (ads, arows, Some(w))
            } else {
                (bds_raw, brows_raw, None)
            };
            let bw_spec = if let Some(weights) = bw_opt {
                let w_cells: Vec<Cell> = weights.into_iter().map(Cell::Number).collect();
                let w_col = bds.variables.len();
                bds.add_variable("__mi_aug_w".to_string(), VariableType::Double, w_cells)?;
                Some(WeightSpec {
                    kind: WeightKind::IWeight,
                    col: w_col,
                })
            } else {
                None
            };
            let (bn, bt) = if bpp && opts.augment {
                expand_rhs_design(&bds, rhs_tokens, &brows)?
            } else {
                (bn_chk, bt_chk)
            };
            let bf = fit_mlogit_mle(
                &bds,
                ivar_col,
                ivar.to_string(),
                bn,
                bt,
                &brows,
                opts.noconstant,
                Some(base),
                VceMode::Oim,
                bw_spec,
            )?;
            let dbase = bf.base_outcome.unwrap_or(bf.categories[0]);
            let dnb: Vec<f64> = bf
                .categories
                .iter()
                .copied()
                .filter(|&c| (c - dbase).abs() >= 1e-9)
                .collect();
            (bf.coefs, bf.terms, dbase, dnb)
        } else {
            let delta = draw_mvn_delta(&chol, 1.0, rng);
            let bs = fitted
                .coefs
                .iter()
                .zip(&delta)
                .map(|(a, b)| a + b)
                .collect();
            (bs, fitted.terms.clone(), base, non_base.clone())
        };
        let d_n_eq = draw_non_base.len();
        let d_k_per_eq = draw_terms.len() + usize::from(!opts.noconstant);
        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut x_vals = Vec::with_capacity(d_k_per_eq);
            let mut ok = true;
            for term in &draw_terms {
                if let Some(v) = term.eval(row) {
                    x_vals.push(v);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                if !opts.force {
                    return Err(crate::errors::rc_err(
                        498,
                        format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                    ));
                }
                col_vals.push(Cell::Missing);
                continue;
            }
            if !opts.noconstant {
                x_vals.push(1.0);
            }
            let mut etas = Vec::with_capacity(d_n_eq);
            let mut max_eta = 0.0_f64;
            for m in 0..d_n_eq {
                let mut e = 0.0;
                for (j, &xv) in x_vals.iter().enumerate() {
                    e += xv * beta_star[m * d_k_per_eq + j];
                }
                if e > max_eta {
                    max_eta = e;
                }
                etas.push(e);
            }
            let base_ex = (-max_eta).exp();
            let sum_ex = base_ex + etas.iter().map(|&e| (e - max_eta).exp()).sum::<f64>();
            let u = rng.uniform();
            let mut cum = base_ex / sum_ex;
            let mut chosen = draw_base;
            if u >= cum {
                for (m, &cat_val) in draw_non_base.iter().enumerate() {
                    cum += (etas[m] - max_eta).exp() / sum_ex;
                    if u < cum || m + 1 == d_n_eq {
                        chosen = cat_val;
                        break;
                    }
                }
            }
            col_vals.push(Cell::Number(chosen));
        }
        out.push(col_vals);
    }
    Ok((out, pp))
}

/// Poisson regression imputation (`mi impute poisson`).
pub fn impute_poisson_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_rows: Vec<usize> = (0..n_rows)
        .filter(|&r| {
            sample_mask[r]
                && !dataset.rows[r][ivar_col].is_missing()
                && row_offset(&dataset.rows[r], opts).is_some()
        })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let fitted = fit_poisson_mle(
        dataset,
        ivar_col,
        ivar.to_string(),
        term_names,
        terms,
        &obs_rows,
        opts.noconstant,
        VceMode::Oim,
        None,
        opts.offset_col,
        opts.offset_is_log,
    )?;
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (beta_star, draw_terms) = if opts.bootstrap {
            let obs_mask = obs_mask_for(dataset, ivar_col, sample_mask, opts);
            let bds = make_bootstrap_ds(dataset, &obs_mask, rng);
            let brows: Vec<usize> = (0..bds.row_count()).collect();
            let (bn, bt) = expand_rhs_design(&bds, rhs_tokens, &brows)?;
            let bf = fit_poisson_mle(
                &bds,
                ivar_col,
                ivar.to_string(),
                bn,
                bt,
                &brows,
                opts.noconstant,
                VceMode::Oim,
                None,
                opts.offset_col,
                opts.offset_is_log,
            )?;
            (bf.coefs, bf.terms)
        } else {
            let delta = draw_mvn_delta(&chol, 1.0, rng);
            let bs = fitted
                .coefs
                .iter()
                .zip(&delta)
                .map(|(a, b)| a + b)
                .collect();
            (bs, fitted.terms.clone())
        };
        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let Some(off) = row_offset(row, opts) else {
                if !opts.force {
                    return Err(crate::errors::rc_err(
                        498,
                        format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                    ));
                }
                col_vals.push(Cell::Missing);
                continue;
            };
            let mut eta = off;
            let mut ok = true;
            for (j, term) in draw_terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                if !opts.noconstant {
                    eta += *beta_star.last().unwrap_or(&0.0);
                }
                let mu = eta.clamp(-20.0, 20.0).exp();
                col_vals.push(Cell::Number(draw_poisson(mu, rng)));
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Negative binomial constant-dispersion (NB1) MLE helper.
#[allow(clippy::needless_range_loop)]
fn fit_nb1_simple(
    y: &[f64],
    x: &[Vec<f64>],
    off: &[f64],
) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    let n = y.len();
    if n == 0 || x.is_empty() {
        return Err(crate::errors::rc_err(2000, "no observations"));
    }
    let p = x[0].len();
    let k = p + 1; // [betas..., lndelta]
    let mut theta = vec![0.0; k];
    let mean_y = (y.iter().sum::<f64>() / (n.max(1) as f64)).max(0.1);
    if p > 0 {
        theta[p - 1] = mean_y.ln();
    }
    theta[p] = 0.0; // delta = 1

    let ll_fn = |th: &[f64]| -> f64 {
        let delta = th[p].clamp(-12.0, 12.0).exp();
        let ln_p = -(1.0 + delta).ln();
        let ln_q = (delta / (1.0 + delta)).ln();
        let mut ll = 0.0;
        for i in 0..n {
            let eta: f64 = off[i] + (0..p).map(|j| x[i][j] * th[j]).sum::<f64>();
            let mu = eta.clamp(-20.0, 20.0).exp();
            let r = mu / delta;
            let lg_diff = crate::bayes::ln_gamma(r + y[i])
                - crate::bayes::ln_gamma(r)
                - crate::bayes::ln_gamma(y[i] + 1.0);
            ll += lg_diff + r * ln_p + y[i] * ln_q;
        }
        ll
    };

    // Coordinate/finite-difference quasi-Newton (BFGS-lite with steepest fallback)
    let eps = 1e-5;
    let grad_fn = |th: &[f64]| -> Vec<f64> {
        let mut g = vec![0.0; k];
        for j in 0..k {
            let mut tp = th.to_vec();
            let mut tm = th.to_vec();
            tp[j] += eps;
            tm[j] -= eps;
            g[j] = (ll_fn(&tp) - ll_fn(&tm)) / (2.0 * eps);
        }
        g
    };

    let mut inv_h = vec![vec![0.0; k]; k];
    for j in 0..k {
        inv_h[j][j] = 1.0;
    }
    let mut cur_ll = ll_fn(&theta);
    let mut g = grad_fn(&theta);
    for _ in 0..60 {
        let gnorm: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-5 {
            break;
        }
        let mut dir: Vec<f64> = (0..k)
            .map(|i| (0..k).map(|j| inv_h[i][j] * g[j]).sum::<f64>())
            .collect();
        let dot: f64 = dir.iter().zip(&g).map(|(a, b)| a * b).sum();
        if !dot.is_finite() || dot <= 0.0 {
            dir = g.clone();
        }
        let mut step = 1.0;
        let mut next_th = theta.clone();
        let mut next_ll = cur_ll;
        for _ in 0..20 {
            let cand: Vec<f64> = (0..k).map(|j| theta[j] + step * dir[j]).collect();
            let cll = ll_fn(&cand);
            if cll.is_finite() && cll > cur_ll {
                next_th = cand;
                next_ll = cll;
                break;
            }
            step *= 0.5;
        }
        if (next_ll - cur_ll).abs() < 1e-8 {
            break;
        }
        let s: Vec<f64> = (0..k).map(|j| next_th[j] - theta[j]).collect();
        let next_g = grad_fn(&next_th);
        let yv: Vec<f64> = (0..k).map(|j| g[j] - next_g[j]).collect(); // -Δg for neg Hessian
        let sy: f64 = s.iter().zip(&yv).map(|(a, b)| a * b).sum();
        if sy > 1e-10 {
            let rho = 1.0 / sy;
            let mut hy = vec![0.0; k];
            for i in 0..k {
                hy[i] = (0..k).map(|j| inv_h[i][j] * yv[j]).sum();
            }
            let yhy: f64 = yv.iter().zip(&hy).map(|(a, b)| a * b).sum();
            for i in 0..k {
                for j in 0..k {
                    inv_h[i][j] +=
                        (sy + yhy) * rho * rho * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
        theta = next_th;
        cur_ll = next_ll;
        g = next_g;
    }

    // Approximate negative Hessian via central differences of gradient
    let mut neg_h = vec![vec![0.0; k]; k];
    for j in 0..k {
        let mut tp = theta.clone();
        let mut tm = theta.clone();
        tp[j] += 1e-4;
        tm[j] -= 1e-4;
        let gp = grad_fn(&tp);
        let gm = grad_fn(&tm);
        for i in 0..k {
            neg_h[i][j] = -(gp[i] - gm[i]) / 2e-4;
        }
    }
    for i in 0..k {
        for j in (i + 1)..k {
            let avg = 0.5 * (neg_h[i][j] + neg_h[j][i]);
            neg_h[i][j] = avg;
            neg_h[j][i] = avg;
        }
        neg_h[i][i] = neg_h[i][i].max(1e-6);
    }
    let vcov = invert_matrix(&neg_h).unwrap_or_else(|_| {
        let mut d = vec![vec![0.0; k]; k];
        for i in 0..k {
            d[i][i] = 1.0 / neg_h[i][i].max(1e-4);
        }
        d
    });
    Ok((theta, vcov))
}

/// Negative binomial regression imputation (`mi impute nbreg`).
pub fn impute_nbreg_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_rows: Vec<usize> = (0..n_rows)
        .filter(|&r| {
            sample_mask[r]
                && !dataset.rows[r][ivar_col].is_missing()
                && row_offset(&dataset.rows[r], opts).is_some()
        })
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;

    let (coefs, vcov, fit_terms) = if opts.dispersion_const {
        let mut y = Vec::new();
        let mut x = Vec::new();
        let mut off = Vec::new();
        for &r in &obs_rows {
            let row = &dataset.rows[r];
            let (Some(yv), Some(ov)) = (row[ivar_col].as_number(), row_offset(row, opts)) else {
                continue;
            };
            let mut xr = Vec::with_capacity(terms.len() + 1);
            let mut ok = true;
            for t in &terms {
                if let Some(v) = t.eval(row) {
                    xr.push(v);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            if !opts.noconstant {
                xr.push(1.0);
            }
            y.push(yv);
            x.push(xr);
            off.push(ov);
        }
        let (th, vc) = fit_nb1_simple(&y, &x, &off)?;
        (th, vc, terms)
    } else {
        let fitted = fit_nbreg_mle(
            dataset,
            ivar_col,
            ivar.to_string(),
            term_names,
            terms,
            &obs_rows,
            opts.noconstant,
            VceMode::Oim,
            None,
            opts.offset_col,
            opts.offset_is_log,
        )?;
        (fitted.coefs, fitted.vcov, fitted.terms)
    };
    let chol = cholesky_lower(&vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (theta_star, draw_terms) = if opts.bootstrap {
            let obs_mask = obs_mask_for(dataset, ivar_col, sample_mask, opts);
            let bds = make_bootstrap_ds(dataset, &obs_mask, rng);
            let brows: Vec<usize> = (0..bds.row_count()).collect();
            let (bn, bt) = expand_rhs_design(&bds, rhs_tokens, &brows)?;
            if !opts.dispersion_const {
                let bf = fit_nbreg_mle(
                    &bds,
                    ivar_col,
                    ivar.to_string(),
                    bn,
                    bt,
                    &brows,
                    opts.noconstant,
                    VceMode::Oim,
                    None,
                    opts.offset_col,
                    opts.offset_is_log,
                )?;
                (bf.coefs, bf.terms)
            } else {
                let mut by = Vec::new();
                let mut bx = Vec::new();
                let mut boff = Vec::new();
                for &r in &brows {
                    let row = &bds.rows[r];
                    let (Some(yv), Some(ov)) =
                        (row[ivar_col].as_number(), row_offset(row, opts))
                    else {
                        continue;
                    };
                    let mut xr = Vec::with_capacity(bt.len() + 1);
                    let mut ok = true;
                    for t in &bt {
                        if let Some(v) = t.eval(row) {
                            xr.push(v);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }
                    if !opts.noconstant {
                        xr.push(1.0);
                    }
                    by.push(yv);
                    bx.push(xr);
                    boff.push(ov);
                }
                let (th, _) = fit_nb1_simple(&by, &bx, &boff)?;
                (th, bt)
            }
        } else {
            let delta = draw_mvn_delta(&chol, 1.0, rng);
            let ts = coefs.iter().zip(&delta).map(|(a, b)| a + b).collect();
            (ts, fit_terms.clone())
        };
        let draw_p_beta = draw_terms.len() + usize::from(!opts.noconstant);
        let disp = theta_star
            .get(draw_p_beta)
            .copied()
            .unwrap_or(0.0)
            .clamp(-12.0, 12.0)
            .exp();

        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let Some(off) = row_offset(row, opts) else {
                if !opts.force {
                    return Err(crate::errors::rc_err(
                        498,
                        format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                    ));
                }
                col_vals.push(Cell::Missing);
                continue;
            };
            let mut eta = off;
            let mut ok = true;
            for (j, term) in draw_terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * theta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                if !opts.noconstant {
                    eta += theta_star[draw_terms.len()];
                }
                let mu = eta.clamp(-20.0, 20.0).exp();
                col_vals.push(Cell::Number(draw_negbin(
                    mu,
                    disp,
                    opts.dispersion_const,
                    rng,
                )));
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Truncated normal MLE with observation-specific `[ll_i, ul_i]`.
#[allow(clippy::needless_range_loop)]
fn fit_truncreg_var_limits(
    y: &[f64],
    x: &[Vec<f64>],
    off: &[f64],
    los: &[Option<f64>],
    his: &[Option<f64>],
) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    let n = y.len();
    if n == 0 || x.is_empty() {
        return Err(crate::errors::rc_err(2000, "no observations"));
    }
    let p = x[0].len();
    let k = p + 1; // [betas..., lnsigma]
    let mut xtx = vec![vec![0.0; p]; p];
    let mut xty = vec![0.0; p];
    for i in 0..n {
        let yi = y[i] - off[i];
        for a in 0..p {
            xty[a] += x[i][a] * yi;
            for b in 0..p {
                xtx[a][b] += x[i][a] * x[i][b];
            }
        }
    }
    for a in 0..p {
        xtx[a][a] += 1e-8;
    }
    let inv = invert_matrix(&xtx)?;
    let mut theta = vec![0.0; k];
    for a in 0..p {
        theta[a] = (0..p).map(|b| inv[a][b] * xty[b]).sum();
    }
    let rss: f64 = (0..n)
        .map(|i| {
            let pred: f64 = off[i] + (0..p).map(|a| x[i][a] * theta[a]).sum::<f64>();
            (y[i] - pred).powi(2)
        })
        .sum();
    theta[p] = ((rss / (n.max(1) as f64)).sqrt().max(1e-3)).ln();

    let ll_fn = |th: &[f64]| -> f64 {
        let sigma = th[p].clamp(-12.0, 12.0).exp();
        let ln_s = sigma.ln();
        let mut ll = 0.0;
        for i in 0..n {
            let mu: f64 = off[i] + (0..p).map(|a| x[i][a] * th[a]).sum::<f64>();
            let z = (y[i] - mu) / sigma;
            let pa = los[i].map(|v| normal_cdf((v - mu) / sigma)).unwrap_or(0.0);
            let pb = his[i].map(|v| normal_cdf((v - mu) / sigma)).unwrap_or(1.0);
            let denom = (pb - pa).max(1e-30);
            ll += -0.5 * z * z - ln_s - denom.ln();
        }
        ll
    };
    let eps = 1e-5;
    let grad_fn = |th: &[f64]| -> Vec<f64> {
        let mut g = vec![0.0; k];
        for j in 0..k {
            let mut tp = th.to_vec();
            let mut tm = th.to_vec();
            tp[j] += eps;
            tm[j] -= eps;
            g[j] = (ll_fn(&tp) - ll_fn(&tm)) / (2.0 * eps);
        }
        g
    };
    let mut inv_h = vec![vec![0.0; k]; k];
    for j in 0..k {
        inv_h[j][j] = 1.0;
    }
    let mut cur_ll = ll_fn(&theta);
    let mut g = grad_fn(&theta);
    for _ in 0..80 {
        let gnorm: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-5 {
            break;
        }
        let mut dir: Vec<f64> = (0..k)
            .map(|i| (0..k).map(|j| inv_h[i][j] * g[j]).sum::<f64>())
            .collect();
        let dot: f64 = dir.iter().zip(&g).map(|(a, b)| a * b).sum();
        if !dot.is_finite() || dot <= 0.0 {
            dir = g.clone();
        }
        let mut step = 1.0;
        let mut next_th = theta.clone();
        let mut next_ll = cur_ll;
        for _ in 0..25 {
            let cand: Vec<f64> = (0..k).map(|j| theta[j] + step * dir[j]).collect();
            let cll = ll_fn(&cand);
            if cll.is_finite() && cll > cur_ll {
                next_th = cand;
                next_ll = cll;
                break;
            }
            step *= 0.5;
        }
        if (next_ll - cur_ll).abs() < 1e-9 {
            break;
        }
        let s: Vec<f64> = (0..k).map(|j| next_th[j] - theta[j]).collect();
        let next_g = grad_fn(&next_th);
        let yv: Vec<f64> = (0..k).map(|j| g[j] - next_g[j]).collect();
        let sy: f64 = s.iter().zip(&yv).map(|(a, b)| a * b).sum();
        if sy > 1e-10 {
            let rho = 1.0 / sy;
            let mut hy = vec![0.0; k];
            for i in 0..k {
                hy[i] = (0..k).map(|j| inv_h[i][j] * yv[j]).sum();
            }
            let yhy: f64 = yv.iter().zip(&hy).map(|(a, b)| a * b).sum();
            for i in 0..k {
                for j in 0..k {
                    inv_h[i][j] +=
                        (sy + yhy) * rho * rho * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
        theta = next_th;
        cur_ll = next_ll;
        g = next_g;
    }

    let mut neg_h = vec![vec![0.0; k]; k];
    for j in 0..k {
        let mut tp = theta.clone();
        let mut tm = theta.clone();
        tp[j] += 1e-4;
        tm[j] -= 1e-4;
        let gp = grad_fn(&tp);
        let gm = grad_fn(&tm);
        for i in 0..k {
            neg_h[i][j] = -(gp[i] - gm[i]) / 2e-4;
        }
    }
    for i in 0..k {
        for j in (i + 1)..k {
            let avg = 0.5 * (neg_h[i][j] + neg_h[j][i]);
            neg_h[i][j] = avg;
            neg_h[j][i] = avg;
        }
        neg_h[i][i] = neg_h[i][i].max(1e-6);
    }
    let vcov = invert_matrix(&neg_h).unwrap_or_else(|_| {
        let mut d = vec![vec![0.0; k]; k];
        for i in 0..k {
            d[i][i] = 1.0 / neg_h[i][i].max(1e-4);
        }
        d
    });
    Ok((theta, vcov))
}

/// Truncated regression imputation (`mi impute truncreg`).
/// Returns `(draws, n_trunc, n_ltrunc, n_rtrunc)`.
pub fn impute_truncreg_ext(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<(Vec<Vec<Cell>>, usize, usize, usize), String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let get_lo = |row: &[Cell]| -> Option<f64> {
        if let Some(c) = opts.ll_col {
            row[c].as_number()
        } else {
            opts.ll_const
        }
    };
    let get_hi = |row: &[Cell]| -> Option<f64> {
        if let Some(c) = opts.ul_col {
            row[c].as_number()
        } else {
            opts.ul_const
        }
    };

    let mut n_ltrunc = 0usize;
    let mut n_rtrunc = 0usize;
    let mut obs_rows = Vec::new();
    for r in 0..n_rows {
        if !sample_mask[r] {
            continue;
        }
        let row = &dataset.rows[r];
        let Some(y) = row[ivar_col].as_number() else {
            continue;
        };
        let lo = get_lo(row);
        let hi = get_hi(row);
        if let Some(l) = lo {
            if y <= l {
                n_ltrunc += 1;
                continue;
            }
        }
        if let Some(u) = hi {
            if y >= u {
                n_rtrunc += 1;
                continue;
            }
        }
        obs_rows.push(r);
    }
    let n_trunc = n_ltrunc + n_rtrunc;
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;

    let use_var_limits = opts.ll_col.is_some() || opts.ul_col.is_some();
    let collect_trunc_var = |ds: &Dataset,
                             rows: &[usize],
                             tlist: &[crate::regression::DesignTerm]|
     -> (Vec<f64>, Vec<Vec<f64>>, Vec<f64>, Vec<Option<f64>>, Vec<Option<f64>>) {
        let mut y = Vec::new();
        let mut x = Vec::new();
        let mut off = Vec::new();
        let mut los = Vec::new();
        let mut his = Vec::new();
        for &r in rows {
            let row = &ds.rows[r];
            let (Some(yv), Some(ov)) = (row[ivar_col].as_number(), row_offset(row, opts)) else {
                continue;
            };
            let mut xr = Vec::with_capacity(tlist.len() + 1);
            let mut ok = true;
            for t in tlist {
                if let Some(v) = t.eval(row) {
                    xr.push(v);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            if !opts.noconstant {
                xr.push(1.0);
            }
            y.push(yv);
            x.push(xr);
            off.push(ov);
            los.push(get_lo(row));
            his.push(get_hi(row));
        }
        (y, x, off, los, his)
    };
    let (coefs, vcov, fit_terms) = if use_var_limits {
        let (y, x, off, los, his) = collect_trunc_var(dataset, &obs_rows, &terms);
        let (th, vc) = fit_truncreg_var_limits(&y, &x, &off, &los, &his)?;
        (th, vc, terms)
    } else {
        let fitted = fit_truncreg_mle_with_offset(
            dataset,
            ivar_col,
            ivar.to_string(),
            term_names,
            terms,
            &obs_rows,
            opts.noconstant,
            opts.ll_const,
            opts.ul_const,
            VceMode::Oim,
            opts.offset_col,
            opts.offset_is_log,
        )?;
        // Delta-method transform (beta, sigma) -> (beta, ln(sigma)) so drawn sigma* > 0.
        let p_beta = fitted.terms.len() + usize::from(!opts.noconstant);
        let mut c = fitted.coefs;
        let mut vc = fitted.vcov;
        let s = c[p_beta].max(1e-8);
        c[p_beta] = s.ln();
        let k = vc.len();
        for j in 0..k {
            vc[p_beta][j] /= s;
        }
        for i in 0..k {
            vc[i][p_beta] /= s;
        }
        (c, vc, fitted.terms)
    };
    let chol = cholesky_lower(&vcov);
    let obs_rows_mask: Vec<bool> = {
        let mut m = vec![false; n_rows];
        for &r in &obs_rows {
            m[r] = true;
        }
        m
    };

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (theta_star, draw_terms, sigma_star) = if opts.bootstrap {
            let bds = make_bootstrap_ds(dataset, &obs_rows_mask, rng);
            let brows: Vec<usize> = (0..bds.row_count()).collect();
            let (bn, bt) = expand_rhs_design(&bds, rhs_tokens, &brows)?;
            if use_var_limits {
                let (y, x, off, los, his) = collect_trunc_var(&bds, &brows, &bt);
                let (th, _) = fit_truncreg_var_limits(&y, &x, &off, &los, &his)?;
                let pb = bt.len() + usize::from(!opts.noconstant);
                let sig = th[pb].clamp(-12.0, 12.0).exp();
                (th, bt, sig)
            } else {
                let bf = fit_truncreg_mle_with_offset(
                    &bds,
                    ivar_col,
                    ivar.to_string(),
                    bn,
                    bt,
                    &brows,
                    opts.noconstant,
                    opts.ll_const,
                    opts.ul_const,
                    VceMode::Oim,
                    opts.offset_col,
                    opts.offset_is_log,
                )?;
                let pb = bf.terms.len() + usize::from(!opts.noconstant);
                let sig = bf.coefs[pb].max(1e-8);
                (bf.coefs, bf.terms, sig)
            }
        } else {
            let delta = draw_mvn_delta(&chol, 1.0, rng);
            let ts: Vec<f64> = coefs.iter().zip(&delta).map(|(a, b)| a + b).collect();
            let pb = fit_terms.len() + usize::from(!opts.noconstant);
            let sig = ts[pb].clamp(-12.0, 12.0).exp();
            (ts, fit_terms.clone(), sig)
        };
        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            if !sample_mask[r] || !is_soft_missing(&row[ivar_col]) {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let Some(off) = row_offset(row, opts) else {
                if !opts.force {
                    return Err(crate::errors::rc_err(
                        498,
                        format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                    ));
                }
                col_vals.push(Cell::Missing);
                continue;
            };
            let mut eta = off;
            let mut ok = true;
            for (j, term) in draw_terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * theta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                if !opts.noconstant {
                    eta += theta_star[draw_terms.len()];
                }
                let lo = get_lo(row);
                let hi = get_hi(row);
                let draw = draw_truncated_normal(eta, sigma_star, lo, hi, rng);
                col_vals.push(Cell::Number(draw));
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{ivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok((out, n_trunc, n_ltrunc, n_rtrunc))
}

/// Interval regression imputation (`mi impute intreg`).
/// Returns `(draws, n_miss, n_cens, n_lcens, n_rcens, n_intcens)`.
pub fn impute_intreg_ext(
    dataset: &Dataset,
    newivar: &str,
    ll_col: usize,
    ul_col: usize,
    rhs_tokens: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<(Vec<Vec<Cell>>, usize, usize, usize, usize, usize), String> {
    let n_rows = dataset.row_count();
    let mut n_miss = 0usize;
    let mut n_lcens = 0usize;
    let mut n_rcens = 0usize;
    let mut n_intcens = 0usize;
    let mut obs_rows = Vec::new();
    for r in 0..n_rows {
        if !sample_mask[r] {
            continue;
        }
        let l = &dataset.rows[r][ll_col];
        let u = &dataset.rows[r][ul_col];
        if matches!(l, Cell::ExtendedMissing(_)) || matches!(u, Cell::ExtendedMissing(_)) {
            continue;
        }
        match (l.as_number(), u.as_number()) {
            (None, None) => n_miss += 1,
            (None, Some(_)) => {
                n_lcens += 1;
                obs_rows.push(r);
            }
            (Some(_), None) => {
                n_rcens += 1;
                obs_rows.push(r);
            }
            (Some(lv), Some(uv)) => {
                if lv > uv {
                    return Err("mi impute intreg: ll() must be <= ul()".to_string());
                }
                if (lv - uv).abs() > 1e-12 {
                    n_intcens += 1;
                }
                obs_rows.push(r);
            }
        }
    }
    let n_cens = n_lcens + n_rcens + n_intcens;
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let fitted = fit_intreg_with_offset(
        dataset,
        ll_col,
        ul_col,
        newivar.to_string(),
        term_names,
        terms,
        &obs_rows,
        opts.noconstant,
        VceMode::Oim,
        opts.offset_col,
        opts.offset_is_log,
    )?;
    let chol = cholesky_lower(&fitted.vcov);
    let obs_rows_mask: Vec<bool> = {
        let mut m = vec![false; n_rows];
        for &r in &obs_rows {
            m[r] = true;
        }
        m
    };

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let (theta_star, draw_terms) = if opts.bootstrap {
            let bds = make_bootstrap_ds(dataset, &obs_rows_mask, rng);
            let brows: Vec<usize> = (0..bds.row_count()).collect();
            let (bn, bt) = expand_rhs_design(&bds, rhs_tokens, &brows)?;
            let bf = fit_intreg_with_offset(
                &bds,
                ll_col,
                ul_col,
                newivar.to_string(),
                bn,
                bt,
                &brows,
                opts.noconstant,
                VceMode::Oim,
                opts.offset_col,
                opts.offset_is_log,
            )?;
            (bf.coefs, bf.terms)
        } else {
            let delta = draw_mvn_delta(&chol, 1.0, rng);
            let ts: Vec<f64> = fitted
                .coefs
                .iter()
                .zip(&delta)
                .map(|(a, b)| a + b)
                .collect();
            (ts, fitted.terms.clone())
        };
        let d_p_beta = draw_terms.len() + usize::from(!opts.noconstant);
        let sigma_star = theta_star[d_p_beta].clamp(-12.0, 12.0).exp();
        let mut col_vals = Vec::with_capacity(n_rows);
        for (r, row) in dataset.rows.iter().enumerate() {
            let l = &row[ll_col];
            let u = &row[ul_col];
            if matches!(l, Cell::ExtendedMissing(_)) || matches!(u, Cell::ExtendedMissing(_)) {
                col_vals.push(Cell::ExtendedMissing(
                    dta::stata::missing_value::MissingValue::A,
                ));
                continue;
            }
            if !sample_mask[r] {
                if let (Some(lv), Some(uv)) = (l.as_number(), u.as_number()) {
                    if (lv - uv).abs() <= 1e-12 {
                        col_vals.push(Cell::Number(lv));
                        continue;
                    }
                }
                col_vals.push(Cell::Missing);
                continue;
            }
            let (ln, un) = (l.as_number(), u.as_number());
            if let (Some(lv), Some(uv)) = (ln, un) {
                if (lv - uv).abs() <= 1e-12 {
                    col_vals.push(Cell::Number(lv));
                    continue;
                }
            }
            let Some(off) = row_offset(row, opts) else {
                if !opts.force {
                    return Err(crate::errors::rc_err(
                        498,
                        format!("missing imputed values produced for '{newivar}'; specify force to proceed"),
                    ));
                }
                col_vals.push(Cell::Missing);
                continue;
            };
            let mut eta = off;
            let mut ok = true;
            for (j, term) in draw_terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * theta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                if !opts.noconstant {
                    eta += theta_star[draw_terms.len()];
                }
                let draw = draw_truncated_normal(eta, sigma_star, ln, un, rng);
                col_vals.push(Cell::Number(draw));
            } else if !opts.force {
                return Err(crate::errors::rc_err(
                    498,
                    format!("missing imputed values produced for '{newivar}'; specify force to proceed"),
                ));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok((out, n_miss, n_cens, n_lcens, n_rcens, n_intcens))
}

/// Dispatch helper for univariate methods inside `monotone` and `chained`.
pub fn impute_univariate_dispatch(
    method: &str,
    dataset: &Dataset,
    ivar: &str,
    rhs: &[String],
    m_new: usize,
    sample_mask: &[bool],
    opts: &ImputeOpts,
    rng: &MiRng<'_>,
) -> Result<(Vec<Vec<Cell>>, bool), String> {
    match method {
        "regress" | "reg" => Ok((
            impute_regress_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng)?,
            false,
        )),
        "pmm" => Ok((
            impute_pmm_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng)?,
            false,
        )),
        "logit" => impute_logit_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng),
        "ologit" => impute_ologit_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng),
        "mlogit" => impute_mlogit_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng),
        "poisson" => Ok((
            impute_poisson_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng)?,
            false,
        )),
        "nbreg" => Ok((
            impute_nbreg_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng)?,
            false,
        )),
        "truncreg" => {
            let (draws, _, _, _) =
                impute_truncreg_ext(dataset, ivar, rhs, m_new, sample_mask, opts, rng)?;
            Ok((draws, false))
        }
        "intreg" => {
            let (Some(lc), Some(uc)) = (opts.ll_col, opts.ul_col) else {
                return Err("mi impute intreg requires ll() and ul()".to_string());
            };
            let (draws, _, _, _, _, _) =
                impute_intreg_ext(dataset, ivar, lc, uc, rhs, m_new, sample_mask, opts, rng)?;
            Ok((draws, false))
        }
        other => Err(format!("mi impute method '{other}' is not implemented")),
    }
}
