use std::cell::RefCell;

use crate::dataset::{Cell, Dataset};
use crate::matrix::StataMatrix;
use crate::regression::{
    expand_rhs_design, fit_binary_mle, fit_mlogit_mle, fit_ologit_mle, fit_ols, fit_poisson_mle,
    invert_matrix, ModelKind, VceMode,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MiStyle {
    Wide,
    Mlong,
    Flong,
}

#[derive(Debug, Clone, Default)]
pub struct MiState {
    pub style: Option<MiStyle>,
    pub imputed_vars: Vec<String>,
    pub regular_vars: Vec<String>,
    pub passive_vars: Vec<String>,
    pub m_count: usize,
}

impl MiState {
    pub fn reset(&mut self) {
        self.style = None;
        self.imputed_vars.clear();
        self.regular_vars.clear();
        self.passive_vars.clear();
        self.m_count = 0;
    }
}

/// Deterministic PRNG helpers sharing Dodo's `set seed` state.
pub struct MiRng<'a> {
    state: &'a RefCell<u64>,
}

impl<'a> MiRng<'a> {
    pub fn new(state: &'a RefCell<u64>) -> Self {
        Self { state }
    }

    pub fn next_u64(&self) -> u64 {
        let mut s = self.state.borrow_mut();
        if *s == 0 {
            *s = 123456789;
        }
        // xorshift64*
        let mut x = *s;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        *s = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    pub fn uniform(&self) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        u.clamp(1e-15, 1.0 - 1e-15)
    }

    pub fn normal(&self) -> f64 {
        let u1 = self.uniform();
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }

    /// Draw a chi-square(df) variate (exact sum of squares for small df,
    /// Wilson-Hilferty cube approximation for large df).
    pub fn chi2(&self, df: usize) -> f64 {
        let df = df.max(1);
        if df <= 64 {
            let mut sum = 0.0;
            for _ in 0..df {
                let z = self.normal();
                sum += z * z;
            }
            sum.max(1e-12)
        } else {
            let k = df as f64;
            let z = self.normal();
            let t = 1.0 - 2.0 / (9.0 * k) + z * (2.0 / (9.0 * k)).sqrt();
            (k * t.max(0.05).powi(3)).max(1e-12)
        }
    }

    pub fn pick_index(&self, len: usize) -> usize {
        if len <= 1 {
            return 0;
        }
        (self.next_u64() as usize) % len
    }
}

/// Lower-triangular Cholesky factor L such that L * L^T ≈ A (PSD-safe).
pub fn cholesky_lower(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let p = a.len();
    let mut l = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..=i {
            let mut sum = a[i][j];
            for (&lik, &ljk) in l[i][..j].iter().zip(&l[j][..j]) {
                sum -= lik * ljk;
            }
            if i == j {
                l[i][j] = sum.max(0.0).sqrt();
            } else if l[j][j] > 1e-14 {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    l
}

/// Draw `m_new` imputed vectors for a single variable `ivar` using Bayesian
/// linear regression (`mi impute regress`).
pub fn impute_regress_draws(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask: Vec<bool> = (0..n_rows)
        .map(|r| !dataset.rows[r][ivar_col].is_missing())
        .collect();
    let fitted = fit_ols(dataset, ivar, rhs_tokens, &obs_mask, false, VceMode::Ols, None)?;
    let p = fitted.coefs.len();
    let df = fitted.df_r.max(1);
    let rss = fitted.rss.max(1e-12);
    let sigma2_hat = rss / (df as f64);
    // Unscaled (X'X)^-1 = vcov / sigma2_hat
    let xtx_inv: Vec<Vec<f64>> = fitted
        .vcov
        .iter()
        .map(|row| row.iter().map(|&v| v / sigma2_hat.max(1e-30)).collect())
        .collect();
    let chol = cholesky_lower(&xtx_inv);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let g = rng.chi2(df);
        let sigma_star = (rss / g).sqrt();
        let z: Vec<f64> = (0..p).map(|_| rng.normal()).collect();
        let mut beta_star = fitted.coefs.clone();
        for i in 0..p {
            let mut delta = 0.0;
            for j in 0..=i {
                delta += chol[i][j] * z[j];
            }
            beta_star[i] += sigma_star * delta;
        }
        let mut col_vals = Vec::with_capacity(n_rows);
        for row in &dataset.rows {
            if !row[ivar_col].is_missing() {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut eta = 0.0;
            let mut ok = true;
            for (j, term) in fitted.terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                eta += *beta_star.last().unwrap_or(&0.0);
                col_vals.push(Cell::Number(eta + sigma_star * rng.normal()));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Draw `m_new` imputed vectors for `ivar` using Predictive Mean Matching
/// (`mi impute pmm, knn(K)`).
pub fn impute_pmm_draws(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    knn: usize,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask: Vec<bool> = (0..n_rows)
        .map(|r| !dataset.rows[r][ivar_col].is_missing())
        .collect();
    let fitted = fit_ols(dataset, ivar, rhs_tokens, &obs_mask, false, VceMode::Ols, None)?;
    let p = fitted.coefs.len();
    let df = fitted.df_r.max(1);
    let rss = fitted.rss.max(1e-12);
    let sigma2_hat = rss / (df as f64);
    let xtx_inv: Vec<Vec<f64>> = fitted
        .vcov
        .iter()
        .map(|row| row.iter().map(|&v| v / sigma2_hat.max(1e-30)).collect())
        .collect();
    let chol = cholesky_lower(&xtx_inv);

    // Precompute observed donors: (yhat_obs, observed_y)
    let mut donors: Vec<(f64, Cell)> = Vec::new();
    for (r, &is_obs) in fitted.sample_mask.iter().enumerate() {
        if !is_obs {
            continue;
        }
        if let Some(xb) = fitted.predict_xb(dataset, r) {
            donors.push((xb, dataset.rows[r][ivar_col].clone()));
        }
    }
    if donors.is_empty() {
        return Err(format!("mi impute pmm: no observed donors for '{ivar}'"));
    }
    let k_donors = knn.clamp(1, donors.len());

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let g = rng.chi2(df);
        let sigma_star = (rss / g).sqrt();
        let z: Vec<f64> = (0..p).map(|_| rng.normal()).collect();
        let mut beta_star = fitted.coefs.clone();
        for i in 0..p {
            let mut delta = 0.0;
            for j in 0..=i {
                delta += chol[i][j] * z[j];
            }
            beta_star[i] += sigma_star * delta;
        }
        let mut col_vals = Vec::with_capacity(n_rows);
        for row in &dataset.rows {
            if !row[ivar_col].is_missing() {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut eta = 0.0;
            let mut ok = true;
            for (j, term) in fitted.terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                eta += *beta_star.last().unwrap_or(&0.0);
                // Find k_donors closest observed predictions
                let mut dists: Vec<(f64, usize)> = donors
                    .iter()
                    .enumerate()
                    .map(|(idx, (yh, _))| ((yh - eta).abs(), idx))
                    .collect();
                dists.sort_by(|a, b| a.0.total_cmp(&b.0));
                let chosen = dists[rng.pick_index(k_donors)].1;
                col_vals.push(donors[chosen].1.clone());
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Draw `m_new` imputed vectors for binary `ivar` using Bayesian logistic
/// regression (`mi impute logit`).
pub fn impute_logit_draws(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_mask: Vec<bool> = (0..n_rows)
        .map(|r| !dataset.rows[r][ivar_col].is_missing())
        .collect();
    let fitted = fit_binary_mle(
        dataset,
        ivar,
        rhs_tokens,
        &obs_mask,
        false,
        VceMode::Oim,
        ModelKind::Logit,
    )?;
    let p = fitted.coefs.len();
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let z: Vec<f64> = (0..p).map(|_| rng.normal()).collect();
        let mut beta_star = fitted.coefs.clone();
        for i in 0..p {
            let mut delta = 0.0;
            for j in 0..=i {
                delta += chol[i][j] * z[j];
            }
            beta_star[i] += delta;
        }
        let mut col_vals = Vec::with_capacity(n_rows);
        for row in &dataset.rows {
            if !row[ivar_col].is_missing() {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut eta = 0.0;
            let mut ok = true;
            for (j, term) in fitted.terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                eta += *beta_star.last().unwrap_or(&0.0);
                let pr = 1.0 / (1.0 + (-eta).exp());
                let draw = if rng.uniform() < pr { 1.0 } else { 0.0 };
                col_vals.push(Cell::Number(draw));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Draw from Poisson(lambda) using Knuth's algorithm for small lambda and
/// normal approximation for large lambda (> 30).
fn draw_poisson(lambda: f64, rng: &MiRng<'_>) -> f64 {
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

/// Generate `m_new` posterior predictive imputations via asymptotic Bayesian Poisson
/// regression (`mi impute poisson`).
pub fn impute_poisson_draws(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_rows: Vec<usize> = (0..n_rows)
        .filter(|&r| !dataset.rows[r][ivar_col].is_missing())
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let fitted = fit_poisson_mle(
        dataset,
        ivar_col,
        ivar.to_string(),
        term_names,
        terms,
        &obs_rows,
        false,
        VceMode::Oim,
        None,
        None,
        false,
    )?;
    let p = fitted.coefs.len();
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let z: Vec<f64> = (0..p).map(|_| rng.normal()).collect();
        let mut beta_star = fitted.coefs.clone();
        for i in 0..p {
            let mut delta = 0.0;
            for j in 0..=i {
                delta += chol[i][j] * z[j];
            }
            beta_star[i] += delta;
        }
        let mut col_vals = Vec::with_capacity(n_rows);
        for row in &dataset.rows {
            if !row[ivar_col].is_missing() {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut eta = 0.0;
            let mut ok = true;
            for (j, term) in fitted.terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * beta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                eta += *beta_star.last().unwrap_or(&0.0);
                let mu = eta.clamp(-20.0, 20.0).exp();
                col_vals.push(Cell::Number(draw_poisson(mu, rng)));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Generate `m_new` posterior predictive imputations via asymptotic Bayesian ordered
/// logistic regression (`mi impute ologit`).
pub fn impute_ologit_draws(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_rows: Vec<usize> = (0..n_rows)
        .filter(|&r| !dataset.rows[r][ivar_col].is_missing())
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let fitted = fit_ologit_mle(
        dataset,
        ivar_col,
        ivar.to_string(),
        term_names,
        terms,
        &obs_rows,
        VceMode::Oim,
        None,
        None,
    )?;
    let d = fitted.coefs.len();
    let p_x = fitted.terms.len();
    let n_cats = fitted.categories.len();
    let n_cuts = n_cats - 1;
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        // Draw theta* ~ N(theta_hat, V_hat), rejecting unordered cutpoints (max 50 tries)
        let mut theta_star = fitted.coefs.clone();
        for _attempt in 0..50 {
            let z: Vec<f64> = (0..d).map(|_| rng.normal()).collect();
            let mut cand = fitted.coefs.clone();
            for i in 0..d {
                let mut delta = 0.0;
                for j in 0..=i {
                    delta += chol[i][j] * z[j];
                }
                cand[i] += delta;
            }
            let ordered = (1..n_cuts).all(|c| cand[p_x + c] > cand[p_x + c - 1]);
            if ordered {
                theta_star = cand;
                break;
            }
        }
        let mut col_vals = Vec::with_capacity(n_rows);
        for row in &dataset.rows {
            if !row[ivar_col].is_missing() {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut eta = 0.0;
            let mut ok = true;
            for (j, term) in fitted.terms.iter().enumerate() {
                if let Some(v) = term.eval(row) {
                    eta += v * theta_star[j];
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                let u = rng.uniform();
                let mut chosen = fitted.categories[n_cats - 1];
                for c in 0..n_cuts {
                    let cdf = 1.0 / (1.0 + (-(theta_star[p_x + c] - eta)).exp());
                    if u < cdf {
                        chosen = fitted.categories[c];
                        break;
                    }
                }
                col_vals.push(Cell::Number(chosen));
            } else {
                col_vals.push(Cell::Missing);
            }
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Generate `m_new` posterior predictive imputations via asymptotic Bayesian multinomial
/// logistic regression (`mi impute mlogit`).
pub fn impute_mlogit_draws(
    dataset: &Dataset,
    ivar: &str,
    rhs_tokens: &[String],
    m_new: usize,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Cell>>, String> {
    let ivar_col = dataset.column_index(ivar)?;
    let n_rows = dataset.row_count();
    let obs_rows: Vec<usize> = (0..n_rows)
        .filter(|&r| !dataset.rows[r][ivar_col].is_missing())
        .collect();
    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &obs_rows)?;
    let fitted = fit_mlogit_mle(
        dataset,
        ivar_col,
        ivar.to_string(),
        term_names,
        terms,
        &obs_rows,
        false,
        None,
        VceMode::Oim,
        None,
    )?;
    let d = fitted.coefs.len();
    let base = fitted.base_outcome.unwrap_or(fitted.categories[0]);
    let non_base: Vec<f64> = fitted
        .categories
        .iter()
        .copied()
        .filter(|&c| (c - base).abs() >= 1e-9)
        .collect();
    let n_eq = non_base.len();
    let k_per_eq = fitted.terms.len() + 1;
    let chol = cholesky_lower(&fitted.vcov);

    let mut out = Vec::with_capacity(m_new);
    for _ in 0..m_new {
        let z: Vec<f64> = (0..d).map(|_| rng.normal()).collect();
        let mut beta_star = fitted.coefs.clone();
        for i in 0..d {
            let mut delta = 0.0;
            for j in 0..=i {
                delta += chol[i][j] * z[j];
            }
            beta_star[i] += delta;
        }
        let mut col_vals = Vec::with_capacity(n_rows);
        for row in &dataset.rows {
            if !row[ivar_col].is_missing() {
                col_vals.push(row[ivar_col].clone());
                continue;
            }
            let mut x_vals = Vec::with_capacity(k_per_eq);
            let mut ok = true;
            for term in &fitted.terms {
                if let Some(v) = term.eval(row) {
                    x_vals.push(v);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                col_vals.push(Cell::Missing);
                continue;
            }
            x_vals.push(1.0);
            let mut etas = Vec::with_capacity(n_eq);
            let mut max_eta = 0.0_f64;
            for m in 0..n_eq {
                let mut e = 0.0;
                for (j, &xv) in x_vals.iter().enumerate() {
                    e += xv * beta_star[m * k_per_eq + j];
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
            let mut chosen = base;
            if u >= cum {
                for (m, &cat_val) in non_base.iter().enumerate() {
                    cum += (etas[m] - max_eta).exp() / sum_ex;
                    if u < cum || m + 1 == n_eq {
                        chosen = cat_val;
                        break;
                    }
                }
            }
            col_vals.push(Cell::Number(chosen));
        }
        out.push(col_vals);
    }
    Ok(out)
}

/// Invert a lower-triangular matrix `L` in-place via forward substitution.
#[allow(clippy::needless_range_loop)]
fn invert_lower_triangular(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let mut inv = vec![vec![0.0; n]; n];
    for i in 0..n {
        let diag = if l[i][i].abs() > 1e-12 { l[i][i] } else { 1e-12 };
        inv[i][i] = 1.0 / diag;
        for j in 0..i {
            let mut sum = 0.0;
            for k in j..i {
                sum += l[i][k] * inv[k][j];
            }
            inv[i][j] = -sum / diag;
        }
    }
    inv
}

/// Generate `m_new` imputations via Multivariate Normal MCMC Data Augmentation
/// (`mi impute mvn`, Schafer 1997 / Stata `[MI] mi impute mvn`).
#[allow(clippy::needless_range_loop)]
pub fn impute_mvn_draws(
    dataset: &Dataset,
    ivars: &[String],
    rhs_tokens: &[String],
    m_new: usize,
    burnin: usize,
    burnbetween: usize,
    rng: &MiRng<'_>,
) -> Result<Vec<Vec<Vec<Cell>>>, String> {
    let q = ivars.len();
    if q == 0 {
        return Err("mi impute mvn requires at least one imputation variable".to_string());
    }
    let n_rows = dataset.row_count();
    let all_rows: Vec<usize> = (0..n_rows).collect();
    let ivar_cols: Vec<usize> = ivars
        .iter()
        .map(|v| dataset.column_index(v))
        .collect::<Result<Vec<_>, _>>()?;
    let (_, terms) = expand_rhs_design(dataset, rhs_tokens, &all_rows)?;
    let p = terms.len() + 1;

    // Collect rows where all RHS covariates are non-missing
    let mut valid_rows: Vec<usize> = Vec::new();
    let mut x_mat: Vec<Vec<f64>> = Vec::new();
    let mut y_mat: Vec<Vec<f64>> = Vec::new();
    let mut is_miss: Vec<Vec<bool>> = Vec::new();

    for r in 0..n_rows {
        let row = &dataset.rows[r];
        let mut xrow = Vec::with_capacity(p);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(row) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        xrow.push(1.0);
        let mut yrow = Vec::with_capacity(q);
        let mut mrow = Vec::with_capacity(q);
        for &c in &ivar_cols {
            if let Some(v) = row[c].as_number() {
                yrow.push(v);
                mrow.push(false);
            } else {
                yrow.push(0.0);
                mrow.push(true);
            }
        }
        valid_rows.push(r);
        x_mat.push(xrow);
        y_mat.push(yrow);
        is_miss.push(mrow);
    }

    let n = valid_rows.len();
    if n <= p + q {
        return Err("mi impute mvn: insufficient observations".to_string());
    }

    // Initialize missing Y cells with observed column means
    for j in 0..q {
        let mut sum = 0.0;
        let mut cnt = 0usize;
        for i in 0..n {
            if !is_miss[i][j] {
                sum += y_mat[i][j];
                cnt += 1;
            }
        }
        let mean_j = if cnt > 0 { sum / (cnt as f64) } else { 0.0 };
        for i in 0..n {
            if is_miss[i][j] {
                y_mat[i][j] = mean_j;
            }
        }
    }

    // Precompute (X'X)^-1 and its lower Cholesky
    let mut xtx = vec![vec![0.0; p]; p];
    for i in 0..n {
        for a in 0..p {
            for b in 0..p {
                xtx[a][b] += x_mat[i][a] * x_mat[i][b];
            }
        }
    }
    for a in 0..p {
        xtx[a][a] += 1e-10;
    }
    let xtx_inv = invert_matrix(&xtx)?;
    let chol_xtx_inv = cholesky_lower(&xtx_inv);

    let total_iters = burnin + (m_new.saturating_sub(1)) * burnbetween + 1;
    let mut saved: Vec<Vec<Vec<Cell>>> = Vec::with_capacity(m_new);

    for iter in 0..total_iters {
        // 1. P-step: OLS B_hat = (X'X)^-1 X'Y
        let mut xty = vec![vec![0.0; q]; p];
        for i in 0..n {
            for a in 0..p {
                for j in 0..q {
                    xty[a][j] += x_mat[i][a] * y_mat[i][j];
                }
            }
        }
        let mut b_hat = vec![vec![0.0; q]; p];
        for a in 0..p {
            for j in 0..q {
                let mut s = 0.0;
                for c in 0..p {
                    s += xtx_inv[a][c] * xty[c][j];
                }
                b_hat[a][j] = s;
            }
        }
        // Residual sum of squares S = (Y - X B_hat)' (Y - X B_hat)
        let mut s_mat = vec![vec![0.0; q]; q];
        for i in 0..n {
            let mut res = vec![0.0; q];
            for j in 0..q {
                let mut pred = 0.0;
                for a in 0..p {
                    pred += x_mat[i][a] * b_hat[a][j];
                }
                res[j] = y_mat[i][j] - pred;
            }
            for j in 0..q {
                for k in 0..q {
                    s_mat[j][k] += res[j] * res[k];
                }
            }
        }
        for j in 0..q {
            s_mat[j][j] += 1e-8;
        }
        let chol_s = cholesky_lower(&s_mat);

        // Inverse-Wishart draw Sigma* ~ IW(df = n - p, S) via Bartlett decomposition
        let df_base = n - p;
        let mut a_bart = vec![vec![0.0; q]; q];
        for j in 0..q {
            let df_j = df_base.saturating_sub(j).max(1);
            a_bart[j][j] = rng.chi2(df_j).max(1e-12).sqrt();
            for k in 0..j {
                a_bart[j][k] = rng.normal();
            }
        }
        let a_inv = invert_lower_triangular(&a_bart);
        // C = chol_s * a_inv^T, Sigma* = C * C^T
        let mut c_mat = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..q {
                let mut s = 0.0;
                for k in 0..q {
                    s += chol_s[i][k] * a_inv[j][k];
                }
                c_mat[i][j] = s;
            }
        }
        let mut sigma_star = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..q {
                let mut s = 0.0;
                for k in 0..q {
                    s += c_mat[i][k] * c_mat[j][k];
                }
                sigma_star[i][j] = s;
            }
        }
        let chol_sigma = cholesky_lower(&sigma_star);

        // Matrix-normal draw B* = B_hat + chol_xtx_inv * Z * chol_sigma^T
        let mut z_mat = vec![vec![0.0; q]; p];
        for a in 0..p {
            for j in 0..q {
                z_mat[a][j] = rng.normal();
            }
        }
        let mut lz = vec![vec![0.0; q]; p];
        for a in 0..p {
            for j in 0..q {
                let mut s = 0.0;
                for c in 0..=a {
                    s += chol_xtx_inv[a][c] * z_mat[c][j];
                }
                lz[a][j] = s;
            }
        }
        let mut b_star = b_hat;
        for a in 0..p {
            for j in 0..q {
                let mut s = 0.0;
                for k in 0..=j {
                    s += lz[a][k] * chol_sigma[j][k];
                }
                b_star[a][j] += s;
            }
        }

        // 2. I-step: draw Y_{i, M} | Y_{i, O}, X_i, B*, Sigma*
        for i in 0..n {
            let m_idx: Vec<usize> = (0..q).filter(|&j| is_miss[i][j]).collect();
            if m_idx.is_empty() {
                continue;
            }
            let o_idx: Vec<usize> = (0..q).filter(|&j| !is_miss[i][j]).collect();
            let mut mu_i = vec![0.0; q];
            for j in 0..q {
                let mut s = 0.0;
                for a in 0..p {
                    s += x_mat[i][a] * b_star[a][j];
                }
                mu_i[j] = s;
            }
            let nm = m_idx.len();
            let no = o_idx.len();
            let mut cond_mean: Vec<f64> = m_idx.iter().map(|&j| mu_i[j]).collect();
            let mut cond_cov: Vec<Vec<f64>> = (0..nm)
                .map(|a| (0..nm).map(|b| sigma_star[m_idx[a]][m_idx[b]]).collect())
                .collect();

            if no > 0 {
                let sig_oo: Vec<Vec<f64>> = (0..no)
                    .map(|a| (0..no).map(|b| sigma_star[o_idx[a]][o_idx[b]]).collect())
                    .collect();
                if let Ok(sig_oo_inv) = invert_matrix(&sig_oo) {
                    let mut k_gain = vec![vec![0.0; no]; nm];
                    for a in 0..nm {
                        for b in 0..no {
                            let mut s = 0.0;
                            for c in 0..no {
                                s += sigma_star[m_idx[a]][o_idx[c]] * sig_oo_inv[c][b];
                            }
                            k_gain[a][b] = s;
                        }
                    }
                    for a in 0..nm {
                        for b in 0..no {
                            cond_mean[a] += k_gain[a][b] * (y_mat[i][o_idx[b]] - mu_i[o_idx[b]]);
                        }
                        for b in 0..nm {
                            let mut sub = 0.0;
                            for c in 0..no {
                                sub += k_gain[a][c] * sigma_star[o_idx[c]][m_idx[b]];
                            }
                            cond_cov[a][b] -= sub;
                        }
                    }
                }
            }
            for a in 0..nm {
                cond_cov[a][a] = cond_cov[a][a].max(1e-12);
            }
            let chol_c = cholesky_lower(&cond_cov);
            let z: Vec<f64> = (0..nm).map(|_| rng.normal()).collect();
            for a in 0..nm {
                let mut draw = cond_mean[a];
                for b in 0..=a {
                    draw += chol_c[a][b] * z[b];
                }
                y_mat[i][m_idx[a]] = draw;
            }
        }

        // Snapshot at end of burnin and every burnbetween steps
        if iter >= burnin && (iter - burnin).is_multiple_of(burnbetween.max(1)) && saved.len() < m_new {
            let mut cols: Vec<Vec<Cell>> = (0..q)
                .map(|j| {
                    (0..n_rows)
                        .map(|r| dataset.rows[r][ivar_cols[j]].clone())
                        .collect()
                })
                .collect();
            for (i, &orig_r) in valid_rows.iter().enumerate() {
                for j in 0..q {
                    if is_miss[i][j] {
                        cols[j][orig_r] = Cell::Number(y_mat[i][j]);
                    }
                }
            }
            saved.push(cols);
        }
    }
    Ok(saved)
}

/// Rubin's Rules pooling output matching Stata `[MI] mi estimate` stored results.
#[derive(Debug, Clone)]
pub struct RubinResult {
    pub param_names: Vec<String>,
    pub m: usize,
    pub n_min: usize,
    pub n_max: usize,
    pub df_c: Option<f64>,
    pub b_mi: Vec<f64>,
    pub w_mi: Vec<Vec<f64>>,
    pub b_var_mi: Vec<Vec<f64>>,
    pub v_mi: Vec<Vec<f64>>,
    pub se_mi: Vec<f64>,
    pub df_mi: Vec<f64>,
    pub rvi_mi: Vec<f64>,
    pub fmi_mi: Vec<f64>,
    pub re_mi: Vec<f64>,
}

/// Combine M imputation estimates via Rubin's Rules + Barnard-Rubin (1999)
/// small-sample degrees of freedom (Stata `[MI] mi estimate` eqs. 1–4).
pub fn rubin_combine(
    param_names: Vec<String>,
    q_list: &[Vec<f64>],
    u_list: &[Vec<Vec<f64>>],
    n_list: &[usize],
    df_c: Option<f64>,
    nosmall: bool,
) -> Result<RubinResult, String> {
    let m = q_list.len();
    if m < 2 {
        return Err("mi estimate requires at least 2 imputations".to_string());
    }
    let k = param_names.len();
    let m_f = m as f64;

    // Pooled point estimate Q_bar = (1/M) sum Q_m
    let mut b_mi = vec![0.0; k];
    for q in q_list {
        for j in 0..k {
            b_mi[j] += q[j];
        }
    }
    for v in &mut b_mi {
        *v /= m_f;
    }

    // Within-imputation variance W = (1/M) sum U_m
    let mut w_mi = vec![vec![0.0; k]; k];
    for u in u_list {
        for i in 0..k {
            for j in 0..k {
                w_mi[i][j] += u[i][j];
            }
        }
    }
    for row in &mut w_mi {
        for v in row {
            *v /= m_f;
        }
    }

    // Between-imputation variance B = (1/(M-1)) sum (Q_m - Q_bar)(Q_m - Q_bar)'
    let mut b_var_mi = vec![vec![0.0; k]; k];
    for q in q_list {
        for i in 0..k {
            let di = q[i] - b_mi[i];
            for j in 0..k {
                b_var_mi[i][j] += di * (q[j] - b_mi[j]);
            }
        }
    }
    for row in &mut b_var_mi {
        for v in row {
            *v /= m_f - 1.0;
        }
    }

    // Total variance T = W + (1 + 1/M) * B
    let infl = 1.0 + 1.0 / m_f;
    let mut v_mi = vec![vec![0.0; k]; k];
    for i in 0..k {
        for j in 0..k {
            v_mi[i][j] = w_mi[i][j] + infl * b_var_mi[i][j];
        }
    }
    let se_mi: Vec<f64> = (0..k).map(|j| v_mi[j][j].max(0.0).sqrt()).collect();

    let mut rvi_mi = vec![0.0; k];
    let mut df_mi = vec![0.0; k];
    let mut fmi_mi = vec![0.0; k];
    let mut re_mi = vec![0.0; k];

    for j in 0..k {
        let u_j = w_mi[j][j];
        let b_j = b_var_mi[j][j];
        let t_j = v_mi[j][j];
        let r = if u_j > 1e-30 {
            infl * b_j / u_j
        } else {
            0.0
        };
        rvi_mi[j] = r;

        let nu_large = if r > 1e-12 {
            (m_f - 1.0) * (1.0 + 1.0 / r).powi(2)
        } else {
            1e12
        };

        let (nu, fmi) = if !nosmall {
            if let Some(nu_c) = df_c.filter(|&v| v > 0.0) {
                let gamma = if t_j > 1e-30 { infl * b_j / t_j } else { 0.0 };
                let nu_obs = nu_c * (nu_c + 1.0) * (1.0 - gamma).max(1e-12) / (nu_c + 3.0);
                let nu_small = 1.0 / (1.0 / nu_large + 1.0 / nu_obs);
                let lam = |v: f64| (v + 1.0) / (v + 3.0);
                let fmi_small = if t_j > 1e-30 {
                    (1.0 - (lam(nu_small) / lam(nu_c)) * (u_j / t_j)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (nu_small, fmi_small)
            } else {
                let fmi_large = (r + 2.0 / (nu_large + 3.0)) / (r + 1.0);
                (nu_large, fmi_large.clamp(0.0, 1.0))
            }
        } else {
            let fmi_large = (r + 2.0 / (nu_large + 3.0)) / (r + 1.0);
            (nu_large, fmi_large.clamp(0.0, 1.0))
        };

        df_mi[j] = nu;
        fmi_mi[j] = fmi;
        re_mi[j] = 1.0 / (1.0 + fmi / m_f);
    }

    let n_min = n_list.iter().copied().min().unwrap_or(0);
    let n_max = n_list.iter().copied().max().unwrap_or(0);

    Ok(RubinResult {
        param_names,
        m,
        n_min,
        n_max,
        df_c,
        b_mi,
        w_mi,
        b_var_mi,
        v_mi,
        se_mi,
        df_mi,
        rvi_mi,
        fmi_mi,
        re_mi,
    })
}

pub fn vec_to_row_matrix(vals: &[f64], col_names: &[String]) -> StataMatrix {
    let mut m = StataMatrix::filled(1, vals.len(), 0.0);
    m.data = vals.to_vec();
    m.row_names = vec!["y1".to_string()];
    m.col_names = col_names.to_vec();
    m
}

pub fn sq_to_matrix(mat: &[Vec<f64>], names: &[String]) -> StataMatrix {
    let k = names.len();
    let mut m = StataMatrix::filled(k, k, 0.0);
    for (i, row) in mat.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            m.data[i * k + j] = v;
        }
    }
    m.row_names = names.to_vec();
    m.col_names = names.to_vec();
    m
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rubin_rules_match_closed_form_equations() {
        // M = 3 imputations, 2 parameters
        let q = vec![vec![1.0, 2.0], vec![1.2, 2.4], vec![0.8, 1.6]];
        let u = vec![
            vec![vec![0.04, 0.0], vec![0.0, 0.09]],
            vec![vec![0.04, 0.0], vec![0.0, 0.09]],
            vec![vec![0.04, 0.0], vec![0.0, 0.09]],
        ];
        let res = rubin_combine(
            vec!["x".to_string(), "_cons".to_string()],
            &q,
            &u,
            &[100, 100, 100],
            Some(98.0),
            false,
        )
        .unwrap();

        // Q_bar = [1.0, 2.0], W = [0.04, 0.09]
        // B_0 = ((0)^2 + (0.2)^2 + (-0.2)^2) / 2 = 0.04
        // T_0 = 0.04 + (4/3)*0.04 = 0.0933333333
        assert!((res.b_mi[0] - 1.0).abs() < 1e-12);
        assert!((res.b_mi[1] - 2.0).abs() < 1e-12);
        assert!((res.b_var_mi[0][0] - 0.04).abs() < 1e-12);
        assert!((res.v_mi[0][0] - (0.04 + (4.0 / 3.0) * 0.04)).abs() < 1e-12);
        // RVI_0 = (4/3)*0.04 / 0.04 = 4/3
        assert!((res.rvi_mi[0] - (4.0 / 3.0)).abs() < 1e-12);
        // Large-sample df = 2 * (1 + 3/4)^2 = 6.125; small-sample Barnard-Rubin < 6.125
        assert!(res.df_mi[0] > 4.0 && res.df_mi[0] < 6.125);
        assert!(res.fmi_mi[0] > 0.5 && res.fmi_mi[0] < 0.8);
    }
}
