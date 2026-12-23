use std::cell::RefCell;

use crate::dataset::{Cell, Dataset};
use crate::matrix::StataMatrix;
use crate::regression::{
    expand_rhs_design, fit_binary_mle, fit_ols, fit_poisson_mle, ModelKind, VceMode,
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
