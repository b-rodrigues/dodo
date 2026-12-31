#![allow(clippy::needless_range_loop)]
//! Panel-data unit-root / stationarity (`xtunitroot`) and cointegration
//! (`xtcointtest`) test engines.
//!
//! Covers all six `xtunitroot` subcommands:
//!   - Levin-Lin-Chu (2002) (`llc`)
//!   - Harris-Tzavalis (1999) (`ht`)
//!   - Breitung (2000; Breitung & Das 2005) (`breitung`)
//!   - Im-Pesaran-Shin (2003) (`ips`)
//!   - Fisher-type ADF / Phillips-Perron (Choi 2001) (`fisher`)
//!   - Hadri LM stationarity test (Hadri 2000) (`hadri`)
//!
//! Covers all three `xtcointtest` subcommands:
//!   - Kao (1999) (`kao`)
//!   - Pedroni (1999, 2004) (`pedroni`)
//!   - Westerlund (2005) (`westerlund`)

use std::collections::BTreeMap;
use std::f64::consts::PI;

use crate::regression::{
    chi2_sf, compute_xtx_inv_pub, invert_matrix, normal_cdf, normal_inv_cdf, solve_ols_qr,
    t_two_sided_p,
};

/// Deterministic specification for panel unit-root / cointegration tests.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DetSpec {
    NoConstant,
    Constant,
    Trend,
}

impl DetSpec {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NoConstant => "noconstant",
            Self::Constant => "constant",
            Self::Trend => "trend",
        }
    }
}

/// Kernel choice for HAC / long-run variance estimation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KernelType {
    Bartlett,
    Parzen,
    QuadraticSpectral,
}

impl KernelType {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "bartlett" | "bartlet" | "bartle" | "bartl" | "bart" | "bar" | "ba" | "nwest" => {
                Ok(Self::Bartlett)
            }
            "parzen" | "parze" | "parz" | "par" | "pa" | "gallant" => Ok(Self::Parzen),
            "quadraticspectral" | "quadraticspectra" | "quadraticspectr" | "quadraticspect"
            | "quadraticspec" | "quadraticspe" | "quadraticsp" | "quadratics" | "quadratic"
            | "qs" | "qspectral" => Ok(Self::QuadraticSpectral),
            other => Err(format!("invalid kernel {other}")),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Bartlett => "bartlett",
            Self::Parzen => "parzen",
            Self::QuadraticSpectral => "quadraticspectral",
        }
    }

    pub fn display_title(self) -> &'static str {
        match self {
            Self::Bartlett => "Bartlett",
            Self::Parzen => "Parzen",
            Self::QuadraticSpectral => "Quadratic spectral",
        }
    }

    /// Kernel weight `K(j, m)` with `z = j / (m + 1)`.
    pub fn weight(self, j: usize, m: usize) -> f64 {
        if j == 0 {
            return 1.0;
        }
        let z = (j as f64) / ((m as f64) + 1.0);
        match self {
            Self::Bartlett => {
                if z <= 1.0 {
                    1.0 - z
                } else {
                    0.0
                }
            }
            Self::Parzen => {
                if z <= 0.5 {
                    1.0 - 6.0 * z * z + 6.0 * z * z * z
                } else if z <= 1.0 {
                    2.0 * (1.0 - z).powi(3)
                } else {
                    0.0
                }
            }
            Self::QuadraticSpectral => {
                if z == 0.0 {
                    1.0
                } else {
                    let th = 6.0 * PI * z / 5.0;
                    3.0 * ((th.sin() / th) - th.cos()) / (th * th)
                }
            }
        }
    }

    /// Newey-West (1994) plug-in parameters `(q, c_gamma, pow_mstar, pow_t)`.
    fn nw_params(self) -> (i32, f64, f64, f64) {
        match self {
            Self::Bartlett => (1, 1.1447, 2.0 / 9.0, 1.0 / 3.0),
            Self::Parzen => (2, 2.6614, 4.0 / 25.0, 1.0 / 5.0),
            Self::QuadraticSpectral => (2, 1.3221, 2.0 / 25.0, 1.0 / 5.0),
        }
    }
}

/// Lag selection mode for ADF regressions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LagSpec {
    Fixed(usize),
    Aic(usize),
    Bic(usize),
    Hqic(usize),
}

impl LagSpec {
    pub fn method_name(self) -> Option<&'static str> {
        match self {
            Self::Fixed(_) => None,
            Self::Aic(_) => Some("aic"),
            Self::Bic(_) => Some("bic"),
            Self::Hqic(_) => Some("hqic"),
        }
    }

    pub fn method_title(self) -> Option<&'static str> {
        match self {
            Self::Fixed(_) => None,
            Self::Aic(_) => Some("AIC"),
            Self::Bic(_) => Some("BIC"),
            Self::Hqic(_) => Some("HQIC"),
        }
    }
}

/// Lag/bandwidth selection mode for kernel LRV estimation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KernelLagMode {
    Fixed(usize),
    Nwest,
    Llc,
}

impl KernelLagMode {
    pub fn method_name(self) -> &'static str {
        match self {
            Self::Fixed(_) => "fixed",
            Self::Nwest => "nwest",
            Self::Llc => "llc",
        }
    }
}

/// Single panel time series extracted in ascending time order.
#[derive(Debug, Clone)]
pub struct PanelSeries {
    pub times: Vec<f64>,
    pub y: Vec<f64>,
    /// Optional regressor columns (`xs[k][t]` for `k = 0..K`, `t = 0..T_i`).
    pub xs: Vec<Vec<f64>>,
}

/// Lower-tail Student-t CDF `P(T_df <= t)`.
pub fn t_cdf(t: f64, df: f64) -> f64 {
    if !t.is_finite() || df <= 0.0 {
        return f64::NAN;
    }
    let half = 0.5 * t_two_sided_p(t.abs(), df);
    if t <= 0.0 {
        half
    } else {
        1.0 - half
    }
}

/// Linear 1-D interpolation with endpoint clamping.
fn interp_1d(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    let n = xs.len();
    if n == 0 {
        return f64::NAN;
    }
    if x <= xs[0] {
        return ys[0];
    }
    if x >= xs[n - 1] {
        return ys[n - 1];
    }
    for i in 0..(n - 1) {
        if x >= xs[i] && x <= xs[i + 1] {
            let denom = xs[i + 1] - xs[i];
            if denom.abs() < 1e-30 {
                return ys[i];
            }
            let w = (x - xs[i]) / denom;
            return ys[i] + w * (ys[i + 1] - ys[i]);
        }
    }
    ys[n - 1]
}

/// Subtract cross-sectional means across panels sharing each exact time value.
pub fn cross_sectional_demean(panels: &mut [PanelSeries]) {
    let to_key = |t: f64| -> Option<crate::xt::PanelKey> { crate::xt::PanelKey::from_num(t) };
    let mut y_sum: BTreeMap<crate::xt::PanelKey, (f64, usize)> = BTreeMap::new();
    let n_x = panels.first().map(|p| p.xs.len()).unwrap_or(0);
    let mut x_sums: Vec<BTreeMap<crate::xt::PanelKey, (f64, usize)>> = vec![BTreeMap::new(); n_x];

    for p in panels.iter() {
        for (idx, &tv) in p.times.iter().enumerate() {
            let Some(key) = to_key(tv) else { continue };
            let e = y_sum.entry(key.clone()).or_insert((0.0, 0));
            e.0 += p.y[idx];
            e.1 += 1;
            for (k, xcol) in p.xs.iter().enumerate() {
                if k < n_x {
                    let xe = x_sums[k].entry(key.clone()).or_insert((0.0, 0));
                    xe.0 += xcol[idx];
                    xe.1 += 1;
                }
            }
        }
    }

    for p in panels.iter_mut() {
        for (idx, &tv) in p.times.iter().enumerate() {
            let Some(key) = to_key(tv) else { continue };
            if let Some(&(s, c)) = y_sum.get(&key) {
                if c > 0 {
                    p.y[idx] -= s / (c as f64);
                }
            }
            for (k, xcol) in p.xs.iter_mut().enumerate() {
                if k < n_x {
                    if let Some(&(s, c)) = x_sums[k].get(&key) {
                        if c > 0 {
                            xcol[idx] -= s / (c as f64);
                        }
                    }
                }
            }
        }
    }
}

/// Univariate kernel long-run variance estimator with divisor `div`.
pub fn lrv_1d(x: &[f64], kernel: KernelType, m: usize, div: f64) -> f64 {
    let n = x.len();
    if n == 0 || div <= 0.0 {
        return 0.0;
    }
    let g0: f64 = x.iter().map(|&v| v * v).sum::<f64>() / div;
    let mut acc = g0;
    let max_j = if kernel == KernelType::QuadraticSpectral && m > 0 {
        n.saturating_sub(1)
    } else {
        m.min(n.saturating_sub(1))
    };
    for j in 1..=max_j {
        let w = kernel.weight(j, m);
        if w == 0.0 {
            continue;
        }
        let mut cov = 0.0;
        for t in j..n {
            cov += x[t] * x[t - j];
        }
        acc += (2.0 / div) * w * cov;
    }
    acc
}

/// Multivariate contemporaneous and long-run covariance `(Sigma, Omega)` for `T x d` rows `w`.
pub fn matrix_lrv(w: &[Vec<f64>], kernel: KernelType, m: usize) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let n = w.len();
    let d = w.first().map(|r| r.len()).unwrap_or(0);
    let mut sigma = vec![vec![0.0; d]; d];
    if n == 0 || d == 0 {
        return (sigma.clone(), sigma);
    }
    let inv_n = 1.0 / (n as f64);
    for row in w {
        for r in 0..d {
            for c in 0..d {
                sigma[r][c] += row[r] * row[c] * inv_n;
            }
        }
    }
    let mut omega = sigma.clone();
    let max_j = if kernel == KernelType::QuadraticSpectral && m > 0 {
        n.saturating_sub(1)
    } else {
        m.min(n.saturating_sub(1))
    };
    for j in 1..=max_j {
        let kw = kernel.weight(j, m);
        if kw == 0.0 {
            continue;
        }
        let mut gj = vec![vec![0.0; d]; d];
        for t in j..n {
            for r in 0..d {
                for c in 0..d {
                    gj[r][c] += w[t][r] * w[t - j][c];
                }
            }
        }
        for r in 0..d {
            for c in 0..d {
                omega[r][c] += kw * inv_n * (gj[r][c] + gj[c][r]);
            }
        }
    }
    (sigma, omega)
}

/// Schur complement `mat[0][0] - mat[0][1..] * inv(mat[1..][1..]) * mat[1..][0]`.
fn schur_scalar(mat: &[Vec<f64>]) -> Result<f64, String> {
    let d = mat.len();
    if d == 0 {
        return Err("empty covariance matrix".to_string());
    }
    if d == 1 {
        return Ok(mat[0][0]);
    }
    let sub_d = d - 1;
    let mut sub = vec![vec![0.0; sub_d]; sub_d];
    for r in 0..sub_d {
        for c in 0..sub_d {
            sub[r][c] = mat[r + 1][c + 1];
        }
    }
    let inv_sub = invert_matrix(&sub)?;
    let mut quad = 0.0;
    for r in 0..sub_d {
        for c in 0..sub_d {
            quad += mat[0][r + 1] * inv_sub[r][c] * mat[c + 1][0];
        }
    }
    Ok(mat[0][0] - quad)
}

/// Newey-West (1994) automatic bandwidth selector for a univariate series.
pub fn nw_auto_lag_1d(x: &[f64], kernel: KernelType, cap_mstar: bool) -> usize {
    let n = x.len();
    if n <= 2 {
        return 0;
    }
    let (q, c_gamma, pow_mstar, pow_t) = kernel.nw_params();
    let m_star = ((4.0 * ((n as f64) / 100.0).powf(pow_mstar)).floor() as usize)
        .max(1)
        .min(n - 1);
    let inv_n = 1.0 / (n as f64);
    let mut sig = vec![0.0; m_star + 1];
    for j in 0..=m_star {
        let mut s = 0.0;
        for t in j..n {
            s += x[t] * x[t - j];
        }
        sig[j] = s * inv_n;
    }
    let mut s0 = sig[0];
    let mut s_q = 0.0;
    for j in 1..=m_star {
        s0 += 2.0 * sig[j];
        s_q += 2.0 * (j as f64).powi(q) * sig[j];
    }
    if !s0.is_finite() || s0.abs() < 1e-30 {
        return 0;
    }
    let exp_g = 1.0 / ((2 * q + 1) as f64);
    let gamma = c_gamma * ((s_q / s0).powi(2)).powf(exp_g);
    let m_raw = gamma * (n as f64).powf(pow_t);
    if !m_raw.is_finite() || m_raw <= 0.0 {
        return 0;
    }
    let m = m_raw.floor() as usize;
    if cap_mstar {
        m.min(m_star)
    } else {
        m.min(n - 1)
    }
}

/// Multivariate trace Newey-West (1994) automatic lag selector on demeaned `T x d` matrix `w`.
/// Empirically matches `xtcointtest kao` on `xtcoint.dta` (`avg_m = 3.61` vs Stata `3.60`).
pub fn nw_auto_lag_trace(w: &[Vec<f64>], kernel: KernelType) -> usize {
    let n = w.len();
    let d = w.first().map(|r| r.len()).unwrap_or(0);
    if n <= 2 || d == 0 {
        return 0;
    }
    let mut means = vec![0.0; d];
    for row in w {
        for c in 0..d {
            means[c] += row[c];
        }
    }
    for m in &mut means {
        *m /= n as f64;
    }
    let wd: Vec<Vec<f64>> = w
        .iter()
        .map(|row| (0..d).map(|c| row[c] - means[c]).collect())
        .collect();

    let (q, c_gamma, pow_mstar, pow_t) = kernel.nw_params();
    let m_star = ((4.0 * ((n as f64) / 100.0).powf(pow_mstar)).floor() as usize)
        .max(1)
        .min(n - 1);
    let inv_n = 1.0 / (n as f64);
    let mut sig = vec![0.0; m_star + 1];
    for j in 0..=m_star {
        let mut s = 0.0;
        for t in j..n {
            for c in 0..d {
                s += wd[t][c] * wd[t - j][c];
            }
        }
        sig[j] = s * inv_n;
    }
    let mut s0 = sig[0];
    let mut s_q = 0.0;
    for j in 1..=m_star {
        s0 += 2.0 * sig[j];
        s_q += 2.0 * (j as f64).powi(q) * sig[j];
    }
    if !s0.is_finite() || s0.abs() < 1e-30 {
        return 0;
    }
    let exp_g = 1.0 / ((2 * q + 1) as f64);
    let gamma = c_gamma * ((s_q / s0).powi(2)).powf(exp_g);
    let m_raw = gamma * (n as f64).powf(pow_t);
    if !m_raw.is_finite() || m_raw <= 0.0 {
        return 0;
    }
    (m_raw.floor() as usize).min(n - 1)
}

/// Residualize `y` on design matrix `x` via OLS QR (`y - X * beta`).
fn ols_residuals(x: &[Vec<f64>], y: &[f64]) -> Vec<f64> {
    let n = y.len();
    let p = x.first().map(|r| r.len()).unwrap_or(0);
    if p == 0 || n == 0 {
        return y.to_vec();
    }
    let (beta, _, _) = solve_ols_qr(x.to_vec(), y.to_vec());
    let mut res = Vec::with_capacity(n);
    for i in 0..n {
        let mut yhat = 0.0;
        for j in 0..p {
            yhat += x[i][j] * beta[j];
        }
        res.push(y[i] - yhat);
    }
    res
}

fn demean_vec(v: &[f64]) -> Vec<f64> {
    if v.is_empty() {
        return Vec::new();
    }
    let m = v.iter().sum::<f64>() / (v.len() as f64);
    v.iter().map(|&x| x - m).collect()
}

fn demean_matrix_cols(w: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = w.len();
    let d = w.first().map(|r| r.len()).unwrap_or(0);
    if n == 0 || d == 0 {
        return Vec::new();
    }
    let mut means = vec![0.0; d];
    for row in w {
        for c in 0..d {
            means[c] += row[c];
        }
    }
    for m in &mut means {
        *m /= n as f64;
    }
    w.iter()
        .map(|row| (0..d).map(|c| row[c] - means[c]).collect())
        .collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

/// Information criterion value given residual sum of squares `rss`, obs count `m`, param count `k`.
fn info_criterion(lag_spec: LagSpec, rss: f64, m: usize, k: usize) -> f64 {
    let mf = m as f64;
    let kf = k as f64;
    let base = (rss / mf).max(1e-300).ln();
    match lag_spec {
        LagSpec::Fixed(_) => base,
        LagSpec::Aic(_) => base + 2.0 * kf / mf,
        LagSpec::Bic(_) => base + kf * mf.ln() / mf,
        LagSpec::Hqic(_) => base + 2.0 * kf * mf.ln().ln() / mf,
    }
}

/// Select optimal ADF lag order `p` in `0..=pmax` over common sample `t = (pmax+1)..T`
/// for a single panel series `y`.
fn select_adf_lag_panel(y: &[f64], det: DetSpec, lag_spec: LagSpec, pmax: usize) -> usize {
    let t_len = y.len();
    if t_len <= pmax + 2 {
        return 0;
    }
    let dy: Vec<f64> = (1..t_len).map(|t| y[t] - y[t - 1]).collect();
    let start_t = pmax + 1;
    let m = t_len - start_t;
    let y_dep: Vec<f64> = (start_t..t_len).map(|t| dy[t - 1]).collect();

    let mut best_p = 0usize;
    let mut best_ic = f64::INFINITY;
    for p in 0..=pmax {
        let mut x_mat = Vec::with_capacity(m);
        for t in start_t..t_len {
            let mut row = vec![y[t - 1]];
            match det {
                DetSpec::NoConstant => {}
                DetSpec::Constant => row.push(1.0),
                DetSpec::Trend => {
                    row.push(1.0);
                    row.push((t + 1) as f64);
                }
            }
            for l in 1..=p {
                row.push(dy[t - 1 - l]);
            }
            x_mat.push(row);
        }
        let k = x_mat[0].len();
        if m <= k {
            continue;
        }
        let resid = ols_residuals(&x_mat, &y_dep);
        let rss: f64 = resid.iter().map(|&r| r * r).sum();
        let ic = info_criterion(lag_spec, rss, m, k);
        if ic < best_ic {
            best_ic = ic;
            best_p = p;
        }
    }
    best_p
}

// ---------------------------------------------------------------------------
// Published statistical tables: LLC (2002) Table 2 & IPS (2003) Tables 1-3
// ---------------------------------------------------------------------------

const LLC_TN: [f64; 13] = [
    25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0, 250.0, 500.0,
];
const LLC_MU_NONE: [f64; 13] = [
    0.004, 0.003, 0.002, 0.002, 0.001, 0.001, 0.001, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
];
const LLC_SIG_NONE: [f64; 13] = [
    1.049, 1.035, 1.027, 1.021, 1.017, 1.014, 1.011, 1.008, 1.007, 1.006, 1.005, 1.001, 1.000,
];
const LLC_MU_CONST: [f64; 13] = [
    -0.554, -0.546, -0.541, -0.537, -0.533, -0.531, -0.527, -0.524, -0.521, -0.520, -0.518, -0.509,
    -0.500,
];
const LLC_SIG_CONST: [f64; 13] = [
    0.919, 0.889, 0.867, 0.850, 0.837, 0.826, 0.810, 0.798, 0.789, 0.782, 0.776, 0.742, 0.707,
];
const LLC_MU_TREND: [f64; 13] = [
    -0.703, -0.674, -0.653, -0.637, -0.624, -0.614, -0.598, -0.587, -0.578, -0.571, -0.566, -0.533,
    -0.500,
];
const LLC_SIG_TREND: [f64; 13] = [
    1.003, 0.949, 0.906, 0.871, 0.842, 0.818, 0.780, 0.751, 0.728, 0.710, 0.695, 0.603, 0.500,
];

fn llc_moments(t_tilde: f64, det: DetSpec) -> (f64, f64) {
    match det {
        DetSpec::NoConstant => (
            interp_1d(&LLC_TN, &LLC_MU_NONE, t_tilde),
            interp_1d(&LLC_TN, &LLC_SIG_NONE, t_tilde),
        ),
        DetSpec::Constant => (
            interp_1d(&LLC_TN, &LLC_MU_CONST, t_tilde),
            interp_1d(&LLC_TN, &LLC_SIG_CONST, t_tilde),
        ),
        DetSpec::Trend => (
            interp_1d(&LLC_TN, &LLC_MU_TREND, t_tilde),
            interp_1d(&LLC_TN, &LLC_SIG_TREND, t_tilde),
        ),
    }
}

// IPS (2003) Table 1: T grid for constant (6..2000)
const IPS_T1_GRID: [f64; 15] = [
    6.0, 7.0, 8.0, 9.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 100.0, 500.0, 1000.0, 2000.0,
];
const IPS_T1_CONST_L_MU: [f64; 15] = [
    -1.125, -1.178, -1.214, -1.244, -1.274, -1.349, -1.395, -1.423, -1.439, -1.463, -1.477, -1.504,
    -1.526, -1.526, -1.533,
];
const IPS_T1_CONST_L_VA: [f64; 15] = [
    0.497, 0.506, 0.506, 0.527, 0.521, 0.565, 0.592, 0.609, 0.623, 0.639, 0.656, 0.683, 0.704,
    0.702, 0.706,
];
const IPS_T1_CONST_R_MU: [f64; 15] = [
    -1.520, -1.514, -1.501, -1.501, -1.504, -1.514, -1.522, -1.520, -1.526, -1.523, -1.527, -1.532,
    -1.531, -1.529, -1.533,
];
const IPS_T1_CONST_R_VA: [f64; 15] = [
    1.745, 1.414, 1.228, 1.132, 1.069, 0.923, 0.851, 0.809, 0.789, 0.770, 0.760, 0.735, 0.715,
    0.707, 0.706,
];

// IPS (2003) Table 1 trend left pane (t-tilde)
const IPS_T1_TREND_GRID: [f64; 14] = [
    7.0, 8.0, 9.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 100.0, 500.0, 1000.0, 2000.0,
];
const IPS_T1_TREND_L_MU: [f64; 14] = [
    -1.357, -1.470, -1.559, -1.630, -1.825, -1.919, -1.976, -2.012, -2.055, -2.083, -2.132, -2.171,
    -2.175, -2.179,
];
const IPS_T1_TREND_L_VA: [f64; 14] = [
    0.270, 0.289, 0.304, 0.320, 0.382, 0.422, 0.451, 0.471, 0.502, 0.517, 0.558, 0.587, 0.592,
    0.597,
];

// IPS (2003) Table 3: p = 0..=8 rows, T = [10, 15, 20, 25, 30, 40, 50, 60, 70, 100] cols
const IPS_T3_T: [f64; 10] = [10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 70.0, 100.0];
const IPS_T3_CONST_MU: [[f64; 10]; 9] = [
    [-1.504, -1.514, -1.522, -1.520, -1.526, -1.523, -1.527, -1.519, -1.524, -1.532],
    [-1.488, -1.503, -1.516, -1.514, -1.519, -1.520, -1.524, -1.519, -1.522, -1.530],
    [-1.319, -1.387, -1.428, -1.443, -1.460, -1.476, -1.493, -1.490, -1.498, -1.514],
    [-1.306, -1.366, -1.413, -1.433, -1.453, -1.471, -1.489, -1.486, -1.495, -1.512],
    [-1.171, -1.260, -1.329, -1.363, -1.394, -1.428, -1.454, -1.458, -1.470, -1.495],
    [f64::NAN, f64::NAN, -1.313, -1.351, -1.384, -1.421, -1.451, -1.454, -1.467, -1.494],
    [f64::NAN, f64::NAN, f64::NAN, -1.289, -1.331, -1.380, -1.418, -1.427, -1.444, -1.476],
    [f64::NAN, f64::NAN, f64::NAN, -1.273, -1.319, -1.371, -1.411, -1.423, -1.441, -1.474],
    [f64::NAN, f64::NAN, f64::NAN, -1.212, -1.266, -1.329, -1.377, -1.393, -1.415, -1.456],
];
const IPS_T3_CONST_VA: [[f64; 10]; 9] = [
    [1.069, 0.923, 0.851, 0.809, 0.789, 0.770, 0.760, 0.749, 0.736, 0.735],
    [1.255, 1.011, 0.915, 0.861, 0.831, 0.803, 0.781, 0.770, 0.753, 0.745],
    [1.421, 1.078, 0.969, 0.905, 0.865, 0.830, 0.798, 0.789, 0.766, 0.754],
    [1.759, 1.181, 1.037, 0.952, 0.907, 0.858, 0.819, 0.802, 0.782, 0.761],
    [2.080, 1.279, 1.097, 1.005, 0.946, 0.886, 0.842, 0.819, 0.801, 0.771],
    [f64::NAN, f64::NAN, 1.171, 1.055, 0.980, 0.912, 0.863, 0.839, 0.814, 0.781],
    [f64::NAN, f64::NAN, f64::NAN, 1.114, 1.023, 0.942, 0.886, 0.858, 0.834, 0.795],
    [f64::NAN, f64::NAN, f64::NAN, 1.164, 1.062, 0.968, 0.910, 0.875, 0.851, 0.806],
    [f64::NAN, f64::NAN, f64::NAN, 1.217, 1.105, 0.996, 0.929, 0.896, 0.871, 0.818],
];
const IPS_T3_TREND_MU: [[f64; 10]; 9] = [
    [-2.166, -2.167, -2.168, -2.167, -2.172, -2.173, -2.176, -2.174, -2.174, -2.177],
    [-2.173, -2.169, -2.172, -2.172, -2.173, -2.177, -2.180, -2.178, -2.176, -2.179],
    [-1.914, -1.999, -2.047, -2.074, -2.095, -2.120, -2.137, -2.143, -2.146, -2.158],
    [-1.922, -1.977, -2.032, -2.065, -2.091, -2.117, -2.137, -2.142, -2.146, -2.158],
    [-1.750, -1.823, -1.911, -1.968, -2.009, -2.057, -2.091, -2.103, -2.114, -2.135],
    [f64::NAN, f64::NAN, -1.888, -1.955, -1.998, -2.051, -2.087, -2.101, -2.111, -2.135],
    [f64::NAN, f64::NAN, f64::NAN, -1.868, -1.923, -1.995, -2.042, -2.065, -2.081, -2.113],
    [f64::NAN, f64::NAN, f64::NAN, -1.851, -1.912, -1.986, -2.036, -2.063, -2.079, -2.112],
    [f64::NAN, f64::NAN, f64::NAN, -1.761, -1.835, -1.925, -1.987, -2.024, -2.046, -2.088],
];
const IPS_T3_TREND_VA: [[f64; 10]; 9] = [
    [1.132, 0.869, 0.763, 0.713, 0.690, 0.655, 0.633, 0.621, 0.610, 0.597],
    [1.453, 0.975, 0.845, 0.769, 0.734, 0.687, 0.654, 0.641, 0.627, 0.605],
    [1.627, 1.036, 0.882, 0.796, 0.756, 0.702, 0.661, 0.653, 0.634, 0.613],
    [2.482, 1.214, 0.983, 0.861, 0.808, 0.735, 0.688, 0.674, 0.650, 0.625],
    [3.947, 1.332, 1.052, 0.913, 0.845, 0.759, 0.705, 0.685, 0.662, 0.629],
    [f64::NAN, f64::NAN, 1.165, 0.991, 0.899, 0.792, 0.730, 0.705, 0.673, 0.638],
    [f64::NAN, f64::NAN, f64::NAN, 1.055, 0.945, 0.828, 0.753, 0.725, 0.689, 0.650],
    [f64::NAN, f64::NAN, f64::NAN, 1.145, 1.009, 0.872, 0.786, 0.747, 0.713, 0.661],
    [f64::NAN, f64::NAN, f64::NAN, 1.208, 1.063, 0.902, 0.808, 0.766, 0.728, 0.670],
];

// IPS (2003) Table 2 exact critical values: N rows (8) x T cols (11)
const IPS_T2_N: [usize; 8] = [5, 7, 10, 15, 20, 25, 50, 100];
const IPS_T2_T: [usize; 11] = [5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 100];
const IPS_T2_INT_1: [[f64; 11]; 8] = [
    [-3.79, -2.66, -2.54, -2.50, -2.46, -2.44, -2.43, -2.42, -2.42, -2.40, -2.40],
    [-3.45, -2.47, -2.38, -2.33, -2.32, -2.31, -2.29, -2.28, -2.28, -2.28, -2.27],
    [-3.06, -2.32, -2.24, -2.21, -2.19, -2.18, -2.16, -2.16, -2.16, -2.16, -2.15],
    [-2.79, -2.14, -2.10, -2.08, -2.07, -2.05, -2.04, -2.05, -2.04, -2.04, -2.04],
    [-2.61, -2.06, -2.02, -2.00, -1.99, -1.99, -1.98, -1.98, -1.98, -1.97, -1.97],
    [-2.51, -2.01, -1.97, -1.95, -1.94, -1.94, -1.93, -1.93, -1.93, -1.93, -1.92],
    [-2.20, -1.85, -1.83, -1.82, -1.82, -1.82, -1.81, -1.81, -1.81, -1.81, -1.81],
    [-2.00, -1.75, -1.74, -1.73, -1.73, -1.73, -1.73, -1.73, -1.73, -1.73, -1.73],
];
const IPS_T2_INT_5: [[f64; 11]; 8] = [
    [-2.76, -2.28, -2.21, -2.19, -2.18, -2.16, -2.16, -2.15, -2.16, -2.15, -2.15],
    [-2.57, -2.17, -2.11, -2.09, -2.08, -2.07, -2.07, -2.06, -2.06, -2.06, -2.05],
    [-2.42, -2.06, -2.02, -1.99, -1.99, -1.99, -1.98, -1.98, -1.97, -1.98, -1.97],
    [-2.28, -1.95, -1.92, -1.91, -1.90, -1.90, -1.90, -1.89, -1.89, -1.89, -1.89],
    [-2.18, -1.89, -1.87, -1.86, -1.85, -1.85, -1.85, -1.85, -1.84, -1.84, -1.84],
    [-2.11, -1.85, -1.83, -1.82, -1.82, -1.82, -1.81, -1.81, -1.81, -1.81, -1.81],
    [-1.95, -1.75, -1.74, -1.73, -1.73, -1.73, -1.73, -1.73, -1.73, -1.73, -1.73],
    [-1.84, -1.68, -1.67, -1.67, -1.67, -1.67, -1.67, -1.67, -1.67, -1.67, -1.67],
];
const IPS_T2_INT_10: [[f64; 11]; 8] = [
    [-2.38, -2.10, -2.06, -2.04, -2.04, -2.02, -2.02, -2.02, -2.02, -2.02, -2.01],
    [-2.27, -2.01, -1.98, -1.96, -1.95, -1.95, -1.95, -1.95, -1.94, -1.95, -1.94],
    [-2.17, -1.93, -1.90, -1.89, -1.88, -1.88, -1.88, -1.88, -1.88, -1.88, -1.88],
    [-2.06, -1.85, -1.83, -1.82, -1.82, -1.82, -1.81, -1.81, -1.81, -1.81, -1.81],
    [-2.00, -1.80, -1.79, -1.78, -1.78, -1.78, -1.78, -1.78, -1.78, -1.77, -1.77],
    [-1.96, -1.77, -1.76, -1.75, -1.75, -1.75, -1.75, -1.75, -1.75, -1.75, -1.75],
    [-1.85, -1.70, -1.69, -1.69, -1.69, -1.69, -1.68, -1.68, -1.68, -1.68, -1.69],
    [-1.77, -1.64, -1.64, -1.64, -1.64, -1.64, -1.64, -1.64, -1.64, -1.64, -1.64],
];
const IPS_T2_TREND_1: [[f64; 11]; 8] = [
    [-8.12, -3.42, -3.21, -3.13, -3.09, -3.05, -3.03, -3.02, -3.00, -3.00, -2.99],
    [-7.36, -3.20, -3.03, -2.97, -2.94, -2.93, -2.90, -2.88, -2.88, -2.87, -2.86],
    [-6.44, -3.03, -2.88, -2.84, -2.82, -2.79, -2.78, -2.77, -2.76, -2.75, -2.75],
    [-5.72, -2.86, -2.74, -2.71, -2.69, -2.68, -2.67, -2.65, -2.66, -2.65, -2.64],
    [-5.54, -2.75, -2.67, -2.63, -2.62, -2.61, -2.59, -2.60, -2.59, -2.58, -2.58],
    [-5.16, -2.69, -2.61, -2.58, -2.58, -2.56, -2.55, -2.55, -2.55, -2.54, -2.54],
    [-4.50, -2.53, -2.48, -2.46, -2.45, -2.45, -2.44, -2.44, -2.44, -2.44, -2.43],
    [-4.00, -2.42, -2.39, -2.38, -2.37, -2.37, -2.36, -2.36, -2.36, -2.36, -2.36],
];
const IPS_T2_TREND_5: [[f64; 11]; 8] = [
    [-4.66, -2.98, -2.87, -2.82, -2.80, -2.79, -2.77, -2.76, -2.75, -2.75, -2.75],
    [-4.38, -2.85, -2.76, -2.72, -2.70, -2.69, -2.68, -2.67, -2.67, -2.66, -2.66],
    [-4.11, -2.74, -2.66, -2.63, -2.62, -2.60, -2.60, -2.59, -2.59, -2.58, -2.58],
    [-3.88, -2.63, -2.57, -2.55, -2.53, -2.53, -2.52, -2.52, -2.52, -2.51, -2.51],
    [-3.73, -2.56, -2.52, -2.49, -2.48, -2.48, -2.48, -2.47, -2.47, -2.46, -2.46],
    [-3.62, -2.52, -2.48, -2.46, -2.45, -2.45, -2.44, -2.44, -2.44, -2.44, -2.43],
    [-3.35, -2.42, -2.38, -2.38, -2.37, -2.37, -2.36, -2.36, -2.36, -2.36, -2.36],
    [-3.13, -2.34, -2.32, -2.32, -2.31, -2.31, -2.31, -2.31, -2.31, -2.31, -2.31],
];
const IPS_T2_TREND_10: [[f64; 11]; 8] = [
    [-3.73, -2.77, -2.70, -2.67, -2.65, -2.64, -2.63, -2.62, -2.63, -2.62, -2.62],
    [-3.60, -2.68, -2.62, -2.59, -2.58, -2.57, -2.57, -2.56, -2.56, -2.55, -2.55],
    [-3.45, -2.59, -2.54, -2.52, -2.51, -2.51, -2.50, -2.50, -2.50, -2.49, -2.49],
    [-3.33, -2.52, -2.47, -2.46, -2.45, -2.45, -2.44, -2.44, -2.44, -2.44, -2.44],
    [-3.26, -2.47, -2.44, -2.42, -2.41, -2.41, -2.41, -2.40, -2.40, -2.40, -2.40],
    [-3.18, -2.44, -2.40, -2.39, -2.39, -2.38, -2.38, -2.38, -2.38, -2.38, -2.38],
    [-3.02, -2.36, -2.33, -2.33, -2.33, -2.32, -2.32, -2.32, -2.32, -2.32, -2.32],
    [-2.90, -2.30, -2.29, -2.28, -2.28, -2.28, -2.28, -2.28, -2.28, -2.28, -2.28],
];

fn ips_t3_interp(row: &[f64; 10], t_val: f64) -> f64 {
    let mut xs = Vec::with_capacity(10);
    let mut ys = Vec::with_capacity(10);
    for (i, &v) in row.iter().enumerate() {
        if v.is_finite() {
            xs.push(IPS_T3_T[i]);
            ys.push(v);
        }
    }
    interp_1d(&xs, &ys, t_val)
}

fn ips_t2_exact_cv(n: usize, t: usize, trend: bool) -> (f64, f64, f64) {
    let ni = IPS_T2_N
        .iter()
        .position(|&g| g >= n)
        .unwrap_or(IPS_T2_N.len() - 1);
    let ti = IPS_T2_T
        .iter()
        .position(|&g| g >= t)
        .unwrap_or(IPS_T2_T.len() - 1);
    if trend {
        (
            IPS_T2_TREND_1[ni][ti],
            IPS_T2_TREND_5[ni][ti],
            IPS_T2_TREND_10[ni][ti],
        )
    } else {
        (
            IPS_T2_INT_1[ni][ti],
            IPS_T2_INT_5[ni][ti],
            IPS_T2_INT_10[ni][ti],
        )
    }
}

/// MacKinnon (1994) approximate left-tail p-value for DF / PP test statistics without drift.
fn mackinnon_df_pval(stat: f64, n_obs: usize, det: DetSpec) -> f64 {
    let t = (n_obs as f64).max(15.0);
    let inv_t = 1.0 / t;
    let inv_t2 = inv_t * inv_t;
    let qs: [f64; 9] = [0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99];
    // Asymptotic + finite-sample quantiles (MacKinnon 1994 / Fuller 1976 / Hamilton Table B.6)
    let cvs: [f64; 9] = match det {
        DetSpec::NoConstant => [
            -2.5658 - 1.960 * inv_t - 10.04 * inv_t2,
            -1.9393 - 0.398 * inv_t,
            -1.6156 - 0.181 * inv_t,
            -1.05,
            -0.50,
            0.08,
            0.89,
            1.28,
            2.01,
        ],
        DetSpec::Constant => [
            -3.4336 - 5.999 * inv_t - 29.25 * inv_t2,
            -2.8621 - 2.738 * inv_t - 8.36 * inv_t2,
            -2.5671 - 1.438 * inv_t - 4.48 * inv_t2,
            -2.09,
            -1.57,
            -1.01,
            -0.44,
            -0.08,
            0.60,
        ],
        DetSpec::Trend => [
            -3.9638 - 8.353 * inv_t - 47.44 * inv_t2,
            -3.4126 - 4.039 * inv_t - 17.83 * inv_t2,
            -3.1279 - 2.418 * inv_t - 7.58 * inv_t2,
            -2.66,
            -2.18,
            -1.66,
            -1.25,
            -0.94,
            -0.31,
        ],
    };
    let z_qs: Vec<f64> = qs.iter().map(|&q| normal_inv_cdf(q)).collect();
    if stat <= cvs[0] {
        let slope = (z_qs[1] - z_qs[0]) / (cvs[1] - cvs[0]);
        return normal_cdf(z_qs[0] + slope * (stat - cvs[0])).clamp(1e-300, 1.0 - 1e-15);
    }
    if stat >= cvs[8] {
        let slope = (z_qs[8] - z_qs[7]) / (cvs[8] - cvs[7]);
        return normal_cdf(z_qs[8] + slope * (stat - cvs[8])).clamp(1e-300, 1.0 - 1e-15);
    }
    let z = interp_1d(&cvs, &z_qs, stat);
    normal_cdf(z).clamp(1e-300, 1.0 - 1e-15)
}

// ---------------------------------------------------------------------------
// xtunitroot result structs and engines
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct LlcResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: usize,
    pub sig_adj: f64,
    pub mu_adj: f64,
    pub delta: f64,
    pub se_delta: f64,
    pub var_ep: f64,
    pub sbar: f64,
    pub ttilde: f64,
    pub td: f64,
    pub p_td: f64,
    pub tds: f64,
    pub p_tds: f64,
    pub hac_lags: Option<usize>,
    pub hac_lagm: f64,
    pub adf_lags: Option<usize>,
    pub adf_lagm: f64,
}

pub fn run_llc(
    panels: &[PanelSeries],
    det: DetSpec,
    lag_spec: LagSpec,
    kernel: KernelType,
    kernel_lag_mode: KernelLagMode,
) -> Result<LlcResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtunitroot llc".to_string());
    }
    let n_t = panels[0].y.len();
    if n_t < 6 {
        return Err("insufficient time periods for xtunitroot llc".to_string());
    }

    let mut p_vec = Vec::with_capacity(n_g);
    for panel in panels {
        let p = match lag_spec {
            LagSpec::Fixed(k) => k,
            LagSpec::Aic(pmax) | LagSpec::Bic(pmax) | LagSpec::Hqic(pmax) => {
                select_adf_lag_panel(&panel.y, det, lag_spec, pmax)
            }
        };
        if p + 2 >= n_t {
            return Err("too many lags for xtunitroot llc".to_string());
        }
        p_vec.push(p);
    }

    let mut e_tilde_all = Vec::new();
    let mut v_tilde_all = Vec::new();
    let mut s_sum = 0.0;
    let mut hac_lag_sum = 0.0;

    for (i, panel) in panels.iter().enumerate() {
        let y = &panel.y;
        let p_i = p_vec[i];
        let dy_full: Vec<f64> = (1..n_t).map(|t| y[t] - y[t - 1]).collect();

        let start_t = p_i + 1;
        let n_i = n_t - start_t;
        let dy_dep: Vec<f64> = (start_t..n_t).map(|t| dy_full[t - 1]).collect();
        let y_lag: Vec<f64> = (start_t..n_t).map(|t| y[t - 1]).collect();

        let mut q_mat: Vec<Vec<f64>> = Vec::with_capacity(n_i);
        for t in start_t..n_t {
            let mut row = Vec::new();
            match det {
                DetSpec::NoConstant => {}
                DetSpec::Constant => row.push(1.0),
                DetSpec::Trend => {
                    row.push(1.0);
                    row.push((t + 1) as f64);
                }
            }
            for l in 1..=p_i {
                row.push(dy_full[t - 1 - l]);
            }
            q_mat.push(row);
        }

        let (e_hat, v_hat) = if q_mat[0].is_empty() {
            (dy_dep, y_lag)
        } else {
            (
                ols_residuals(&q_mat, &dy_dep),
                ols_residuals(&q_mat, &y_lag),
            )
        };
        let vv = dot(&v_hat, &v_hat);
        if vv <= 1e-30 {
            return Err("zero variance in panel lagged series".to_string());
        }
        let delta_i = dot(&e_hat, &v_hat) / vv;
        let rss_i: f64 = e_hat
            .iter()
            .zip(v_hat.iter())
            .map(|(&e, &v)| (e - delta_i * v).powi(2))
            .sum();
        let sigma_eps_i = (rss_i / (n_i as f64)).sqrt().max(1e-30);
        for (&e, &v) in e_hat.iter().zip(v_hat.iter()) {
            e_tilde_all.push(e / sigma_eps_i);
            v_tilde_all.push(v / sigma_eps_i);
        }

        // Step 2: long-run to short-run std ratio
        let dy_adj = match det {
            DetSpec::NoConstant => dy_full.clone(),
            DetSpec::Constant | DetSpec::Trend => demean_vec(&dy_full),
        };
        let m_i = match kernel_lag_mode {
            KernelLagMode::Llc => (3.21 * (n_t as f64).cbrt()).floor() as usize,
            KernelLagMode::Fixed(k) => k,
            KernelLagMode::Nwest => nw_auto_lag_1d(&dy_adj, kernel, true),
        };
        hac_lag_sum += m_i as f64;
        let sigma_y_i = lrv_1d(&dy_adj, kernel, m_i, (n_t - 1) as f64)
            .max(1e-30)
            .sqrt();
        s_sum += sigma_y_i / sigma_eps_i;
    }

    let adf_lagm = (p_vec.iter().sum::<usize>() as f64) / (n_g as f64);
    let hac_lagm = hac_lag_sum / (n_g as f64);
    let sbar = s_sum / (n_g as f64);
    let ttilde = (n_t as f64) - adf_lagm - 1.0;

    let vv_pool = dot(&v_tilde_all, &v_tilde_all);
    let delta = dot(&e_tilde_all, &v_tilde_all) / vv_pool;
    let rss_pool: f64 = e_tilde_all
        .iter()
        .zip(v_tilde_all.iter())
        .map(|(&e, &v)| (e - delta * v).powi(2))
        .sum();
    let var_ep = rss_pool / ((n_g as f64) * ttilde);
    let se_delta = (var_ep / vv_pool).sqrt();
    let td = delta / se_delta;
    let p_td = normal_cdf(td);

    let (mu_adj, sig_adj) = llc_moments(ttilde, det);
    // LLC (2002) Eq. (12): divide S_N by var_ep (omitted typo in Stata manual PDF p. 24)
    let tds = (td - (n_g as f64) * ttilde * (sbar / var_ep) * se_delta * mu_adj) / sig_adj;
    let p_tds = normal_cdf(tds);

    Ok(LlcResult {
        n_obs: n_g * n_t,
        n_g,
        n_t,
        sig_adj,
        mu_adj,
        delta,
        se_delta,
        var_ep,
        sbar,
        ttilde,
        td,
        p_td,
        tds,
        p_tds,
        hac_lags: match kernel_lag_mode {
            KernelLagMode::Fixed(k) => Some(k),
            _ => None,
        },
        hac_lagm,
        adf_lags: match lag_spec {
            LagSpec::Fixed(k) => Some(k),
            _ => None,
        },
        adf_lagm,
    })
}

#[derive(Debug, Clone)]
pub struct HtResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: usize,
    pub rho: f64,
    pub mean_rho: f64,
    pub var_rho: f64,
    pub z: f64,
    pub p: f64,
}

pub fn run_ht(panels: &[PanelSeries], det: DetSpec, altt: bool) -> Result<HtResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtunitroot ht".to_string());
    }
    let n_t = panels[0].y.len();
    if n_t < 4 {
        return Err("insufficient time periods for xtunitroot ht".to_string());
    }
    let m = n_t - 1;
    let mut num = 0.0;
    let mut den = 0.0;
    for panel in panels {
        let y_dep_raw = &panel.y[1..n_t];
        let y_lag_raw = &panel.y[0..m];
        let (y_dep, y_lag) = match det {
            DetSpec::NoConstant => (y_dep_raw.to_vec(), y_lag_raw.to_vec()),
            DetSpec::Constant => (demean_vec(y_dep_raw), demean_vec(y_lag_raw)),
            DetSpec::Trend => {
                let q: Vec<Vec<f64>> = (0..m).map(|t| vec![1.0, (t + 1) as f64]).collect();
                (ols_residuals(&q, y_dep_raw), ols_residuals(&q, y_lag_raw))
            }
        };
        num += dot(&y_dep, &y_lag);
        den += dot(&y_lag, &y_lag);
    }
    if den <= 1e-30 {
        return Err("zero variance in lagged series".to_string());
    }
    let rho = num / den;
    let tm = if altt { (n_t - 1) as f64 } else { n_t as f64 };
    let (mean_rho, var_rho) = match det {
        DetSpec::NoConstant => (1.0, 2.0 / (tm * (tm - 1.0))),
        DetSpec::Constant => (
            1.0 - 3.0 / (tm + 1.0),
            3.0 * (17.0 * tm * tm - 20.0 * tm + 17.0) / (5.0 * (tm - 1.0) * (tm + 1.0).powi(3)),
        ),
        DetSpec::Trend => (
            1.0 - 15.0 / (2.0 * (tm + 2.0)),
            15.0 * (193.0 * tm * tm - 728.0 * tm + 1147.0)
                / (112.0 * (tm + 2.0).powi(3) * (tm - 2.0)),
        ),
    };
    let z = (n_g as f64).sqrt() * (rho - mean_rho) / var_rho.sqrt();
    let p = normal_cdf(z);
    Ok(HtResult {
        n_obs: n_g * n_t,
        n_g,
        n_t,
        rho,
        mean_rho,
        var_rho,
        z,
        p,
    })
}

#[derive(Debug, Clone)]
pub struct BreitungResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: usize,
    pub lambda: f64,
    pub p: f64,
    pub lrobust: Option<f64>,
    pub p_lrobust: Option<f64>,
    pub lags: usize,
}

#[allow(clippy::needless_range_loop)]
pub fn run_breitung(
    panels: &[PanelSeries],
    det: DetSpec,
    lags: usize,
    robust: bool,
) -> Result<BreitungResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtunitroot breitung".to_string());
    }
    let n_t = panels[0].y.len();
    if n_t <= lags + 2 {
        return Err("insufficient time periods for xtunitroot breitung".to_string());
    }
    let s_len = n_t - lags - 1;
    if robust && s_len < n_g {
        return Err("robust option requires T - p - 1 >= N".to_string());
    }
    let denom_df = (n_t - lags - 2) as f64;

    let mut dy_all: Vec<Vec<f64>> = Vec::with_capacity(n_g);
    let mut yl_all: Vec<Vec<f64>> = Vec::with_capacity(n_g);
    let mut sig2_all: Vec<f64> = Vec::with_capacity(n_g);

    for panel in panels {
        let y = &panel.y;
        let dy_full: Vec<f64> = (1..n_t).map(|t| y[t] - y[t - 1]).collect();
        match det {
            DetSpec::NoConstant | DetSpec::Constant => {
                let start = lags + 1;
                let mut dy_i: Vec<f64> = (start..n_t).map(|t| dy_full[t - 1]).collect();
                let mut yl_i: Vec<f64> = (start..n_t)
                    .map(|t| {
                        if det == DetSpec::NoConstant {
                            y[t - 1]
                        } else {
                            y[t - 1] - y[lags]
                        }
                    })
                    .collect();
                if lags > 0 {
                    let mut q_mat = Vec::with_capacity(s_len);
                    for t in start..n_t {
                        let row: Vec<f64> = (1..=lags).map(|j| dy_full[t - 1 - j]).collect();
                        q_mat.push(row);
                    }
                    dy_i = ols_residuals(&q_mat, &dy_i);
                    yl_i = ols_residuals(&q_mat, &yl_i);
                }
                let sig2_i = dot(&dy_i, &dy_i) / denom_df;
                dy_all.push(dy_i);
                yl_all.push(yl_i);
                sig2_all.push(sig2_i.max(1e-30));
            }
            DetSpec::Trend => {
                let start = lags + 1;
                let y_reg: Vec<f64> = (start..n_t).map(|t| dy_full[t - 1]).collect();
                let mut x_reg = Vec::with_capacity(s_len);
                for t in start..n_t {
                    let mut row = vec![1.0];
                    for j in 1..=lags {
                        row.push(dy_full[t - 1 - j]);
                    }
                    x_reg.push(row);
                }
                let (beta, _, _) = solve_ols_qr(x_reg, y_reg);
                let mut du_i = Vec::with_capacity(s_len);
                let mut ul_i = Vec::with_capacity(s_len);
                for t in start..n_t {
                    let mut d_val = dy_full[t - 1];
                    let mut l_val = y[t - 1];
                    for j in 1..=lags {
                        d_val -= beta[j] * dy_full[t - 1 - j];
                        l_val -= beta[j] * y[t - 1 - j];
                    }
                    du_i.push(d_val);
                    ul_i.push(l_val);
                }
                let du_bar = du_i.iter().sum::<f64>() / (s_len as f64);
                let sig2_i: f64 = du_i.iter().map(|&d| (d - du_bar) * d).sum::<f64>() / denom_df;
                let eff = s_len.saturating_sub(1);
                let mut dv_i = Vec::with_capacity(eff);
                let mut vl_i = Vec::with_capacity(eff);
                for s in 0..eff {
                    let rem = (s_len - s - 1) as f64;
                    let future_mean = du_i[(s + 1)..s_len].iter().sum::<f64>() / rem;
                    let scale = (rem / ((s_len - s) as f64)).sqrt();
                    dv_i.push(scale * (du_i[s] - future_mean));
                    vl_i.push(ul_i[s] - ul_i[0] - (s as f64) * du_bar);
                }
                dy_all.push(dv_i);
                yl_all.push(vl_i);
                sig2_all.push(sig2_i.max(1e-30));
            }
        }
    }

    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..n_g {
        let inv_s2 = 1.0 / sig2_all[i];
        num += dot(&yl_all[i], &dy_all[i]) * inv_s2;
        den += dot(&yl_all[i], &yl_all[i]) * inv_s2;
    }
    if den <= 1e-30 {
        return Err("zero denominator in Breitung test".to_string());
    }
    let lambda = num / den.sqrt();
    let p_lambda = normal_cdf(lambda);

    let (lrobust, p_lrobust) = if robust {
        let phi = num / den;
        let t_eff = dy_all[0].len();
        let mut u: Vec<Vec<f64>> = vec![vec![0.0; t_eff]; n_g];
        for i in 0..n_g {
            for s in 0..t_eff {
                u[i][s] = dy_all[i][s] - phi * yl_all[i][s];
            }
        }
        let mut omega = vec![vec![0.0; n_g]; n_g];
        for i in 0..n_g {
            for j in i..n_g {
                let mut cov = 0.0;
                for s in 0..t_eff {
                    cov += u[i][s] * u[j][s];
                }
                let val = cov / denom_df;
                omega[i][j] = val;
                omega[j][i] = val;
            }
        }
        let mut r_num = 0.0;
        let mut r_den = 0.0;
        for s in 0..t_eff {
            for i in 0..n_g {
                r_num += dy_all[i][s] * yl_all[i][s];
                for j in 0..n_g {
                    r_den += yl_all[i][s] * omega[i][j] * yl_all[j][s];
                }
            }
        }
        let lr = r_num / r_den.max(1e-30).sqrt();
        (Some(lr), Some(normal_cdf(lr)))
    } else {
        (None, None)
    };

    Ok(BreitungResult {
        n_obs: n_g * n_t,
        n_g,
        n_t,
        lambda,
        p: p_lambda,
        lrobust,
        p_lrobust,
        lags,
    })
}

#[derive(Debug, Clone)]
pub struct IpsResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: f64,
    pub tbar: Option<f64>,
    pub cv_1: Option<f64>,
    pub cv_5: Option<f64>,
    pub cv_10: Option<f64>,
    pub zt: Option<f64>,
    pub ttildebar: Option<f64>,
    pub zttildebar: Option<f64>,
    pub p_zttildebar: Option<f64>,
    pub wtbar: Option<f64>,
    pub p_wtbar: Option<f64>,
    pub lags: Option<usize>,
    pub lagm: Option<f64>,
}

pub fn run_ips(
    panels: &[PanelSeries],
    det: DetSpec,
    lag_spec: Option<LagSpec>,
) -> Result<IpsResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtunitroot ips".to_string());
    }
    match lag_spec {
        Some(LagSpec::Fixed(k)) if k > 8 => {
            return Err("lags() may not exceed 8 for xtunitroot ips".to_string());
        }
        Some(LagSpec::Aic(pmax) | LagSpec::Bic(pmax) | LagSpec::Hqic(pmax)) if pmax > 8 => {
            return Err("maximum lags may not exceed 8 for xtunitroot ips".to_string());
        }
        _ => {}
    }
    let trend = det == DetSpec::Trend;
    let total_obs: usize = panels.iter().map(|p| p.y.len()).sum();
    let avg_t = (total_obs as f64) / (n_g as f64);
    let balanced = panels.iter().all(|p| p.y.len() == panels[0].y.len());

    if let Some(ls) = lag_spec {
        let mut t_sum = 0.0;
        let mut e_sum = 0.0;
        let mut v_sum = 0.0;
        let mut p_sum = 0usize;
        for panel in panels {
            let y = &panel.y;
            let t_i = y.len();
            let p_i = match ls {
                LagSpec::Fixed(k) => k,
                LagSpec::Aic(pmax) | LagSpec::Bic(pmax) | LagSpec::Hqic(pmax) => {
                    select_adf_lag_panel(y, det, ls, pmax)
                }
            };
            p_sum += p_i;
            if t_i <= p_i + if trend { 4 } else { 3 } {
                return Err("insufficient time periods in panel for xtunitroot ips".to_string());
            }
            let dy_full: Vec<f64> = (1..t_i).map(|t| y[t] - y[t - 1]).collect();
            let start = p_i + 1;
            let n_i = t_i - start;
            let y_dep: Vec<f64> = (start..t_i).map(|t| dy_full[t - 1]).collect();
            let mut x_mat = Vec::with_capacity(n_i);
            for t in start..t_i {
                let mut row = vec![y[t - 1], 1.0];
                if trend {
                    row.push((t + 1) as f64);
                }
                for l in 1..=p_i {
                    row.push(dy_full[t - 1 - l]);
                }
                x_mat.push(row);
            }
            let ncol = x_mat[0].len();
            let (beta, r_mat, rank) = solve_ols_qr(x_mat.clone(), y_dep.clone());
            let mut rss = 0.0;
            for r in 0..n_i {
                let mut yhat = 0.0;
                for c in 0..ncol {
                    yhat += x_mat[r][c] * beta[c];
                }
                rss += (y_dep[r] - yhat).powi(2);
            }
            let s2 = rss / ((n_i - rank) as f64);
            let xtx_inv = compute_xtx_inv_pub(&r_mat, ncol);
            let se0 = (s2 * xtx_inv[0][0]).max(1e-30).sqrt();
            t_sum += beta[0] / se0;

            let p_idx = p_i;
            let tf = t_i as f64;
            let (ei, vi) = if trend {
                (
                    ips_t3_interp(&IPS_T3_TREND_MU[p_idx], tf),
                    ips_t3_interp(&IPS_T3_TREND_VA[p_idx], tf),
                )
            } else {
                (
                    ips_t3_interp(&IPS_T3_CONST_MU[p_idx], tf),
                    ips_t3_interp(&IPS_T3_CONST_VA[p_idx], tf),
                )
            };
            e_sum += ei;
            v_sum += vi;
        }
        let tbar = t_sum / (n_g as f64);
        let e_mean = e_sum / (n_g as f64);
        let v_mean = v_sum / (n_g as f64);
        let wtbar = (n_g as f64).sqrt() * (tbar - e_mean) / v_mean.sqrt();
        let p_wtbar = normal_cdf(wtbar);
        let lagm = (p_sum as f64) / (n_g as f64);
        return Ok(IpsResult {
            n_obs: total_obs,
            n_g,
            n_t: avg_t,
            tbar: Some(tbar),
            cv_1: None,
            cv_5: None,
            cv_10: None,
            zt: None,
            ttildebar: None,
            zttildebar: None,
            p_zttildebar: None,
            wtbar: Some(wtbar),
            p_wtbar: Some(p_wtbar),
            lags: match ls {
                LagSpec::Fixed(k) => Some(k),
                _ => None,
            },
            lagm: Some(lagm),
        });
    }

    // No lags() specified: t-bar, t-tilde-bar, Z-t-tilde-bar, Z-t-bar, fixed-N CVs
    let k_det = if trend { 2 } else { 1 };
    let mut t_sum = 0.0;
    let mut tt_sum = 0.0;
    let mut e_l_sum = 0.0;
    let mut v_l_sum = 0.0;
    let mut e_r_sum = 0.0;
    let mut v_r_sum = 0.0;

    for panel in panels {
        let y = &panel.y;
        let t_i = y.len();
        if t_i <= k_det + 2 {
            return Err("insufficient time periods in panel for xtunitroot ips".to_string());
        }
        let m_i = t_i - 1;
        let dy: Vec<f64> = (1..t_i).map(|t| y[t] - y[t - 1]).collect();
        let yl: Vec<f64> = y[0..m_i].to_vec();
        let (dy_m, yl_m) = if trend {
            let q: Vec<Vec<f64>> = (0..m_i).map(|t| vec![1.0, (t + 1) as f64]).collect();
            (ols_residuals(&q, &dy), ols_residuals(&q, &yl))
        } else {
            (demean_vec(&dy), demean_vec(&yl))
        };
        let yy = dot(&yl_m, &yl_m);
        let xy = dot(&dy_m, &yl_m);
        let phi_i = xy / yy.max(1e-30);
        let rss_i: f64 = dy_m
            .iter()
            .zip(yl_m.iter())
            .map(|(&d, &l)| (d - phi_i * l).powi(2))
            .sum();
        let sig_hat_i = (rss_i / ((m_i - k_det - 1) as f64)).max(1e-30).sqrt();
        // IPS (2003): sigma_tilde_i divisor is T_i - 2 (const) / T_i - 3 (trend)
        let sig_tilde_i = (dot(&dy_m, &dy_m) / ((m_i - k_det) as f64))
            .max(1e-30)
            .sqrt();
        let sqrt_yy = yy.max(1e-30).sqrt();
        t_sum += xy / (sig_hat_i * sqrt_yy);
        tt_sum += xy / (sig_tilde_i * sqrt_yy);

        let tf = t_i as f64;
        if trend {
            e_l_sum += interp_1d(&IPS_T1_TREND_GRID, &IPS_T1_TREND_L_MU, tf);
            v_l_sum += interp_1d(&IPS_T1_TREND_GRID, &IPS_T1_TREND_L_VA, tf);
            e_r_sum += ips_t3_interp(&IPS_T3_TREND_MU[0], tf);
            v_r_sum += ips_t3_interp(&IPS_T3_TREND_VA[0], tf);
        } else {
            e_l_sum += interp_1d(&IPS_T1_GRID, &IPS_T1_CONST_L_MU, tf);
            v_l_sum += interp_1d(&IPS_T1_GRID, &IPS_T1_CONST_L_VA, tf);
            e_r_sum += interp_1d(&IPS_T1_GRID, &IPS_T1_CONST_R_MU, tf);
            v_r_sum += interp_1d(&IPS_T1_GRID, &IPS_T1_CONST_R_VA, tf);
        }
    }

    let nf = n_g as f64;
    let tbar = t_sum / nf;
    let ttildebar = tt_sum / nf;
    let zttildebar = nf.sqrt() * (ttildebar - e_l_sum / nf) / (v_l_sum / nf).sqrt();
    let p_zttildebar = normal_cdf(zttildebar);
    let zt = nf.sqrt() * (tbar - e_r_sum / nf) / (v_r_sum / nf).sqrt();

    let (cv_1, cv_5, cv_10) = if balanced {
        let (c1, c5, c10) = ips_t2_exact_cv(n_g, panels[0].y.len(), trend);
        (Some(c1), Some(c5), Some(c10))
    } else {
        (None, None, None)
    };

    Ok(IpsResult {
        n_obs: total_obs,
        n_g,
        n_t: avg_t,
        tbar: Some(tbar),
        cv_1,
        cv_5,
        cv_10,
        zt: Some(zt),
        ttildebar: Some(ttildebar),
        zttildebar: Some(zttildebar),
        p_zttildebar: Some(p_zttildebar),
        wtbar: None,
        p_wtbar: None,
        lags: None,
        lagm: None,
    })
}

#[derive(Debug, Clone)]
pub struct FisherResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: f64,
    pub p_stat: f64,
    pub df_p: usize,
    pub p_p: f64,
    pub z_stat: f64,
    pub p_z: f64,
    pub l_stat: f64,
    pub df_l: usize,
    pub p_l: f64,
    pub pm_stat: f64,
    pub p_pm: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_fisher(
    panels: &[PanelSeries],
    use_pperron: bool,
    det: DetSpec,
    drift: bool,
    lags: usize,
    delta: f64,
) -> Result<FisherResult, String> {
    let mut pvals = Vec::with_capacity(panels.len());
    let mut total_obs = 0usize;
    let mut n_valid = 0usize;
    let step = if delta.is_finite() && delta > 0.0 { delta } else { 1.0 };

    for panel in panels {
        let obs_count = panel.y.len();
        if obs_count == 0 || panel.times.len() != obs_count {
            continue;
        }
        // Align panel series onto a delta-spaced calendar grid with NaN at missing periods
        // so differences and lags never bridge across interior gaps.
        let t0 = panel.times[0];
        let t_last = panel.times[obs_count - 1];
        let span = ((t_last - t0) / step).round();
        if !span.is_finite() || span < 0.0 || span > 200_000.0 {
            return Err("invalid time span for xtunitroot fisher".to_string());
        }
        let g_len = span as usize + 1;
        let mut grid = vec![f64::NAN; g_len];
        for (&tv, &yv) in panel.times.iter().zip(panel.y.iter()) {
            let idx = ((tv - t0) / step).round() as isize;
            if idx >= 0 && (idx as usize) < g_len {
                grid[idx as usize] = yv;
            }
        }

        if !use_pperron {
            if g_len <= lags + 1 {
                continue;
            }
            let dy: Vec<f64> = (1..g_len).map(|t| grid[t] - grid[t - 1]).collect();
            let start = lags + 1;
            let mut x_mat = Vec::new();
            let mut y_vec = Vec::new();
            for t in start..g_len {
                let y_lag = grid[t - 1];
                let dy_cur = dy[t - 1];
                if !y_lag.is_finite() || !dy_cur.is_finite() {
                    continue;
                }
                let mut ok = true;
                let mut row = Vec::with_capacity(1 + lags + 2);
                row.push(y_lag);
                for l in 1..=lags {
                    let dl = dy[t - 1 - l];
                    if !dl.is_finite() {
                        ok = false;
                        break;
                    }
                    row.push(dl);
                }
                if !ok {
                    continue;
                }
                if det == DetSpec::Trend {
                    row.push((t + 1) as f64);
                }
                if det != DetSpec::NoConstant {
                    row.push(1.0);
                }
                x_mat.push(row);
                y_vec.push(dy_cur);
            }
            if x_mat.is_empty() {
                continue;
            }
            let n = x_mat.len();
            let ncol = x_mat[0].len();
            if n <= ncol + 1 {
                continue;
            }
            let (beta, r_mat, rank) = solve_ols_qr(x_mat.clone(), y_vec.clone());
            let mut rss = 0.0;
            for i in 0..n {
                let mut yhat = 0.0;
                for j in 0..ncol {
                    yhat += x_mat[i][j] * beta[j];
                }
                rss += (y_vec[i] - yhat).powi(2);
            }
            let df = (n - rank) as f64;
            let s2 = rss / df;
            let xtx_inv = compute_xtx_inv_pub(&r_mat, ncol);
            let se0 = (s2 * xtx_inv[0][0]).max(1e-30).sqrt();
            let tstat = beta[0] / se0;
            let pi = if drift {
                t_cdf(tstat, df)
            } else {
                mackinnon_df_pval(tstat, n, det)
            };
            pvals.push(pi.clamp(1e-300, 1.0 - 1e-15));
            total_obs += obs_count;
            n_valid += 1;
        } else {
            if g_len <= 2 {
                continue;
            }
            let mut x_mat = Vec::new();
            let mut y_vec = Vec::new();
            let mut t_idxs = Vec::new();
            for t in 1..g_len {
                let y_cur = grid[t];
                let y_lag = grid[t - 1];
                if !y_cur.is_finite() || !y_lag.is_finite() {
                    continue;
                }
                let mut row = vec![y_lag];
                if det == DetSpec::Trend {
                    row.push(t as f64);
                }
                if det != DetSpec::NoConstant {
                    row.push(1.0);
                }
                x_mat.push(row);
                y_vec.push(y_cur);
                t_idxs.push(t);
            }
            if x_mat.is_empty() {
                continue;
            }
            let n = x_mat.len();
            let ncol = x_mat[0].len();
            if n <= ncol + 1 {
                continue;
            }
            let (beta, r_mat, rank) = solve_ols_qr(x_mat.clone(), y_vec.clone());
            let mut e_grid: Vec<Option<f64>> = vec![None; g_len];
            let mut rss = 0.0;
            for i in 0..n {
                let mut yhat = 0.0;
                for j in 0..ncol {
                    yhat += x_mat[i][j] * beta[j];
                }
                let ui = y_vec[i] - yhat;
                e_grid[t_idxs[i]] = Some(ui);
                rss += ui * ui;
            }
            let s2 = rss / ((n - rank) as f64);
            let xtx_inv = compute_xtx_inv_pub(&r_mat, ncol);
            let se_rho = (s2 * xtx_inv[0][0]).max(1e-30).sqrt();
            let t_rho = (beta[0] - 1.0) / se_rho;
            let nf = n as f64;
            let s0 = rss / nf;
            // Gap-aware Bartlett long-run variance over calendar-aligned residuals
            let mut lam2 = s0;
            let m = lags.min(g_len.saturating_sub(1));
            for l in 1..=m {
                let w = 1.0 - (l as f64) / ((lags as f64) + 1.0);
                let mut cov = 0.0;
                for t in l..g_len {
                    if let (Some(a), Some(b)) = (e_grid[t], e_grid[t - l]) {
                        cov += a * b;
                    }
                }
                lam2 += 2.0 * w * (cov / nf);
            }
            let lam2 = lam2.max(1e-30);
            let zt = (s0 / lam2).sqrt() * t_rho
                - 0.5 * (lam2 - s0) * (nf * se_rho) / (lam2.sqrt() * s2.sqrt());
            let pi = mackinnon_df_pval(zt, n, det);
            pvals.push(pi.clamp(1e-300, 1.0 - 1e-15));
            total_obs += obs_count;
            n_valid += 1;
        }
    }

    if n_valid == 0 {
        return Err("insufficient observations for xtunitroot fisher".to_string());
    }
    let nf = n_valid as f64;
    let sum_ln_p: f64 = pvals.iter().map(|&p| p.ln()).sum();
    let p_stat = -2.0 * sum_ln_p;
    let df_p = 2 * n_valid;
    let p_p = chi2_sf(p_stat, df_p as f64);

    let z_stat: f64 = pvals.iter().map(|&p| normal_inv_cdf(p)).sum::<f64>() / nf.sqrt();
    let p_z = normal_cdf(z_stat);

    let l_raw: f64 = pvals.iter().map(|&p| (p / (1.0 - p)).ln()).sum();
    let df_l = 5 * n_valid + 4;
    let k = 3.0 * (df_l as f64) / (PI * PI * nf * ((5 * n_valid + 2) as f64));
    let l_stat = k.sqrt() * l_raw;
    let p_l = t_cdf(l_stat, df_l as f64);

    let pm_stat = -(sum_ln_p + nf) / nf.sqrt();
    let p_pm = 1.0 - normal_cdf(pm_stat);

    Ok(FisherResult {
        n_obs: total_obs,
        n_g: n_valid,
        n_t: (total_obs as f64) / nf,
        p_stat,
        df_p,
        p_p,
        z_stat,
        p_z,
        l_stat,
        df_l,
        p_l,
        pm_stat,
        p_pm,
    })
}

#[derive(Debug, Clone)]
pub struct HadriResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: usize,
    pub mu: f64,
    pub var: f64,
    pub z: f64,
    pub p: f64,
    pub lags: Option<usize>,
}

pub fn run_hadri(
    panels: &[PanelSeries],
    trend: bool,
    robust: bool,
    kernel: Option<(KernelType, usize)>,
) -> Result<HadriResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtunitroot hadri".to_string());
    }
    let n_t = panels[0].y.len();
    if n_t < 4 {
        return Err("insufficient time periods for xtunitroot hadri".to_string());
    }
    let t_prime = if trend {
        (n_t - 2) as f64
    } else {
        (n_t - 1) as f64
    };
    let (mu, var): (f64, f64) = if trend {
        (1.0 / 15.0, 11.0 / 6300.0)
    } else {
        (1.0 / 6.0, 1.0 / 45.0)
    };

    let tf = n_t as f64;
    let mut eta_sum = 0.0;
    let mut s2_sum = 0.0;
    let mut het_sum = 0.0;

    for panel in panels {
        let e = if trend {
            let q: Vec<Vec<f64>> = (0..n_t).map(|t| vec![1.0, (t + 1) as f64]).collect();
            ols_residuals(&q, &panel.y)
        } else {
            demean_vec(&panel.y)
        };
        let mut s_acc = 0.0;
        let mut s2_acc = 0.0;
        let mut ei2 = 0.0;
        for &val in &e {
            s_acc += val;
            s2_acc += s_acc * s_acc;
            ei2 += val * val;
        }
        let eta_i = s2_acc / (tf * tf);
        eta_sum += eta_i;
        let s2_i = if let Some((kern, m)) = kernel {
            lrv_1d(&e, kern, m, tf).max(1e-30)
        } else {
            (ei2 / t_prime).max(1e-30)
        };
        s2_sum += s2_i;
        het_sum += eta_i / s2_i;
    }

    let nf = n_g as f64;
    let lm = if robust {
        het_sum / nf
    } else {
        (eta_sum / nf) / (s2_sum / nf).max(1e-30)
    };
    let z = nf.sqrt() * (lm - mu) / var.sqrt();
    let p = 1.0 - normal_cdf(z);

    Ok(HadriResult {
        n_obs: n_g * n_t,
        n_g,
        n_t,
        mu,
        var,
        z,
        p,
        lags: kernel.map(|(_, m)| m),
    })
}

// ---------------------------------------------------------------------------
// Published statistical tables: Pedroni (1999 Table 2 / 2004) & Westerlund (2005)
// ---------------------------------------------------------------------------

// Order: [p_vr, p_mpp, p_pp, p_adf, g_mpp, g_pp, g_adf] for k = 1..=7
const PED_CONST_MU: [[f64; 7]; 7] = [
    [8.62, -6.02, -1.73, -1.73, -9.05, -2.03, -2.03],
    [11.754, -9.495, -2.177, -2.177, -12.938, -2.453, -2.453],
    [15.197, -13.256, -2.576, -2.576, -16.888, -2.827, -2.827],
    [18.910, -17.163, -2.930, -2.930, -20.841, -3.157, -3.157],
    [22.715, -21.013, -3.241, -3.241, -24.775, -3.452, -3.452],
    [26.603, -24.944, -3.531, -3.531, -28.720, -3.726, -3.726],
    [30.457, -28.795, -3.795, -3.795, -32.538, -3.976, -3.976],
];
const PED_CONST_VA: [[f64; 7]; 7] = [
    [60.75, 31.27, 0.93, 0.93, 35.98, 0.66, 0.66],
    [104.546, 57.610, 0.964, 0.964, 51.490, 0.618, 0.618],
    [151.094, 81.772, 0.923, 0.923, 67.123, 0.585, 0.585],
    [190.661, 99.331, 0.843, 0.843, 81.835, 0.560, 0.560],
    [231.864, 119.546, 0.800, 0.800, 98.278, 0.553, 0.553],
    [270.451, 134.341, 0.750, 0.750, 113.131, 0.542, 0.542],
    [293.431, 144.615, 0.685, 0.685, 126.059, 0.525, 0.525],
];
const PED_TREND_MU: [[f64; 7]; 7] = [
    [17.86, -10.54, -2.29, -2.29, -13.65, -2.53, -2.53],
    [21.162, -14.011, -2.648, -2.648, -17.359, -2.872, -2.872],
    [24.556, -17.600, -2.967, -2.967, -21.116, -3.179, -3.179],
    [28.046, -21.287, -3.262, -3.262, -24.930, -3.464, -3.464],
    [31.738, -25.130, -3.545, -3.545, -28.849, -3.737, -3.737],
    [35.537, -28.981, -3.806, -3.806, -32.716, -3.986, -3.986],
    [39.231, -32.756, -4.047, -4.047, -36.494, -4.217, -4.217],
];
const PED_TREND_VA: [[f64; 7]; 7] = [
    [101.68, 39.52, 0.66, 0.66, 50.91, 0.56, 0.56],
    [160.249, 64.219, 0.690, 0.690, 66.387, 0.555, 0.555],
    [198.167, 83.815, 0.686, 0.686, 81.832, 0.548, 0.548],
    [239.425, 103.905, 0.688, 0.688, 97.362, 0.543, 0.543],
    [276.997, 124.613, 0.686, 0.686, 113.145, 0.538, 0.538],
    [310.982, 138.227, 0.654, 0.654, 127.989, 0.530, 0.530],
    [348.217, 154.378, 0.638, 0.638, 140.756, 0.518, 0.518],
];
const PED_NONE_MU: [[f64; 7]; 7] = [
    [3.71, -3.20, -1.16, -1.16, -6.10, -1.52, -1.52],
    [6.982, -6.388, -1.662, -1.662, -9.889, -1.992, -1.992],
    [10.402, -10.191, -2.156, -2.156, -13.865, -2.440, -2.440],
    [14.254, -14.136, -2.571, -2.571, -17.834, -2.819, -2.819],
    [18.198, -18.042, -2.926, -2.926, -21.805, -3.151, -3.151],
    [22.169, -21.985, -3.244, -3.244, -25.750, -3.450, -3.450],
    [26.120, -25.889, -3.533, -3.533, -29.627, -3.723, -3.723],
];
const PED_NONE_VA: [[f64; 7]; 7] = [
    [35.0, 29.0, 1.55, 1.55, 25.0, 0.68, 0.68],
    [81.145, 64.288, 1.559, 1.559, 41.943, 0.649, 0.649],
    [140.804, 89.962, 1.286, 1.286, 57.801, 0.600, 0.600],
    [182.450, 103.176, 1.028, 1.028, 72.097, 0.567, 0.567],
    [217.784, 120.787, 0.928, 0.928, 88.611, 0.559, 0.559],
    [256.530, 132.499, 0.820, 0.820, 103.371, 0.544, 0.544],
    [277.429, 143.561, 0.750, 0.750, 117.059, 0.530, 0.530],
];

// Westerlund (2005) simulated Table 1 moments (mean, var) for k = 1..=7
const WEST_CONST_G: [(f64, f64); 7] = [
    (0.030876, 0.00051655),
    (0.019350, 0.00027197),
    (0.012888, 0.00013629),
    (0.008813, 0.00006338),
    (0.006415, 0.00003114),
    (0.004801, 0.00001479),
    (0.003782, 0.00000896),
];
const WEST_CONST_P: [(f64, f64); 7] = [
    (0.044390, 0.00155544),
    (0.028789, 0.00129737),
    (0.019233, 0.00093099),
    (0.012752, 0.00038008),
    (0.008910, 0.00024734),
    (0.006351, 0.00007577),
    (0.004934, 0.00005480),
];
const WEST_TREND_G: [(f64, f64); 7] = [
    (0.008480, 0.00002138),
    (0.006571, 0.00001483),
    (0.005155, 0.00001001),
    (0.004113, 0.00000678),
    (0.003361, 0.00000446),
    (0.002741, 0.00000298),
    (0.002275, 0.00000197),
];
const WEST_TREND_P: [(f64, f64); 7] = [
    (0.010431, 0.00004808),
    (0.008119, 0.00003703),
    (0.006379, 0.00002432),
    (0.005085, 0.00002057),
    (0.004108, 0.00001106),
    (0.003337, 0.00001076),
    (0.002723, 0.00000669),
];

// ---------------------------------------------------------------------------
// xtcointtest result structs and engines
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct KaoResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: f64,
    pub hac_lagm: f64,
    pub adf_lags: usize,
    /// `[mdf, df, adf, umdf, udf]`
    pub stats: [f64; 5],
    pub pvals: [f64; 5],
}

pub fn run_kao(
    panels: &[PanelSeries],
    lag_spec: LagSpec,
    kernel: KernelType,
    kernel_lag_mode: KernelLagMode,
) -> Result<KaoResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtcointtest kao".to_string());
    }
    let k_reg = panels[0].xs.len();
    if k_reg == 0 {
        return Err("xtcointtest kao requires at least one covariate".to_string());
    }

    // Step 1: pooled fixed-effects regression on t = 1..T_i (dropping t = 0 where D.y/D.x are missing)
    let mut x_fe_pool = Vec::new();
    let mut y_fe_pool = Vec::new();
    let mut panel_y_means = Vec::with_capacity(n_g);
    let mut panel_x_means = Vec::with_capacity(n_g);
    let mut total_obs = 0usize;

    for panel in panels {
        let t_i = panel.y.len();
        if t_i < 5 {
            return Err("insufficient time periods for xtcointtest kao".to_string());
        }
        total_obs += t_i;
        let n_fe = (t_i - 1) as f64;
        let ym = panel.y[1..t_i].iter().sum::<f64>() / n_fe;
        let xm: Vec<f64> = (0..k_reg)
            .map(|k| panel.xs[k][1..t_i].iter().sum::<f64>() / n_fe)
            .collect();
        for t in 1..t_i {
            y_fe_pool.push(panel.y[t] - ym);
            let row: Vec<f64> = (0..k_reg).map(|k| panel.xs[k][t] - xm[k]).collect();
            x_fe_pool.push(row);
        }
        panel_y_means.push(ym);
        panel_x_means.push(xm);
    }
    let (beta_fe, _, _) = solve_ols_qr(x_fe_pool, y_fe_pool);

    let mut e_panels: Vec<Vec<f64>> = Vec::with_capacity(n_g);
    for (i, panel) in panels.iter().enumerate() {
        let mut alpha_i = panel_y_means[i];
        for k in 0..k_reg {
            alpha_i -= beta_fe[k] * panel_x_means[i][k];
        }
        let t_i = panel.y.len();
        let mut ei = Vec::with_capacity(t_i);
        for t in 0..t_i {
            let mut val = panel.y[t] - alpha_i;
            for k in 0..k_reg {
                val -= beta_fe[k] * panel.xs[k][t];
            }
            ei.push(val);
        }
        e_panels.push(ei);
    }

    // Step 2: pooled DF regression on t = 2..T_i (148 periods for T = 150)
    let mut num_df = 0.0;
    let mut den_df = 0.0;
    let mut m_df = 0usize;
    for ei in &e_panels {
        for t in 2..ei.len() {
            num_df += ei[t] * ei[t - 1];
            den_df += ei[t - 1] * ei[t - 1];
            m_df += 1;
        }
    }
    if den_df <= 1e-30 || m_df == 0 {
        return Err("degenerate residuals in xtcointtest kao".to_string());
    }
    let rho = num_df / den_df;
    let mut rss_df = 0.0;
    for ei in &e_panels {
        for t in 2..ei.len() {
            let v = ei[t] - rho * ei[t - 1];
            rss_df += v * v;
        }
    }
    let s2_v = rss_df / (m_df as f64);
    let t_rho = (rho - 1.0) / (s2_v / den_df).sqrt();
    let nf = n_g as f64;
    let t_avg = (m_df as f64) / nf;

    let umdf = (nf.sqrt() * t_avg * (rho - 1.0) + 3.0 * nf.sqrt()) / (10.2_f64).sqrt();
    let udf = (1.25_f64).sqrt() * t_rho + (1.875 * nf).sqrt();

    // Step 3: multivariate LRV on W_i = (dy_i, dx_i) over t = 1..T_i, demeaned per panel
    let d = k_reg + 1;
    let mut sig_acc = vec![vec![0.0; d]; d];
    let mut omg_acc = vec![vec![0.0; d]; d];
    let mut lag_sum = 0.0;

    for panel in panels {
        let t_i = panel.y.len();
        let mut w_raw = Vec::with_capacity(t_i - 1);
        for t in 1..t_i {
            let mut row = Vec::with_capacity(d);
            row.push(panel.y[t] - panel.y[t - 1]);
            for k in 0..k_reg {
                row.push(panel.xs[k][t] - panel.xs[k][t - 1]);
            }
            w_raw.push(row);
        }
        let w_dm = demean_matrix_cols(&w_raw);
        let m_i = match kernel_lag_mode {
            KernelLagMode::Fixed(k) => k,
            KernelLagMode::Nwest | KernelLagMode::Llc => nw_auto_lag_trace(&w_dm, kernel),
        };
        lag_sum += m_i as f64;
        let (sig_i, omg_i) = matrix_lrv(&w_dm, kernel, m_i);
        for r in 0..d {
            for c in 0..d {
                sig_acc[r][c] += sig_i[r][c];
                omg_acc[r][c] += omg_i[r][c];
            }
        }
    }
    for r in 0..d {
        for c in 0..d {
            sig_acc[r][c] /= nf;
            omg_acc[r][c] /= nf;
        }
    }
    let sig_v2 = schur_scalar(&sig_acc)?.max(1e-30);
    let omg_v2 = schur_scalar(&omg_acc)?.max(1e-30);
    let r = (sig_v2 / omg_v2).sqrt();
    let r2 = r * r;

    let mdf = (nf.sqrt() * t_avg * (rho - 1.0) + 3.0 * nf.sqrt() * r2)
        / (3.0 + 7.2 * r2 * r2).sqrt();
    let df_stat = (t_rho + (6.0 * nf).sqrt() * r / 2.0) / (1.0 / (2.0 * r2) + 0.3 * r2).sqrt();

    // Step 4: ADF regression (common lag p, panel-specific lag coefficients via FWL)
    let compute_kao_adf = |p: usize, t_start_override: Option<usize>| -> Result<(f64, f64, usize), String> {
        let mut et_all = Vec::new();
        let mut el_all = Vec::new();
        for ei in &e_panels {
            let t_i = ei.len();
            let start = t_start_override.unwrap_or(p + 1);
            if t_i <= start {
                return Err("too many augmented lags for xtcointtest kao".to_string());
            }
            let de: Vec<f64> = (1..t_i).map(|t| ei[t] - ei[t - 1]).collect();
            let et: Vec<f64> = (start..t_i).map(|t| ei[t]).collect();
            let el: Vec<f64> = (start..t_i).map(|t| ei[t - 1]).collect();
            if p == 0 {
                et_all.extend(et);
                el_all.extend(el);
            } else {
                let mut z_mat = Vec::with_capacity(t_i - start);
                for t in start..t_i {
                    let row: Vec<f64> = (1..=p).map(|l| de[t - 1 - l]).collect();
                    z_mat.push(row);
                }
                et_all.extend(ols_residuals(&z_mat, &et));
                el_all.extend(ols_residuals(&z_mat, &el));
            }
        }
        let m_a = et_all.len();
        let el_sq = dot(&el_all, &el_all);
        if el_sq <= 1e-30 || m_a == 0 {
            return Err("degenerate ADF regression in xtcointtest kao".to_string());
        }
        let rho_a = dot(&et_all, &el_all) / el_sq;
        let rss_a: f64 = et_all
            .iter()
            .zip(el_all.iter())
            .map(|(&et, &el)| (et - rho_a * el).powi(2))
            .sum();
        let s2_a = rss_a / (m_a as f64);
        let t_adf = (rho_a - 1.0) / (s2_a / el_sq).sqrt();
        Ok((t_adf, rss_a, m_a))
    };

    let adf_lags = match lag_spec {
        LagSpec::Fixed(p) => p,
        LagSpec::Aic(pmax) | LagSpec::Bic(pmax) | LagSpec::Hqic(pmax) => {
            let mut best_p = 1usize;
            let mut best_ic = f64::INFINITY;
            for p in 1..=pmax {
                let Ok((_, rss_a, m_a)) = compute_kao_adf(p, Some(pmax + 1)) else {
                    continue;
                };
                let ic = info_criterion(lag_spec, rss_a, m_a, 1 + n_g * p);
                if ic < best_ic {
                    best_ic = ic;
                    best_p = p;
                }
            }
            best_p
        }
    };
    let (t_adf, _, _) = compute_kao_adf(adf_lags, None)?;
    let adf_stat = (t_adf + (6.0 * nf).sqrt() * r / 2.0) / (1.0 / (2.0 * r2) + 0.3 * r2).sqrt();

    let stats = [mdf, df_stat, adf_stat, umdf, udf];
    let pvals = stats.map(normal_cdf);

    Ok(KaoResult {
        n_obs: total_obs,
        n_g,
        n_t: t_avg,
        hac_lagm: lag_sum / nf,
        adf_lags,
        stats,
        pvals,
    })
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct PedroniResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: f64,
    pub hac_lagm: f64,
    pub adf_lags: f64,
    pub same_ar: bool,
    /// When `!same_ar`: `[mpp, pp, adf]`; when `same_ar`: `[mvr, mpp, pp, adf]`.
    pub stats: Vec<f64>,
    pub pvals: Vec<f64>,
}

pub fn run_pedroni(
    panels: &[PanelSeries],
    det: DetSpec,
    same_ar: bool,
    lag_spec: LagSpec,
    kernel: KernelType,
    kernel_lag_mode: KernelLagMode,
) -> Result<PedroniResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtcointtest pedroni".to_string());
    }
    let k_reg = panels[0].xs.len();
    if k_reg == 0 || k_reg > 7 {
        return Err("xtcointtest pedroni requires 1 to 7 covariates".to_string());
    }

    let nf = n_g as f64;
    let mut total_obs = 0usize;
    let mut tdf_sum = 0usize;
    let mut hac_lag_sum = 0.0;
    let mut adf_lag_sum = 0.0;

    let mut g_mpp_sum = 0.0;
    let mut g_pp_sum = 0.0;
    let mut g_adf_sum = 0.0;

    let mut p_e2_sum = 0.0;
    let mut p_num_pp_sum = 0.0;
    let mut p_sig_tilde_sum = 0.0;
    let mut p_sstar_tilde_sum = 0.0;
    let mut p_num_adf_sum = 0.0;
    let mut p_den_adf_sum = 0.0;

    for panel in panels {
        let t_i = panel.y.len();
        if t_i < 6 {
            return Err("insufficient time periods for xtcointtest pedroni".to_string());
        }
        total_obs += t_i;
        let t_df = t_i - 1;
        tdf_sum += t_df;

        // Cointegrating regression on all T_i observations
        let mut x_mat = Vec::with_capacity(t_i);
        for t in 0..t_i {
            let mut row = Vec::with_capacity(k_reg + 2);
            match det {
                DetSpec::NoConstant => {}
                DetSpec::Constant => row.push(1.0),
                DetSpec::Trend => {
                    row.push(1.0);
                    row.push((t + 1) as f64);
                }
            }
            for k in 0..k_reg {
                row.push(panel.xs[k][t]);
            }
            x_mat.push(row);
        }
        let e_i = ols_residuals(&x_mat, &panel.y);

        // HAC lag count m_i (Newey-West plug-in = floor(4*(T_df/100)^(2/9)) = 4 for T_df=149)
        let m_i = match kernel_lag_mode {
            KernelLagMode::Fixed(k) => k,
            KernelLagMode::Nwest | KernelLagMode::Llc => {
                let (_, _, pow_mstar, _) = kernel.nw_params();
                ((4.0 * ((t_df as f64) / 100.0).powf(pow_mstar)).floor() as usize).max(1)
            }
        };
        hac_lag_sum += m_i as f64;

        // L11_i^2 from demeaned W_i = (dy_i, dx_i)
        let d = k_reg + 1;
        let mut w_raw = Vec::with_capacity(t_df);
        for t in 1..t_i {
            let mut row = Vec::with_capacity(d);
            row.push(panel.y[t] - panel.y[t - 1]);
            for k in 0..k_reg {
                row.push(panel.xs[k][t] - panel.xs[k][t - 1]);
            }
            w_raw.push(row);
        }
        let w_dm = demean_matrix_cols(&w_raw);
        let (_, omg_i) = matrix_lrv(&w_dm, kernel, m_i);
        let l11_2 = schur_scalar(&omg_i)?.max(1e-30);
        let wl_i = 1.0 / l11_2;

        // DF regression on e_i
        let et = &e_i[1..t_i];
        let el = &e_i[0..t_df];
        let de: Vec<f64> = (0..t_df).map(|s| et[s] - el[s]).collect();
        let den_e2 = dot(el, el).max(1e-30);
        let rho_i = dot(et, el) / den_e2;
        let ui: Vec<f64> = (0..t_df).map(|s| et[s] - rho_i * el[s]).collect();
        let ui_c = demean_vec(&ui);
        let tdff = t_df as f64;
        let s2_i: f64 = ui_c.iter().map(|&u| u * u).sum::<f64>() / tdff;
        let mut lam_i = 0.0;
        let max_j = m_i.min(t_df.saturating_sub(1));
        for j in 1..=max_j {
            let kw = kernel.weight(j, m_i);
            let mut cov = 0.0;
            for s in j..t_df {
                cov += ui_c[s] * ui_c[s - j];
            }
            lam_i += kw * cov / tdff;
        }
        let sig2_i = (s2_i + 2.0 * lam_i).max(1e-30);
        let num_pp_i = dot(el, &de) - tdff * lam_i;

        // Panel ADF lag selection
        let p_i = match lag_spec {
            LagSpec::Fixed(p) => p,
            LagSpec::Aic(pmax) | LagSpec::Bic(pmax) | LagSpec::Hqic(pmax) => {
                let mut best_p = 1usize;
                let mut best_ic = f64::INFINITY;
                let start = pmax + 1;
                if t_i > start + 2 {
                    let m_c = t_i - start;
                    let ya: Vec<f64> = (start..t_i).map(|t| de[t - 1]).collect();
                    for p in 1..=pmax {
                        let mut xa = Vec::with_capacity(m_c);
                        for t in start..t_i {
                            let mut row = vec![e_i[t - 1]];
                            for l in 1..=p {
                                row.push(de[t - 1 - l]);
                            }
                            xa.push(row);
                        }
                        let ua = ols_residuals(&xa, &ya);
                        let rss: f64 = ua.iter().map(|&u| u * u).sum();
                        let ic = info_criterion(lag_spec, rss, m_c, xa[0].len());
                        if ic < best_ic {
                            best_ic = ic;
                            best_p = p;
                        }
                    }
                }
                best_p
            }
        };
        adf_lag_sum += p_i as f64;
        if t_i <= p_i + 2 {
            return Err("too many augmented lags for xtcointtest pedroni".to_string());
        }
        let start_a = p_i + 1;
        let t_adf = t_i - start_a;
        let ya: Vec<f64> = (start_a..t_i).map(|t| de[t - 1]).collect();
        let ela: Vec<f64> = (start_a..t_i).map(|t| e_i[t - 1]).collect();
        let mut xa = Vec::with_capacity(t_adf);
        for t in start_a..t_i {
            let mut row = vec![e_i[t - 1]];
            for l in 1..=p_i {
                row.push(de[t - 1 - l]);
            }
            xa.push(row);
        }
        if t_adf <= p_i + 1 {
            return Err(crate::errors::rc_err(2001, "insufficient observations"));
        }
        let ua = ols_residuals(&xa, &ya);
        let ua_c = demean_vec(&ua);
        let sstar2_i = (dot(&ua_c, &ua_c) / (t_adf as f64)).max(1e-30);
        let (ya_p, ela_p) = if p_i > 0 {
            let w_lags: Vec<Vec<f64>> = (start_a..t_i)
                .map(|t| (1..=p_i).map(|l| de[t - 1 - l]).collect())
                .collect();
            (ols_residuals(&w_lags, &ya), ols_residuals(&w_lags, &ela))
        } else {
            (ya.clone(), ela.clone())
        };
        let num_adf_i = dot(&ela_p, &ya_p);
        let den_adf_i = dot(&ela_p, &ela_p).max(1e-30);

        g_mpp_sum += num_pp_i / den_e2;
        g_pp_sum += num_pp_i / (sig2_i * den_e2).sqrt();
        g_adf_sum += num_adf_i / (sstar2_i * den_adf_i).sqrt();

        p_e2_sum += wl_i * den_e2;
        p_num_pp_sum += wl_i * num_pp_i;
        p_sig_tilde_sum += wl_i * sig2_i;
        p_sstar_tilde_sum += wl_i * sstar2_i;
        p_num_adf_sum += wl_i * num_adf_i;
        p_den_adf_sum += wl_i * den_adf_i;
    }

    let n_t = (tdf_sum as f64) / nf;
    let ki = k_reg - 1;
    let (mu_row, va_row) = match det {
        DetSpec::NoConstant => (&PED_NONE_MU[ki], &PED_NONE_VA[ki]),
        DetSpec::Constant => (&PED_CONST_MU[ki], &PED_CONST_VA[ki]),
        DetSpec::Trend => (&PED_TREND_MU[ki], &PED_TREND_VA[ki]),
    };
    let stdz = |raw: f64, idx: usize| (raw - mu_row[idx] * nf.sqrt()) / va_row[idx].sqrt();

    let (stats, pvals) = if same_ar {
        let sig_t2 = (p_sig_tilde_sum / nf).max(1e-30);
        let sstar_t2 = (p_sstar_tilde_sum / nf).max(1e-30);
        let raw_vr = n_t * n_t * nf.powf(1.5) / p_e2_sum.max(1e-30);
        let raw_mpp = n_t * nf.sqrt() * p_num_pp_sum / p_e2_sum.max(1e-30);
        let raw_pp = p_num_pp_sum / (sig_t2 * p_e2_sum).max(1e-30).sqrt();
        let raw_adf = p_num_adf_sum / (sstar_t2 * p_den_adf_sum).max(1e-30).sqrt();
        let s_vr = stdz(raw_vr, 0);
        let s_mpp = stdz(raw_mpp, 1);
        let s_pp = stdz(raw_pp, 2);
        let s_adf = stdz(raw_adf, 3);
        (
            vec![s_vr, s_mpp, s_pp, s_adf],
            vec![
                1.0 - normal_cdf(s_vr),
                normal_cdf(s_mpp),
                normal_cdf(s_pp),
                normal_cdf(s_adf),
            ],
        )
    } else {
        let raw_gmpp = n_t * nf.powf(-0.5) * g_mpp_sum;
        let raw_gpp = nf.powf(-0.5) * g_pp_sum;
        let raw_gadf = nf.powf(-0.5) * g_adf_sum;
        let s_mpp = stdz(raw_gmpp, 4);
        let s_pp = stdz(raw_gpp, 5);
        let s_adf = stdz(raw_gadf, 6);
        (
            vec![s_mpp, s_pp, s_adf],
            vec![normal_cdf(s_mpp), normal_cdf(s_pp), normal_cdf(s_adf)],
        )
    };

    Ok(PedroniResult {
        n_obs: total_obs,
        n_g,
        n_t,
        hac_lagm: hac_lag_sum / nf,
        adf_lags: adf_lag_sum / nf,
        same_ar,
        stats,
        pvals,
    })
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct WesterlundResult {
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: f64,
    pub stat: f64,
    pub p: f64,
    pub allpanels: bool,
}

pub fn run_westerlund(
    panels: &[PanelSeries],
    trend: bool,
    allpanels: bool,
) -> Result<WesterlundResult, String> {
    let n_g = panels.len();
    if n_g == 0 {
        return Err("no panels available for xtcointtest westerlund".to_string());
    }
    let k_reg = panels[0].xs.len();
    if k_reg == 0 || k_reg > 7 {
        return Err("xtcointtest westerlund requires 1 to 7 covariates".to_string());
    }

    let mut total_obs = 0usize;
    let mut g_sum = 0.0;
    let mut s2_norm_sum = 0.0;
    let mut r_sum = 0.0;

    for panel in panels {
        let t_i = panel.y.len();
        if t_i <= k_reg + if trend { 3 } else { 2 } {
            return Err("insufficient time periods for xtcointtest westerlund".to_string());
        }
        total_obs += t_i;
        let mut x_mat = Vec::with_capacity(t_i);
        for t in 0..t_i {
            let mut row = Vec::with_capacity(k_reg + 2);
            row.push(1.0);
            if trend {
                row.push((t + 1) as f64);
            }
            for k in 0..k_reg {
                row.push(panel.xs[k][t]);
            }
            x_mat.push(row);
        }
        let e = ols_residuals(&x_mat, &panel.y);
        let mut s_acc = 0.0;
        let mut s2 = 0.0;
        let mut r_i = 0.0;
        for &val in &e {
            s_acc += val;
            s2 += s_acc * s_acc;
            r_i += val * val;
        }
        let t2 = (t_i as f64) * (t_i as f64);
        let r_safe = r_i.max(1e-30);
        g_sum += (s2 / r_safe) / t2;
        s2_norm_sum += s2 / t2;
        r_sum += r_i;
    }

    let nf = n_g as f64;
    let vr_norm = if allpanels {
        s2_norm_sum / r_sum.max(1e-30)
    } else {
        g_sum / nf
    };
    let ki = k_reg - 1;
    let (mu, var) = match (trend, allpanels) {
        (false, false) => WEST_CONST_G[ki],
        (false, true) => WEST_CONST_P[ki],
        (true, false) => WEST_TREND_G[ki],
        (true, true) => WEST_TREND_P[ki],
    };
    let stat = nf.sqrt() * (vr_norm - mu) / var.sqrt();
    let p = normal_cdf(stat);

    Ok(WesterlundResult {
        n_obs: total_obs,
        n_g,
        n_t: (total_obs as f64) / nf,
        stat,
        p,
        allpanels,
    })
}
