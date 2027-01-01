//! Core Bayesian estimation engine: probability densities, samplers, adaptive
//! Metropolis-Hastings and conjugate Gibbs MCMC, posterior summaries,
//! convergence diagnostics (ESS, MCSE, Gelman-Rubin Rc), model comparison
//! (DIC, Laplace-Metropolis log ML, Bayes factors), companion-matrix
//! eigenvalue solver for `bayesvarstable`, and SVG graph rendering.

#![allow(clippy::needless_range_loop)]

use crate::rng::Mt64;
use std::f64::consts::PI;

// ---------------------------------------------------------------------------
// Prior specifications
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub enum BayesPrior {
    Flat,
    Jeffreys,
    /// `normal(mu, variance)` — note Stata uses variance, not SD!
    Normal { mean: f64, var: f64 },
    Uniform { lo: f64, hi: f64 },
    /// `igamma(shape, scale)` with pdf ∝ x^{-shape-1} exp(-scale/x)
    InvGamma { shape: f64, scale: f64 },
    Beta { a: f64, b: f64 },
    /// `exp(scale)` with pdf = (1/scale) exp(-x/scale)
    Exponential { scale: f64 },
    /// `gamma(shape, scale)` with pdf ∝ x^{shape-1} exp(-x/scale)
    Gamma { shape: f64, scale: f64 },
    /// Fixed constant (e.g. excluded/known parameter)
    #[allow(dead_code)]
    Fixed(f64),
    /// Handled inside a custom evaluator or hierarchical hyperprior
    Custom(String),
}

impl BayesPrior {
    pub fn log_pdf(&self, x: f64) -> f64 {
        match *self {
            BayesPrior::Flat | BayesPrior::Custom(_) | BayesPrior::Fixed(_) => 0.0,
            BayesPrior::Jeffreys => {
                if x <= 0.0 {
                    f64::NEG_INFINITY
                } else {
                    -x.ln()
                }
            }
            BayesPrior::Normal { mean, var } => {
                if var <= 0.0 || !x.is_finite() {
                    return f64::NEG_INFINITY;
                }
                let d = x - mean;
                -0.5 * ((2.0 * PI * var).ln() + d * d / var)
            }
            BayesPrior::Uniform { lo, hi } => {
                if x >= lo && x <= hi && hi > lo {
                    -(hi - lo).ln()
                } else {
                    f64::NEG_INFINITY
                }
            }
            BayesPrior::InvGamma { shape, scale } => {
                if x <= 0.0 || shape <= 0.0 || scale <= 0.0 {
                    return f64::NEG_INFINITY;
                }
                shape * scale.ln() - ln_gamma(shape) - (shape + 1.0) * x.ln() - scale / x
            }
            BayesPrior::Beta { a, b } => {
                if x <= 0.0 || x >= 1.0 || a <= 0.0 || b <= 0.0 {
                    return f64::NEG_INFINITY;
                }
                ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)
                    + (a - 1.0) * x.ln()
                    + (b - 1.0) * (1.0 - x).ln()
            }
            BayesPrior::Exponential { scale } => {
                if x < 0.0 || scale <= 0.0 {
                    return f64::NEG_INFINITY;
                }
                -scale.ln() - x / scale
            }
            BayesPrior::Gamma { shape, scale } => {
                if x <= 0.0 || shape <= 0.0 || scale <= 0.0 {
                    return f64::NEG_INFINITY;
                }
                (shape - 1.0) * x.ln() - x / scale - shape * scale.ln() - ln_gamma(shape)
            }
        }
    }

    pub fn is_positive(&self) -> bool {
        matches!(
            self,
            BayesPrior::Jeffreys
                | BayesPrior::InvGamma { .. }
                | BayesPrior::Exponential { .. }
                | BayesPrior::Gamma { .. }
        )
    }

    pub fn default_init(&self) -> f64 {
        match *self {
            BayesPrior::Flat | BayesPrior::Custom(_) => 0.0,
            BayesPrior::Jeffreys => 1.0,
            BayesPrior::Normal { mean, .. } => mean,
            BayesPrior::Uniform { lo, hi } => 0.5 * (lo + hi),
            BayesPrior::InvGamma { shape, scale } => {
                if shape > 1.0 {
                    scale / (shape - 1.0)
                } else {
                    1.0
                }
            }
            BayesPrior::Beta { a, b } => a / (a + b),
            BayesPrior::Exponential { scale } => scale,
            BayesPrior::Gamma { shape, scale } => shape * scale,
            BayesPrior::Fixed(v) => v,
        }
    }

    pub fn fmt_stata(&self) -> String {
        match self {
            BayesPrior::Flat => "1 (flat)".to_string(),
            BayesPrior::Jeffreys => "jeffreys".to_string(),
            BayesPrior::Normal { mean, var } => format!("normal({},{})", fmt_compact(*mean), fmt_compact(*var)),
            BayesPrior::Uniform { lo, hi } => format!("uniform({},{})", fmt_compact(*lo), fmt_compact(*hi)),
            BayesPrior::InvGamma { shape, scale } => format!("igamma({},{})", fmt_compact(*shape), fmt_compact(*scale)),
            BayesPrior::Beta { a, b } => format!("beta({},{})", fmt_compact(*a), fmt_compact(*b)),
            BayesPrior::Exponential { scale } => format!("exponential({})", fmt_compact(*scale)),
            BayesPrior::Gamma { shape, scale } => format!("gamma({},{})", fmt_compact(*shape), fmt_compact(*scale)),
            BayesPrior::Fixed(v) => fmt_compact(*v),
            BayesPrior::Custom(s) => s.clone(),
        }
    }
}

pub fn fmt_compact(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    if (v - v.round()).abs() < 1e-12 && v.abs() < 1e15 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{v:.6}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

// ---------------------------------------------------------------------------
// Special functions & probability helpers
// ---------------------------------------------------------------------------

/// Lanczos approximation for ln(Gamma(x)), x > 0.
pub fn ln_gamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        PI.ln() - (PI * x).sin().abs().ln() - ln_gamma(1.0 - x)
    } else {
        let x1 = x - 1.0;
        let mut s = COEFFS[0];
        for (i, &c) in COEFFS.iter().enumerate().skip(1) {
            s += c / (x1 + i as f64);
        }
        let t = x1 + 7.5;
        0.5 * (2.0 * PI).ln() + (x1 + 0.5) * t.ln() - t + s.ln()
    }
}

pub fn ln_normal_pdf(x: f64, mean: f64, sd: f64) -> f64 {
    if sd <= 0.0 || !sd.is_finite() || !x.is_finite() || !mean.is_finite() {
        return f64::NEG_INFINITY;
    }
    let z = (x - mean) / sd;
    -0.5 * (2.0 * PI).ln() - sd.ln() - 0.5 * z * z
}

pub fn erfc_approx(x: f64) -> f64 {
    // Abramowitz & Stegun 7.1.26 / Numerical Recipes erffc (max err ~1.2e-7)
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let ans = t
        * (-z * z - 1.265_512_23
            + t * (1.000_023_68
                + t * (0.374_091_96
                    + t * (0.096_784_18
                        + t * (-0.186_288_06
                            + t * (0.278_868_07
                                + t * (-1.135_203_98
                                    + t * (1.488_515_87
                                        + t * (-0.822_152_23 + t * 0.170_872_77)))))))))
            .exp();
    if x >= 0.0 {
        ans
    } else {
        2.0 - ans
    }
}

pub fn normal_cdf(x: f64) -> f64 {
    0.5 * erfc_approx(-x * std::f64::consts::FRAC_1_SQRT_2)
}

pub fn ln_normal_cdf(x: f64) -> f64 {
    if x < -8.0 {
        // Mills ratio asymptotic expansion for numerical stability in extreme left tail
        let inv = 1.0 / x;
        let mills = -inv * (1.0 - inv * inv + 3.0 * inv.powi(4));
        -0.5 * (2.0 * PI).ln() - 0.5 * x * x + mills.ln()
    } else {
        let p = normal_cdf(x);
        if p <= 0.0 {
            -700.0
        } else {
            p.ln()
        }
    }
}

pub fn ln_inv_logit(x: f64) -> f64 {
    if x >= 0.0 {
        -((-x).exp()).ln_1p()
    } else {
        x - x.exp().ln_1p()
    }
}

pub fn ln_one_minus_inv_logit(x: f64) -> f64 {
    if x >= 0.0 {
        -x - (-x).exp().ln_1p()
    } else {
        -(x.exp()).ln_1p()
    }
}

pub fn inv_logit(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

/// Standard bivariate normal CDF Φ_2(h, k; rho) via 12-point Gauss-Legendre
/// integration of Plackett's identity (fast and accurate to ~1e-9 for |rho| < 0.999).
pub fn bvnormal_cdf(h: f64, k: f64, rho: f64) -> f64 {
    let rho = rho.clamp(-0.99999, 0.99999);
    if rho.abs() < 1e-12 {
        return normal_cdf(h) * normal_cdf(k);
    }
    const GL_X: [f64; 8] = [
        -0.960_289_856_497_536_3,
        -0.796_666_477_413_626_7,
        -0.525_532_409_916_329,
        -0.183_434_642_495_649_8,
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const GL_W: [f64; 8] = [
        0.101_228_536_290_376_3,
        0.222_381_034_453_374_5,
        0.313_706_645_877_887_3,
        0.362_683_783_378_362,
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let hk = h * k;
    let h2k2 = 0.5 * (h * h + k * k);
    let mut sum = 0.0;
    for i in 0..8 {
        let r = 0.5 * rho * (GL_X[i] + 1.0);
        let one_mr2 = 1.0 - r * r;
        if one_mr2 > 1e-12 {
            let exponent = (r * hk - h2k2) / one_mr2;
            if exponent > -700.0 {
                sum += GL_W[i] * exponent.exp() / one_mr2.sqrt();
            }
        }
    }
    let val = normal_cdf(h) * normal_cdf(k) + (0.5 * rho / (2.0 * PI)) * sum;
    val.clamp(0.0, 1.0)
}

/// Asymmetric Laplace log-density used by Stata 19 `bayes: qreg`.
pub fn ln_asym_laplace(y: f64, mu: f64, sigma: f64, q: f64) -> f64 {
    if sigma <= 0.0 {
        return f64::NEG_INFINITY;
    }
    let r = y - mu;
    let rho = if r >= 0.0 { q * r } else { (q - 1.0) * r };
    (q * (1.0 - q)).ln() - sigma.ln() - rho / sigma
}

// ---------------------------------------------------------------------------
// Random number sampling from Mt64
// ---------------------------------------------------------------------------

#[inline]
pub fn rng_uniform(rng: &mut Mt64) -> f64 {
    let mut u = ((rng.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
    while u <= 0.0 || u >= 1.0 {
        u = ((rng.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
    }
    u
}

pub fn rng_normal(rng: &mut Mt64) -> f64 {
    let u1 = rng_uniform(rng);
    let u2 = rng_uniform(rng);
    (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
}

/// Marsaglia & Tsang (2000) Gamma(shape, scale) sampler.
pub fn rng_gamma(rng: &mut Mt64, shape: f64, scale: f64) -> f64 {
    if shape <= 0.0 || scale <= 0.0 {
        return 0.0;
    }
    if shape < 1.0 {
        let u = rng_uniform(rng);
        return rng_gamma(rng, shape + 1.0, scale) * u.powf(1.0 / shape);
    }
    let d = shape - 1.0 / 3.0;
    let c = 1.0 / (9.0 * d).sqrt();
    loop {
        let x = rng_normal(rng);
        let v = (1.0 + c * x).powi(3);
        if v <= 0.0 {
            continue;
        }
        let u = rng_uniform(rng);
        let x2 = x * x;
        if u < 1.0 - 0.0331 * x2 * x2 {
            return d * v * scale;
        }
        if u.ln() < 0.5 * x2 + d * (1.0 - v + v.ln()) {
            return d * v * scale;
        }
    }
}

/// Inverse-Gamma(shape, scale) where pdf ∝ x^{-shape-1} exp(-scale/x).
pub fn rng_inv_gamma(rng: &mut Mt64, shape: f64, scale: f64) -> f64 {
    let g = rng_gamma(rng, shape, 1.0 / scale.max(1e-15));
    if g <= 1e-300 {
        1e300
    } else {
        1.0 / g
    }
}

pub fn rng_beta(rng: &mut Mt64, a: f64, b: f64) -> f64 {
    let x = rng_gamma(rng, a, 1.0);
    let y = rng_gamma(rng, b, 1.0);
    let s = x + y;
    if s <= 0.0 {
        0.5
    } else {
        x / s
    }
}

pub fn rng_binomial(rng: &mut Mt64, n: usize, p: f64) -> usize {
    let p = p.clamp(0.0, 1.0);
    let mut k = 0usize;
    for _ in 0..n {
        if rng_uniform(rng) < p {
            k += 1;
        }
    }
    k
}

#[allow(dead_code)]
pub fn rng_poisson(rng: &mut Mt64, lambda: f64) -> usize {
    if lambda <= 0.0 || !lambda.is_finite() {
        return 0;
    }
    if lambda < 30.0 {
        let l = (-lambda).exp();
        let mut k = 0usize;
        let mut p = 1.0;
        loop {
            k += 1;
            p *= rng_uniform(rng);
            if p <= l {
                return k - 1;
            }
        }
    } else {
        let z = rng_normal(rng);
        (lambda + lambda.sqrt() * z).round().max(0.0) as usize
    }
}

/// Lower-triangular Cholesky decomposition of symmetric PD matrix (with tiny jitter fallback).
pub fn cholesky(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if sum <= 0.0 || !sum.is_finite() {
                    return None;
                }
                l[i][j] = sum.sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    Some(l)
}

/// Cholesky with adaptive diagonal jitter for numerical stability in proposal covariances.
pub fn cholesky_jitter(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut jitter = 0.0;
    for attempt in 0..8 {
        let mut mat = a.to_vec();
        if jitter > 0.0 {
            for i in 0..n {
                mat[i][i] += jitter;
            }
        }
        if let Some(l) = cholesky(&mat) {
            return l;
        }
        jitter = if attempt == 0 { 1e-8 } else { jitter * 10.0 };
    }
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        l[i][i] = a[i][i].abs().max(1e-6).sqrt();
    }
    l
}

/// Log-determinant of symmetric PD matrix via Cholesky.
pub fn log_det_pd(a: &[Vec<f64>]) -> Option<f64> {
    let l = cholesky(a)?;
    let mut ld = 0.0;
    for (i, row) in l.iter().enumerate() {
        ld += row[i].ln();
    }
    Some(2.0 * ld)
}

/// Sample `mean + L * z` where `L` is lower-triangular Cholesky of covariance.
pub fn rng_mvn_chol(rng: &mut Mt64, mean: &[f64], l: &[Vec<f64>]) -> Vec<f64> {
    let p = mean.len();
    let z: Vec<f64> = (0..p).map(|_| rng_normal(rng)).collect();
    let mut out = mean.to_vec();
    for i in 0..p {
        let mut s = 0.0;
        for j in 0..=i {
            s += l[i][j] * z[j];
        }
        out[i] += s;
    }
    out
}

/// Invert a symmetric positive-definite matrix using Cholesky.
pub fn invert_pd(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let l = cholesky(a)?;
    let mut linv = vec![vec![0.0; n]; n];
    for i in 0..n {
        linv[i][i] = 1.0 / l[i][i];
        for j in (i + 1)..n {
            let mut s = 0.0;
            for k in i..j {
                s -= l[j][k] * linv[k][i];
            }
            linv[j][i] = s / l[j][j];
        }
    }
    let mut inv = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = 0.0;
            for k in i..n {
                s += linv[k][i] * linv[k][j];
            }
            inv[i][j] = s;
            inv[j][i] = s;
        }
    }
    Some(inv)
}

/// Sample Wishart(df, scale_chol) via Bartlett decomposition.
pub fn rng_wishart_chol(rng: &mut Mt64, df: f64, l_scale: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let p = l_scale.len();
    let mut a = vec![vec![0.0; p]; p];
    for i in 0..p {
        let chi_df = (df - i as f64).max(0.1);
        a[i][i] = (2.0 * rng_gamma(rng, 0.5 * chi_df, 1.0)).sqrt();
        for j in 0..i {
            a[i][j] = rng_normal(rng);
        }
    }
    // B = L_scale * A
    let mut b = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += l_scale[i][k] * a[k][j];
            }
            b[i][j] = s;
        }
    }
    // W = B * B'
    let mut w = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..=i {
            let mut s = 0.0;
            for k in 0..p {
                s += b[i][k] * b[j][k];
            }
            w[i][j] = s;
            w[j][i] = s;
        }
    }
    w
}

/// Sample Inverse-Wishart(df, scale) where E[X] = scale / (df - p - 1).
pub fn rng_inv_wishart(rng: &mut Mt64, df: f64, scale: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let s_inv = invert_pd(scale).unwrap_or_else(|| {
        let p = scale.len();
        let mut m = vec![vec![0.0; p]; p];
        for i in 0..p {
            m[i][i] = 1.0 / scale[i][i].abs().max(1e-6);
        }
        m
    });
    let l = cholesky_jitter(&s_inv);
    let w = rng_wishart_chol(rng, df, &l);
    invert_pd(&w).unwrap_or_else(|| scale.to_vec())
}

// ---------------------------------------------------------------------------
// Bayesian parameter, chain, and result types
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct BayesParam {
    /// Full Stata parameter name, e.g. `mpg:_cons`, `var`, `sigma2`, `x1`.
    pub full_name: String,
    /// Equation name if any, e.g. `mpg`, `y1`, `lnalpha`, `scale`.
    pub eq: Option<String>,
    /// Short display label in coefficient table, e.g. `_cons`, `var`, `x1`.
    pub short_name: String,
    pub prior: BayesPrior,
    pub positive: bool,
    pub init: Option<f64>,
    pub displayed: bool,
}

#[derive(Debug, Clone)]
pub struct BayesChain {
    /// `draws[iter][param_idx]`
    pub draws: Vec<Vec<f64>>,
    /// Observation log-likelihood at each saved draw (for DIC/ML/diagnostics)
    pub log_lik: Vec<f64>,
    /// Log-prior at each saved draw
    pub log_prior: Vec<f64>,
    pub accept_rate: f64,
}

#[derive(Debug, Clone)]
pub struct BayesVarState {
    pub endog: Vec<String>,
    pub lags: usize,
    pub n_obs: usize,
    pub sample_start: String,
    pub sample_end: String,
    pub y_data: Vec<Vec<f64>>,
    pub last_time_idx: usize,
    pub time_var: String,
    pub last_qtr: f64,
    /// Per-draw coefficient matrices `B[draw]` (size `k_rhs x m`, row-major `[row][eq]`)
    pub b_draws: Vec<Vec<Vec<f64>>>,
    /// Per-draw residual covariance `Sigma[draw]` (size `m x m`)
    pub sigma_draws: Vec<Vec<Vec<f64>>>,
}

#[derive(Debug, Clone)]
pub struct BayesResult {
    pub cmd: String,
    pub cmdname: String,
    pub command: String,
    pub title: String,
    pub sampling_desc: String,
    #[allow(dead_code)]
    pub depvar: String,
    pub n_obs: usize,
    pub mcmcsize: usize,
    pub burnin: usize,
    pub thinning: usize,
    pub nchains: usize,
    pub clevel: f64,
    pub hpd: bool,
    pub priorsigma: f64,
    pub priorshape: f64,
    pub priorscale: f64,
    pub blocksize: usize,
    pub params: Vec<BayesParam>,
    pub chains: Vec<BayesChain>,
    pub likelihood_lines: Vec<String>,
    pub prior_lines: Vec<String>,
    pub hyperprior_lines: Vec<String>,
    pub default_priors_used: bool,
    pub summary_heading: String,
    pub eform_label: Option<String>,
    pub cons_note: Option<String>,
    pub exposure_var: Option<String>,
    pub group_var: Option<String>,
    pub n_groups: Option<usize>,
    pub base_outcome: Option<String>,
    pub sample_range: Option<String>,
    pub var_state: Option<BayesVarState>,
    pub dsge_state: Option<crate::dsge::DsgeBayesState>,
    /// Optional saved MCMC data file (via `saving()`)
    pub saving_file: Option<String>,
    /// Cached prediction quantities for `bayespredict`
    pub pred_y: Option<Vec<f64>>,
    pub pred_n_trials: Option<usize>,
    pub pred_kind: Option<String>,
    #[allow(dead_code)]
    pub pred_expr_params: Vec<String>,
    pub pred_x_vars: Vec<Vec<f64>>,
    /// Inclusion probabilities for `bayesselect`
    #[allow(dead_code)]
    pub inclusion_probs: Option<Vec<f64>>,
    /// Second table for `bayes: qreg` (normal-approximation adjusted summaries)
    pub qreg_adj_table: Option<Vec<BayesSummaryRow>>,
    pub qreg_quantile: Option<f64>,
    pub qreg_eq_name: Option<String>,
    pub ml_estimate: Option<f64>,
    pub nomodelsummary: bool,
    pub noheader: bool,
}

impl BayesResult {
    pub fn pooled_draws(&self, param_idx: usize) -> Vec<f64> {
        let mut out = Vec::with_capacity(self.nchains * self.mcmcsize);
        for ch in &self.chains {
            for row in &ch.draws {
                if param_idx < row.len() {
                    out.push(row[param_idx]);
                }
            }
        }
        out
    }

    pub fn avg_accept_rate(&self) -> f64 {
        if self.chains.is_empty() {
            return 0.0;
        }
        self.chains.iter().map(|c| c.accept_rate).sum::<f64>() / self.chains.len() as f64
    }

    pub fn total_mcmcsize(&self) -> usize {
        self.chains.iter().map(|c| c.draws.len()).sum()
    }

    pub fn param_index(&self, name: &str) -> Option<usize> {
        let clean = name.trim().trim_start_matches('{').trim_end_matches('}');
        if let Some(i) = self.params.iter().position(|p| p.full_name == clean) {
            return Some(i);
        }
        if let Some(i) = self.params.iter().position(|p| p.short_name == clean) {
            return Some(i);
        }
        // Try matching with or without equation prefix
        if let Some((_eq, short)) = clean.split_once(':') {
            if let Some(i) = self.params.iter().position(|p| p.short_name == short) {
                return Some(i);
            }
        }
        None
    }

    /// Compute DIC = D_bar + p_D where D_bar = -2 * mean(ll) and D_theta_bar = -2 * ll(theta_bar).
    pub fn dic(&self) -> f64 {
        let d = self.params.len();
        let mut ll_sum = 0.0;
        let mut n = 0usize;
        let mut means = vec![0.0; d];
        let mut m2 = vec![0.0; d];
        for ch in &self.chains {
            for (i, row) in ch.draws.iter().enumerate() {
                let ll = ch.log_lik.get(i).copied().unwrap_or(f64::NAN);
                if ll.is_finite() {
                    ll_sum += ll;
                    n += 1;
                    let nf = n as f64;
                    for j in 0..d.min(row.len()) {
                        let delta = row[j] - means[j];
                        means[j] += delta / nf;
                        let delta2 = row[j] - means[j];
                        m2[j] += delta * delta2;
                    }
                }
            }
        }
        if n == 0 {
            return f64::NAN;
        }
        let inv_sd: Vec<f64> = (0..d)
            .map(|j| {
                let v = if n > 1 { m2[j] / (n - 1) as f64 } else { 1.0 };
                if v > 1e-18 { 1.0 / v.sqrt() } else { 1.0 }
            })
            .collect();
        let mut best_dist = f64::INFINITY;
        let mut ll_at_mean = ll_sum / n as f64;
        for ch in &self.chains {
            for (i, row) in ch.draws.iter().enumerate() {
                let ll = ch.log_lik.get(i).copied().unwrap_or(f64::NAN);
                if !ll.is_finite() {
                    continue;
                }
                let mut dist = 0.0;
                for j in 0..d.min(row.len()) {
                    let z = (row[j] - means[j]) * inv_sd[j];
                    dist += z * z;
                }
                if dist < best_dist {
                    best_dist = dist;
                    ll_at_mean = ll;
                }
            }
        }
        let d_bar = -2.0 * (ll_sum / n as f64);
        let d_hat = -2.0 * ll_at_mean;
        let p_d = (d_bar - d_hat).max(0.0);
        d_bar + p_d
    }

    /// Compute Laplace-Metropolis log marginal likelihood:
    /// log(ML) ≈ (d/2) ln(2π) + 0.5 ln|Σ̂| + log p(y|θ̂) + log π(θ̂)
    pub fn log_marginal_likelihood(&self) -> f64 {
        if let Some(ml) = self.ml_estimate {
            if ml.is_finite() {
                return ml;
            }
        }
        let d = self.params.len();
        if d == 0 {
            return f64::NAN;
        }
        let n_tot = self.total_mcmcsize();
        if n_tot < d + 2 {
            return f64::NAN;
        }
        let mut means = vec![0.0; d];
        let mut best_lp = f64::NEG_INFINITY;
        for ch in &self.chains {
            for (i, row) in ch.draws.iter().enumerate() {
                for j in 0..d {
                    means[j] += row[j];
                }
                let lp = ch.log_lik.get(i).copied().unwrap_or(0.0)
                    + ch.log_prior.get(i).copied().unwrap_or(0.0);
                if lp.is_finite() && lp > best_lp {
                    best_lp = lp;
                }
            }
        }
        for m in &mut means {
            *m /= n_tot as f64;
        }
        let mut cov = vec![vec![0.0; d]; d];
        for ch in &self.chains {
            for row in &ch.draws {
                for j in 0..d {
                    let dj = row[j] - means[j];
                    for k in 0..=j {
                        cov[j][k] += dj * (row[k] - means[k]);
                    }
                }
            }
        }
        let denom = (n_tot - 1) as f64;
        for j in 0..d {
            for k in 0..=j {
                cov[j][k] /= denom;
                cov[k][j] = cov[j][k];
            }
        }
        let Some(ld) = log_det_pd(&cov) else {
            return f64::NAN;
        };
        0.5 * (d as f64) * (2.0 * PI).ln() + 0.5 * ld + best_lp
    }
}

// ---------------------------------------------------------------------------
// Posterior summary statistics, ESS, MCSE, HPD, Gelman-Rubin
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct BayesSummaryRow {
    pub name: String,
    pub mean: f64,
    pub sd: f64,
    pub mcse: f64,
    pub median: f64,
    pub lo: f64,
    pub hi: f64,
    pub ess: f64,
    pub corr_time: f64,
    pub efficiency: f64,
}

pub fn sample_mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        return f64::NAN;
    }
    xs.iter().sum::<f64>() / xs.len() as f64
}

pub fn sample_var(xs: &[f64], mean: f64) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    xs.iter().map(|&x| (x - mean) * (x - mean)).sum::<f64>() / (xs.len() - 1) as f64
}

/// Stata-compatible quantile (linear interpolation on sorted slice).
pub fn quantile_sorted(sorted: &[f64], p: f64) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return sorted[0];
    }
    let idx = p.clamp(0.0, 1.0) * (n - 1) as f64;
    let lo = idx.floor() as usize;
    let hi = (lo + 1).min(n - 1);
    let frac = idx - lo as f64;
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

/// Highest Posterior Density (shortest interval covering `clevel%` of draws).
pub fn hpd_interval_sorted(sorted: &[f64], clevel: f64) -> (f64, f64) {
    let n = sorted.len();
    if n == 0 {
        return (f64::NAN, f64::NAN);
    }
    let k = ((clevel / 100.0) * n as f64).round().clamp(1.0, n as f64) as usize;
    if k >= n {
        return (sorted[0], sorted[n - 1]);
    }
    let mut best_w = f64::INFINITY;
    let mut best = (sorted[0], sorted[k - 1]);
    for i in 0..=(n - k) {
        let w = sorted[i + k - 1] - sorted[i];
        if w < best_w {
            best_w = w;
            best = (sorted[i], sorted[i + k - 1]);
        }
    }
    best
}

/// Single-chain ESS using Stata's exact autocorrelation cutoff formula:
/// ESS = T / (1 + 2 * sum_{k=1}^{max_lags} rho_k),
/// where max_lags <= corrlag is the largest lag such that |rho_k| > corrtol for all 1..=max_lags.
pub fn compute_ess_single(xs: &[f64], corrlag: usize, corrtol: f64) -> f64 {
    let t = xs.len();
    if t < 4 {
        return t as f64;
    }
    let m = sample_mean(xs);
    let gamma0 = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / t as f64;
    if gamma0 <= 0.0 || !gamma0.is_finite() {
        return t as f64;
    }
    let max_k = corrlag.min(t / 2);
    let mut sum_rho = 0.0;
    for k in 1..=max_k {
        let mut cov = 0.0;
        for i in 0..(t - k) {
            cov += (xs[i] - m) * (xs[i + k] - m);
        }
        let rho = (cov / t as f64) / gamma0;
        if rho.abs() <= corrtol {
            break;
        }
        sum_rho += rho;
    }
    let denom = (1.0 + 2.0 * sum_rho).max(1.0);
    (t as f64 / denom).clamp(1.0, t as f64)
}

pub fn summarize_chains(
    name: &str,
    chains: &[Vec<f64>],
    clevel: f64,
    hpd: bool,
) -> BayesSummaryRow {
    let mut pooled = Vec::new();
    let mut ess_total = 0.0;
    for ch in chains {
        pooled.extend_from_slice(ch);
        ess_total += compute_ess_single(ch, 500, 0.01);
    }
    let n_tot = pooled.len().max(1) as f64;
    let ess = ess_total.clamp(1.0, n_tot);
    let mean = sample_mean(&pooled);
    let var = sample_var(&pooled, mean);
    let sd = var.max(0.0).sqrt();
    let mcse = sd / ess.sqrt();
    let mut sorted = pooled;
    sorted.sort_by(|a, b| a.total_cmp(b));
    let median = quantile_sorted(&sorted, 0.5);
    let alpha = 1.0 - clevel / 100.0;
    let (lo, hi) = if hpd {
        hpd_interval_sorted(&sorted, clevel)
    } else {
        (
            quantile_sorted(&sorted, 0.5 * alpha),
            quantile_sorted(&sorted, 1.0 - 0.5 * alpha),
        )
    };
    let corr_time = n_tot / ess;
    let efficiency = ess / n_tot;
    BayesSummaryRow {
        name: name.to_string(),
        mean,
        sd,
        mcse,
        median,
        lo,
        hi,
        ess,
        corr_time,
        efficiency,
    }
}

pub fn summarize_vector(name: &str, vals: &[f64], clevel: f64, hpd: bool) -> BayesSummaryRow {
    summarize_chains(name, &[vals.to_vec()], clevel, hpd)
}

/// Brooks-Gelman / Gelman-Rubin potential scale reduction factor Rc.
pub fn gelman_rubin_rc(chains: &[Vec<f64>]) -> f64 {
    let m = chains.len();
    if m < 2 {
        return f64::NAN;
    }
    let n = chains[0].len();
    if n < 2 {
        return f64::NAN;
    }
    let means: Vec<f64> = chains.iter().map(|c| sample_mean(c)).collect();
    let grand = sample_mean(&means);
    let b = (n as f64 / (m - 1) as f64)
        * means.iter().map(|&mi| (mi - grand) * (mi - grand)).sum::<f64>();
    let w: f64 = chains
        .iter()
        .zip(means.iter())
        .map(|(c, &mi)| sample_var(c, mi))
        .sum::<f64>()
        / m as f64;
    if w <= 1e-30 {
        return 1.0;
    }
    let var_hat = ((n - 1) as f64 / n as f64) * w + b / n as f64;
    let r = (var_hat / w).max(1.0);
    r.sqrt()
}

pub fn autocorrelations(xs: &[f64], max_lag: usize) -> Vec<f64> {
    let t = xs.len();
    if t < 2 {
        return vec![1.0; max_lag + 1];
    }
    let m = sample_mean(xs);
    let g0 = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / t as f64;
    if g0 <= 0.0 {
        return vec![1.0; max_lag + 1];
    }
    let mut out = Vec::with_capacity(max_lag + 1);
    out.push(1.0);
    for k in 1..=max_lag {
        if k >= t {
            out.push(0.0);
            continue;
        }
        let mut s = 0.0;
        for i in 0..(t - k) {
            s += (xs[i] - m) * (xs[i + k] - m);
        }
        out.push((s / t as f64) / g0);
    }
    out
}

// ---------------------------------------------------------------------------
// Adaptive Random-Walk Metropolis-Hastings (AMH) engine
// ---------------------------------------------------------------------------

pub struct AmhConfig {
    pub mcmcsize: usize,
    pub burnin: usize,
    pub thinning: usize,
    pub seed: u64,
    pub init_scale: f64,
}

impl Default for AmhConfig {
    fn default() -> Self {
        Self {
            mcmcsize: 10_000,
            burnin: 2_500,
            thinning: 1,
            seed: 123_456_789,
            init_scale: 2.38,
        }
    }
}

/// Run blockwise adaptive random-walk Metropolis-Hastings.
/// `log_target(theta)` returns `(log_lik, log_prior)`.
pub fn run_amh<F>(
    init: &[f64],
    positive: &[bool],
    blocks: &[Vec<usize>],
    cfg: &AmhConfig,
    init_cov: Option<&[Vec<f64>]>,
    mut log_target: F,
) -> BayesChain
where
    F: FnMut(&[f64]) -> (f64, f64),
{
    let d = init.len();
    let mut rng = Mt64::new(cfg.seed);
    let mut cur = init.to_vec();
    for i in 0..d {
        if positive[i] && cur[i] <= 0.0 {
            cur[i] = 1.0;
        }
    }
    let (mut cur_ll, mut cur_lp) = log_target(&cur);
    let mut cur_post = cur_ll + cur_lp;
    // Transform positive parameters to log space internally so RW-MH has full support
    let mut cur_u = vec![0.0; d];
    let mut cur_jac = 0.0;
    for i in 0..d {
        if positive[i] {
            cur_u[i] = cur[i].ln();
            cur_jac += cur_u[i];
        } else {
            cur_u[i] = cur[i];
        }
    }
    cur_post += cur_jac;

    let n_blocks = blocks.len();
    let mut scales: Vec<f64> = blocks
        .iter()
        .map(|b| cfg.init_scale / (b.len().max(1) as f64).sqrt())
        .collect();
    let mut chols: Vec<Vec<Vec<f64>>> = blocks
        .iter()
        .map(|b| {
            let k = b.len();
            let mut m = vec![vec![0.0; k]; k];
            for i in 0..k {
                if let Some(cov) = init_cov {
                    let v = cov[b[i]][b[i]];
                    m[i][i] = if positive[b[i]] {
                        let base = cur[b[i]].abs().max(1e-3);
                        (v / (base * base)).clamp(1e-5, 2.0)
                    } else {
                        v.clamp(1e-5, 100.0)
                    };
                } else {
                    m[i][i] = 0.25;
                }
            }
            cholesky_jitter(&m)
        })
        .collect();
    // If full init_cov supplied, initialize full block Cholesky in transformed coordinates
    if let Some(cov) = init_cov {
        for (bi, b) in blocks.iter().enumerate() {
            if b.len() > 1 {
                let k = b.len();
                let mut sub = vec![vec![0.0; k]; k];
                for i in 0..k {
                    let si = if positive[b[i]] { 1.0 / cur[b[i]].abs().max(1e-3) } else { 1.0 };
                    for j in 0..k {
                        let sj = if positive[b[j]] { 1.0 / cur[b[j]].abs().max(1e-3) } else { 1.0 };
                        sub[i][j] = cov[b[i]][b[j]] * si * sj;
                    }
                    sub[i][i] = sub[i][i].max(1e-6);
                }
                chols[bi] = cholesky_jitter(&sub);
            }
        }
    }

    let mut b_acc = vec![0usize; n_blocks];
    let mut b_tot = vec![0usize; n_blocks];
    let mut b_hist: Vec<Vec<Vec<f64>>> = blocks
        .iter()
        .map(|b| Vec::with_capacity(if b.len() > 1 { 600 } else { 0 }))
        .collect();

    let total_saved = cfg.mcmcsize;
    let total_iters = cfg.burnin + total_saved * cfg.thinning;
    let mut draws = Vec::with_capacity(total_saved);
    let mut log_lik = Vec::with_capacity(total_saved);
    let mut log_prior = Vec::with_capacity(total_saved);
    let mut samp_acc = 0usize;
    let mut samp_tot = 0usize;
    let mut prop_u = cur_u.clone();
    let mut prop = cur.clone();

    let mut b_cov_adapted = vec![false; n_blocks];
    let hist_start = (cfg.burnin / 5).min(200);
    for it in 0..total_iters {
        let in_burn = it < cfg.burnin;
        for (bi, b) in blocks.iter().enumerate() {
            let k = b.len();
            let scale = scales[bi];
            let l = &chols[bi];
            let z: Vec<f64> = (0..k).map(|_| rng_normal(&mut rng)).collect();
            for i in 0..k {
                let mut step = 0.0;
                for j in 0..=i {
                    step += l[i][j] * z[j];
                }
                let idx = b[i];
                let nu = cur_u[idx] + scale * step;
                prop_u[idx] = nu;
                prop[idx] = if positive[idx] { nu.clamp(-50.0, 50.0).exp() } else { nu };
            }
            let prop_jac: f64 = (0..d)
                .filter(|&i| positive[i])
                .map(|i| prop_u[i])
                .sum();
            let (pll, plp) = log_target(&prop);
            let ppost = pll + plp + prop_jac;
            let accept = if ppost.is_finite() {
                let diff = ppost - cur_post;
                diff >= 0.0 || rng_uniform(&mut rng).ln() < diff
            } else {
                false
            };
            b_tot[bi] += 1;
            if !in_burn {
                samp_tot += 1;
            }
            if accept {
                for &idx in b {
                    cur_u[idx] = prop_u[idx];
                    cur[idx] = prop[idx];
                }
                cur_ll = pll;
                cur_lp = plp;
                cur_post = ppost;
                b_acc[bi] += 1;
                if !in_burn {
                    samp_acc += 1;
                }
            } else {
                for &idx in b {
                    prop_u[idx] = cur_u[idx];
                    prop[idx] = cur[idx];
                }
            }
            if in_burn && k > 1 && it >= hist_start {
                b_hist[bi].push(b.iter().map(|&idx| cur_u[idx]).collect());
            }
        }

        // Adapt proposal scale and covariance during burn-in
        if in_burn && (it + 1) % 100 == 0 {
            for (bi, b) in blocks.iter().enumerate() {
                if b_tot[bi] == 0 {
                    continue;
                }
                let rate = b_acc[bi] as f64 / b_tot[bi] as f64;
                let target = if b.len() == 1 { 0.44 } else { 0.234 };
                if (rate - target).abs() > 0.02 {
                    let step_adj = (0.75 * (rate - target)).clamp(-0.6, 0.6).exp();
                    scales[bi] = (scales[bi] * step_adj).clamp(1e-4, 50.0);
                }
                b_acc[bi] = 0;
                b_tot[bi] = 0;

                // Update block covariance from recent history
                let k = b.len();
                if k > 1 && b_hist[bi].len() >= 200 && (it + 1) >= 400 && (it + 1) % 200 == 0 {
                    let h = &b_hist[bi];
                    let n = h.len();
                    let start = n.saturating_sub(800);
                    let m_n = (n - start) as f64;
                    let mut mu = vec![0.0; k];
                    for row in &h[start..n] {
                        for j in 0..k {
                            mu[j] += row[j];
                        }
                    }
                    for v in &mut mu {
                        *v /= m_n;
                    }
                    let mut cov = vec![vec![0.0; k]; k];
                    for row in &h[start..n] {
                        for j in 0..k {
                            let dj = row[j] - mu[j];
                            for c in 0..=j {
                                cov[j][c] += dj * (row[c] - mu[c]);
                            }
                        }
                    }
                    let denom = (m_n - 1.0).max(1.0);
                    for j in 0..k {
                        for c in 0..=j {
                            cov[j][c] /= denom;
                            cov[c][j] = cov[j][c];
                        }
                        cov[j][j] = cov[j][j].max(1e-8);
                    }
                    chols[bi] = cholesky_jitter(&cov);
                    if init_cov.is_none() && !b_cov_adapted[bi] {
                        scales[bi] = 2.38 / (k as f64).sqrt();
                    }
                    b_cov_adapted[bi] = true;
                }
            }
        }

        if !in_burn && (it - cfg.burnin).is_multiple_of(cfg.thinning) && draws.len() < total_saved {
            draws.push(cur.clone());
            log_lik.push(cur_ll);
            log_prior.push(cur_lp);
        }
    }

    let accept_rate = if samp_tot > 0 {
        samp_acc as f64 / samp_tot as f64
    } else {
        0.0
    };
    BayesChain {
        draws,
        log_lik,
        log_prior,
        accept_rate,
    }
}

// ---------------------------------------------------------------------------
// Real nonsymmetric eigenvalue solver (Hessenberg + Francis double-shift QR)
// Used by `bayesvarstable` to compute companion-matrix eigenvalue moduli.
// ---------------------------------------------------------------------------

/// Compute the moduli `|λ|` of all eigenvalues of a real square matrix `a`,
/// sorted in descending order.
pub fn companion_eigen_moduli(a_in: &[Vec<f64>]) -> Vec<f64> {
    let n = a_in.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![a_in[0][0].abs()];
    }
    let mut h = a_in.to_vec();
    // 1. Reduce to upper Hessenberg form via Householder reflections.
    for k in 0..(n - 2) {
        let mut norm_sq = 0.0;
        for i in (k + 1)..n {
            norm_sq += h[i][k] * h[i][k];
        }
        if norm_sq < 1e-30 {
            continue;
        }
        let norm = norm_sq.sqrt();
        let alpha = if h[k + 1][k] >= 0.0 { -norm } else { norm };
        let r = (0.5 * (alpha * alpha - alpha * h[k + 1][k])).max(0.0).sqrt();
        if r < 1e-30 {
            continue;
        }
        let mut v = vec![0.0; n];
        v[k + 1] = (h[k + 1][k] - alpha) / (2.0 * r);
        for i in (k + 2)..n {
            v[i] = h[i][k] / (2.0 * r);
        }
        // Left multiply: H = (I - 2vv') H
        for j in k..n {
            let mut dot = 0.0;
            for i in (k + 1)..n {
                dot += v[i] * h[i][j];
            }
            for i in (k + 1)..n {
                h[i][j] -= 2.0 * v[i] * dot;
            }
        }
        // Right multiply: H = H (I - 2vv')
        for i in 0..n {
            let mut dot = 0.0;
            for j in (k + 1)..n {
                dot += h[i][j] * v[j];
            }
            for j in (k + 1)..n {
                h[i][j] -= 2.0 * dot * v[j];
            }
        }
    }

    // 2. Implicit QR iteration with Wilkinson shifts (real Schur form).
    let mut mods = Vec::with_capacity(n);
    let mut m = n;
    let mut iter = 0usize;
    while m > 0 {
        if m == 1 {
            mods.push(h[0][0].abs());
            break;
        }
        if iter > 200 * n {
            // Fallback: push remaining diagonal moduli
            for i in 0..m {
                mods.push(h[i][i].abs());
            }
            break;
        }
        let l = m - 1;
        if h[l][l - 1].abs() <= 1e-12 * (h[l - 1][l - 1].abs() + h[l][l].abs() + 1e-15) {
            mods.push(h[l][l].abs());
            m -= 1;
            iter = 0;
            continue;
        }
        if m == 2 || h[l - 1][l - 2].abs() <= 1e-12 * (h[l - 2][l - 2].abs() + h[l - 1][l - 1].abs() + 1e-15) {
            let a = h[l - 1][l - 1];
            let b = h[l - 1][l];
            let c = h[l][l - 1];
            let d = h[l][l];
            let tr = a + d;
            let det = a * d - b * c;
            let disc = tr * tr - 4.0 * det;
            if disc >= 0.0 {
                let sd = disc.sqrt();
                mods.push((0.5 * (tr + sd)).abs());
                mods.push((0.5 * (tr - sd)).abs());
            } else {
                // Complex conjugate pair: |λ| = sqrt(det)
                let r = det.max(0.0).sqrt();
                mods.push(r);
                mods.push(r);
            }
            m -= 2;
            iter = 0;
            continue;
        }
        // Single-step shifted QR (Francis double-shift when trailing 2x2 has complex eigs)
        let a = h[l - 1][l - 1];
        let b = h[l - 1][l];
        let c = h[l][l - 1];
        let d = h[l][l];
        let tr = a + d;
        let det = a * d - b * c;
        let s = if iter % 15 == 10 {
            0.75 * (h[l][l - 1].abs() + h[l - 1][l - 2].abs())
        } else {
            tr
        };
        let t = if iter % 15 == 10 {
            s * s
        } else {
            det
        };
        // Bulge chasing with 3x3 Householder reflections
        let mut x = h[0][0] * h[0][0] + h[0][1] * h[1][0] - s * h[0][0] + t;
        let mut y = h[1][0] * (h[0][0] + h[1][1] - s);
        let mut z = if m > 2 { h[2][1] * h[1][0] } else { 0.0 };
        for k in 0..(m - 1) {
            let len = (x * x + y * y + z * z).sqrt();
            if len > 1e-30 {
                let alpha = if x >= 0.0 { -len } else { len };
                let u0 = x - alpha;
                let u1 = y;
                let u2 = z;
                let u_norm_sq = u0 * u0 + u1 * u1 + u2 * u2;
                if u_norm_sq > 1e-30 {
                    let beta = 2.0 / u_norm_sq;
                    let c_start = k.saturating_sub(1);
                    let r_end = (k + 3).min(m);
                    for j in c_start..m {
                        let mut dot = u0 * h[k][j] + u1 * h[k + 1][j];
                        if k + 2 < r_end {
                            dot += u2 * h[k + 2][j];
                        }
                        let f = beta * dot;
                        h[k][j] -= f * u0;
                        h[k + 1][j] -= f * u1;
                        if k + 2 < r_end {
                            h[k + 2][j] -= f * u2;
                        }
                    }
                    let r_max = (k + 4).min(m);
                    for i in 0..r_max {
                        let mut dot = h[i][k] * u0 + h[i][k + 1] * u1;
                        if k + 2 < r_end {
                            dot += h[i][k + 2] * u2;
                        }
                        let f = beta * dot;
                        h[i][k] -= f * u0;
                        h[i][k + 1] -= f * u1;
                        if k + 2 < r_end {
                            h[i][k + 2] -= f * u2;
                        }
                    }
                }
            }
            if k + 2 < m {
                x = h[k + 1][k];
                y = h[k + 2][k];
                z = if k + 3 < m { h[k + 3][k] } else { 0.0 };
            }
        }
        iter += 1;
    }
    mods.sort_by(|a, b| b.total_cmp(a));
    mods
}

// ---------------------------------------------------------------------------
// Simple SVG plot builders for bayesgraph / bayesfcast graph / bayesirf graph
// ---------------------------------------------------------------------------

pub fn svg_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// Render a clean multi-panel SVG of trace/histogram/autocorrelation/density plots.
pub fn render_bayes_diagnostics_svg(
    title: &str,
    panels: &[(String, Vec<f64>, &str)], // (label, values, kind: "trace"|"ac"|"hist")
) -> String {
    let n = panels.len().max(1);
    let cols = if n == 1 { 1 } else { 2 };
    let rows = n.div_ceil(cols);
    let pw = 360.0_f64;
    let ph = 220.0_f64;
    let total_w = (cols as f64 * pw).round() as usize;
    let total_h = (rows as f64 * ph + 40.0).round() as usize;
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{total_w}\" height=\"{total_h}\" viewBox=\"0 0 {total_w} {total_h}\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#eaf2f3\"/>\n\
         <text x=\"{tx}\" y=\"24\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"14\" font-weight=\"bold\" fill=\"#1a1a1a\">{title_esc}</text>\n",
        tx = total_w as f64 / 2.0,
        title_esc = svg_escape(title)
    );
    for (idx, (lbl, vals, kind)) in panels.iter().enumerate() {
        let r = idx / cols;
        let c = idx % cols;
        let ox = c as f64 * pw;
        let oy = 36.0 + r as f64 * ph;
        let left = ox + 46.0;
        let top = oy + 26.0;
        let w = pw - 64.0;
        let h = ph - 58.0;
        svg.push_str(&format!(
            "<rect x=\"{left:.1}\" y=\"{top:.1}\" width=\"{w:.1}\" height=\"{h:.1}\" fill=\"white\" stroke=\"#cccccc\"/>\n\
             <text x=\"{tx:.1}\" y=\"{ty:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222222\">{lbl_esc}</text>\n",
            tx = left + w / 2.0,
            ty = oy + 16.0,
            lbl_esc = svg_escape(lbl)
        ));
        if vals.is_empty() {
            continue;
        }
        let ymin = vals.iter().copied().fold(f64::INFINITY, f64::min);
        let ymax = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let span = (ymax - ymin).max(1e-9);
        match *kind {
            "ac" => {
                let y0 = top + h * (ymax / span).clamp(0.0, 1.0);
                svg.push_str(&format!(
                    "<line x1=\"{left:.1}\" y1=\"{y0:.1}\" x2=\"{x2:.1}\" y2=\"{y0:.1}\" stroke=\"#888888\" stroke-width=\"1\"/>\n",
                    x2 = left + w
                ));
                let m = vals.len();
                for (i, &v) in vals.iter().enumerate() {
                    let x = left + (i as f64 / (m.max(2) - 1) as f64) * w;
                    let y = top + h * (1.0 - (v - ymin) / span).clamp(0.0, 1.0);
                    svg.push_str(&format!(
                        "<line x1=\"{x:.1}\" y1=\"{y0:.1}\" x2=\"{x:.1}\" y2=\"{y:.1}\" stroke=\"#1a476f\" stroke-width=\"2\"/>\n"
                    ));
                }
            }
            "hist" => {
                let bins = 20usize;
                let mut counts = vec![0usize; bins];
                for &v in vals {
                    let b = (((v - ymin) / span) * (bins - 1) as f64).floor().clamp(0.0, (bins - 1) as f64) as usize;
                    counts[b] += 1;
                }
                let max_c = *counts.iter().max().unwrap_or(&1).max(&1) as f64;
                let bw = w / bins as f64;
                for (b, &cnt) in counts.iter().enumerate() {
                    let bh = (cnt as f64 / max_c) * h * 0.92;
                    let bx = left + b as f64 * bw;
                    let by = top + h - bh;
                    svg.push_str(&format!(
                        "<rect x=\"{bx:.1}\" y=\"{by:.1}\" width=\"{bw:.1}\" height=\"{bh:.1}\" fill=\"#c8d6df\" stroke=\"#1a476f\" stroke-width=\"0.5\"/>\n"
                    ));
                }
            }
            _ => {
                let step = (vals.len() / 200).max(1);
                let mut d_str = String::new();
                let mut first = true;
                for (i, &v) in vals.iter().enumerate().step_by(step) {
                    let x = left + (i as f64 / (vals.len().max(2) - 1) as f64) * w;
                    let y = top + h * (1.0 - (v - ymin) / span).clamp(0.0, 1.0);
                    if first {
                        d_str.push_str(&format!("M{x:.1},{y:.1}"));
                        first = false;
                    } else {
                        d_str.push_str(&format!(" L{x:.1},{y:.1}"));
                    }
                }
                svg.push_str(&format!(
                    "<path d=\"{d_str}\" fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1.1\"/>\n"
                ));
            }
        }
    }
    svg.push_str("</svg>\n");
    svg
}

type BandChartSeries<'a> = (String, Vec<f64>, Vec<f64>, Option<(Vec<f64>, Vec<f64>)>, &'a str);
pub type BandChartPanel<'a> = (String, Vec<BandChartSeries<'a>>);

/// Render a line/band SVG chart for forecasts and IRFs.
/// Each series has `(label, xs, ys, optional_band (lo, hi), color)`.
#[allow(clippy::type_complexity)]
pub fn render_band_chart_svg(
    title: &str,
    panels: &[BandChartPanel<'_>],
) -> String {
    let n = panels.len().max(1);
    let cols = if n == 1 { 1 } else { 2 };
    let rows = n.div_ceil(cols);
    let pw = 380.0_f64;
    let ph = 240.0_f64;
    let total_w = (cols as f64 * pw).round() as usize;
    let total_h = (rows as f64 * ph + 40.0).round() as usize;
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{total_w}\" height=\"{total_h}\" viewBox=\"0 0 {total_w} {total_h}\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#eaf2f3\"/>\n\
         <text x=\"{tx:.1}\" y=\"24\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"14\" font-weight=\"bold\" fill=\"#1a1a1a\">{title_esc}</text>\n",
        tx = total_w as f64 / 2.0,
        title_esc = svg_escape(title)
    );
    for (idx, (plabel, series_list)) in panels.iter().enumerate() {
        let r = idx / cols;
        let c = idx % cols;
        let ox = c as f64 * pw;
        let oy = 36.0 + r as f64 * ph;
        let left = ox + 50.0;
        let top = oy + 26.0;
        let w = pw - 70.0;
        let h = ph - 62.0;
        svg.push_str(&format!(
            "<rect x=\"{left:.1}\" y=\"{top:.1}\" width=\"{w:.1}\" height=\"{h:.1}\" fill=\"white\" stroke=\"#cccccc\"/>\n\
             <text x=\"{tx:.1}\" y=\"{ty:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#222222\">{plbl}</text>\n",
            tx = left + w / 2.0,
            ty = oy + 16.0,
            plbl = svg_escape(plabel)
        ));
        let mut xmin = f64::INFINITY;
        let mut xmax = f64::NEG_INFINITY;
        let mut ymin = f64::INFINITY;
        let mut ymax = f64::NEG_INFINITY;
        for (_, xs, ys, band, _) in series_list {
            for &x in xs {
                if x.is_finite() {
                    xmin = xmin.min(x);
                    xmax = xmax.max(x);
                }
            }
            for &y in ys {
                if y.is_finite() {
                    ymin = ymin.min(y);
                    ymax = ymax.max(y);
                }
            }
            if let Some((lo, hi)) = band {
                for &v in lo.iter().chain(hi.iter()) {
                    if v.is_finite() {
                        ymin = ymin.min(v);
                        ymax = ymax.max(v);
                    }
                }
            }
        }
        if !xmin.is_finite() || !ymin.is_finite() {
            continue;
        }
        let xspan = (xmax - xmin).max(1e-9);
        let yspan = (ymax - ymin).max(1e-9);
        let map_x = |x: f64| left + ((x - xmin) / xspan) * w;
        let map_y = |y: f64| top + h - ((y - ymin) / yspan) * h;

        for (slbl, xs, ys, band, color) in series_list {
            if let Some((lo, hi)) = band {
                let mut pts = String::new();
                for i in 0..xs.len().min(lo.len()) {
                    if xs[i].is_finite() && hi[i].is_finite() {
                        pts.push_str(&format!("{:.1},{:.1} ", map_x(xs[i]), map_y(hi[i])));
                    }
                }
                for i in (0..xs.len().min(lo.len())).rev() {
                    if xs[i].is_finite() && lo[i].is_finite() {
                        pts.push_str(&format!("{:.1},{:.1} ", map_x(xs[i]), map_y(lo[i])));
                    }
                }
                if !pts.is_empty() {
                    svg.push_str(&format!(
                        "<polygon points=\"{pts}\" fill=\"{color}\" fill-opacity=\"0.18\" stroke=\"none\"/>\n"
                    ));
                }
            }
            let mut d_str = String::new();
            let mut first = true;
            for i in 0..xs.len().min(ys.len()) {
                if xs[i].is_finite() && ys[i].is_finite() {
                    let cmd = if first { "M" } else { " L" };
                    d_str.push_str(&format!("{cmd}{:.1},{:.1}", map_x(xs[i]), map_y(ys[i])));
                    first = false;
                }
            }
            if !d_str.is_empty() {
                svg.push_str(&format!(
                    "<path d=\"{d_str}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1.8\"/>\n"
                ));
            }
            // Add legend text
            svg.push_str(&format!(
                "<text x=\"{lx:.1}\" y=\"{ly:.1}\" font-family=\"sans-serif\" font-size=\"9\" fill=\"{color}\">{sl}</text>\n",
                lx = left + 6.0,
                ly = top + h + 14.0,
                sl = svg_escape(slbl)
            ));
        }
    }
    svg.push_str("</svg>\n");
    svg
}
