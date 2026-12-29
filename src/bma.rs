//! Core Bayesian Model Averaging (BMA) engine matching Stata 19 `[BMA]`.
//!
//! Implements Zellner's g-prior linear regression model enumeration and MC3
//! sampling, analytical and frequency PMPs/PIPs, posterior moments under
//! centering transformation, posterior coefficient sampling (`bmacoefsample`),
//! analytical and simulated predictions (`bmapredict`), log predictive scores
//! (`bmastats lps`), jointness measures (`bmastats jointness`), and SVG
//! renderers for `bmagraph`.

#![allow(clippy::needless_range_loop)]

use crate::rng::Mt64;
use std::collections::HashMap;
use std::f64::consts::PI;

// ---------------------------------------------------------------------------
// Formatting & special math helpers
// ---------------------------------------------------------------------------

/// Format a number in Stata `%9.0g`-like style, stripping leading `0` before `.`
/// for values strictly between `-1` and `1` (e.g., `0.7052859` -> `.7052859`).
pub fn fmt_stata_g(v: f64, sig: usize) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v == 0.0 || v.abs() < 1e-15 {
        return "0".to_string();
    }
    let abs = v.abs();
    if abs >= 10_f64.powi(sig.max(6) as i32) || (sig <= 5 && abs >= 1e5) || abs < 1e-4 {
        let prec = sig.saturating_sub(1).min(6);
        let s = format!("{v:.prec$e}");
        // Normalize exponent like e6 -> e+06
        if let Some((mant, exp)) = s.split_once('e') {
            let e_val = exp.parse::<i32>().unwrap_or(0);
            let m_trim = mant.trim_end_matches('0').trim_end_matches('.');
            return format!("{m_trim}e{e_val:+03}");
        }
        return s;
    }
    let int_digits = if abs >= 1.0 {
        abs.log10().floor() as usize + 1
    } else {
        0
    };
    let dec = sig.saturating_sub(int_digits).min(9);
    let raw = format!("{v:.dec$}");
    let trimmed = if raw.contains('.') {
        raw.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        raw
    };
    if let Some(rest) = trimmed.strip_prefix("0.") {
        format!(".{rest}")
    } else if let Some(rest) = trimmed.strip_prefix("-0.") {
        format!("-.{rest}")
    } else {
        trimmed
    }
}

/// Format integer with thousands commas (e.g., `10000` -> `10,000`).
pub fn fmt_commas_usize(n: usize) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, &b) in bytes.iter().enumerate() {
        if i > 0 && (bytes.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(b as char);
    }
    out
}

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

/// Log-density of location-scale Student-t distribution with `df` degrees of freedom.
pub fn student_t_logpdf(x: f64, df: f64, loc: f64, scale: f64) -> f64 {
    if scale <= 0.0 || !scale.is_finite() || df <= 0.0 || !x.is_finite() {
        return f64::NEG_INFINITY;
    }
    let z = (x - loc) / scale;
    ln_gamma(0.5 * (df + 1.0)) - ln_gamma(0.5 * df) - 0.5 * (df * PI).ln() - scale.ln()
        - 0.5 * (df + 1.0) * (1.0 + z * z / df).ln()
}

pub fn log_sum_exp(vals: &[f64]) -> f64 {
    let mx = vals
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(f64::NEG_INFINITY, f64::max);
    if !mx.is_finite() {
        return f64::NEG_INFINITY;
    }
    let s: f64 = vals
        .iter()
        .filter(|v| v.is_finite())
        .map(|&v| (v - mx).exp())
        .sum();
    mx + s.ln()
}

pub fn pearson_corr(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len().min(ys.len());
    if n < 2 {
        return 1.0;
    }
    let mx: f64 = xs[..n].iter().sum::<f64>() / n as f64;
    let my: f64 = ys[..n].iter().sum::<f64>() / n as f64;
    let mut num = 0.0;
    let mut dx = 0.0;
    let mut dy = 0.0;
    for i in 0..n {
        let a = xs[i] - mx;
        let b = ys[i] - my;
        num += a * b;
        dx += a * a;
        dy += b * b;
    }
    let den = (dx * dy).sqrt();
    if den <= 1e-30 {
        0.0
    } else {
        (num / den).clamp(-1.0, 1.0)
    }
}

// ---------------------------------------------------------------------------
// RNG helpers using Stata's Mt64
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

// ---------------------------------------------------------------------------
// Linear algebra (Cholesky / SPD inverse)
// ---------------------------------------------------------------------------

pub fn cholesky(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 1e-15 || !s.is_finite() {
                    return None;
                }
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some(l)
}

pub fn invert_spd(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let l = cholesky(a)?;
    let mut linv = vec![vec![0.0; n]; n];
    for i in 0..n {
        linv[i][i] = 1.0 / l[i][i];
        for j in 0..i {
            let mut s = 0.0;
            for k in j..i {
                s -= l[i][k] * linv[k][j];
            }
            linv[i][j] = s / l[i][i];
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

pub fn cholesky_jitter(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    if let Some(l) = cholesky(a) {
        return l;
    }
    let n = a.len();
    let mut jitter = 1e-10;
    for _ in 0..8 {
        let mut m = a.to_vec();
        for i in 0..n {
            m[i][i] += jitter;
        }
        if let Some(l) = cholesky(&m) {
            return l;
        }
        jitter *= 10.0;
    }
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        l[i][i] = a[i][i].abs().max(1e-10).sqrt();
    }
    l
}

// ---------------------------------------------------------------------------
// Summary statistics helpers for bayesstats summary after bmacoefsample
// ---------------------------------------------------------------------------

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

// ---------------------------------------------------------------------------
// Core BMA data structures
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub enum BmaModelPrior {
    BetaBinomial { a: f64, b: f64 },
    Uniform,
    Binomial { probs: Vec<f64> },
}

impl BmaModelPrior {
    pub fn log_prob(&self, mask: u128, p: usize, size: usize) -> f64 {
        match self {
            BmaModelPrior::Uniform => -(p as f64) * 2.0_f64.ln(),
            BmaModelPrior::BetaBinomial { a, b } => {
                let w = size as f64;
                let pf = p as f64;
                ln_gamma(a + b) - ln_gamma(*a) - ln_gamma(*b) + ln_gamma(a + w)
                    + ln_gamma(b + pf - w)
                    - ln_gamma(a + b + pf)
            }
            BmaModelPrior::Binomial { probs } => {
                let mut lp = 0.0;
                for k in 0..p {
                    let pk = probs.get(k).copied().unwrap_or(0.5).clamp(1e-12, 1.0 - 1e-12);
                    if (mask >> k) & 1 == 1 {
                        lp += pk.ln();
                    } else {
                        lp += (1.0 - pk).ln();
                    }
                }
                lp
            }
        }
    }

    pub fn prior_mean_size(&self, p: usize) -> f64 {
        match self {
            BmaModelPrior::Uniform => 0.5 * p as f64,
            BmaModelPrior::BetaBinomial { a, b } => (a / (a + b)) * p as f64,
            BmaModelPrior::Binomial { probs } => (0..p)
                .map(|k| probs.get(k).copied().unwrap_or(0.5))
                .sum(),
        }
    }

    pub fn label(&self) -> String {
        match self {
            BmaModelPrior::BetaBinomial { a, b } => {
                format!("Beta-binomial({}, {})", fmt_stata_g(*a, 6), fmt_stata_g(*b, 6))
            }
            BmaModelPrior::Uniform => "Uniform".to_string(),
            BmaModelPrior::Binomial { probs } => {
                if probs.is_empty() || probs.iter().all(|&x| (x - probs[0]).abs() < 1e-12) {
                    let q = probs.first().copied().unwrap_or(0.5);
                    format!("Binomial({})", fmt_stata_g(q, 6))
                } else {
                    "Binomial".to_string()
                }
            }
        }
    }

    pub fn is_default(&self) -> bool {
        matches!(self, BmaModelPrior::BetaBinomial { a, b } if (*a - 1.0).abs() < 1e-12 && (*b - 1.0).abs() < 1e-12)
    }
}

#[derive(Debug, Clone)]
pub enum BmaGPrior {
    Benchmark,
    Uip,
    Ric,
    SqrtN,
    Fixed(f64),
    Ebl,
}

impl BmaGPrior {
    pub fn resolve_g(&self, n: usize, p: usize) -> f64 {
        let nf = n as f64;
        let pf = p as f64;
        match *self {
            BmaGPrior::Benchmark => nf.max(pf * pf),
            BmaGPrior::Uip => nf,
            BmaGPrior::Ric => (pf * pf).max(1.0),
            BmaGPrior::SqrtN => nf.sqrt(),
            BmaGPrior::Fixed(g) => g,
            BmaGPrior::Ebl => 1.0,
        }
    }

    pub fn label(&self, g: f64) -> String {
        match self {
            BmaGPrior::Benchmark => format!("Benchmark, g = {}", fmt_commas_usize(g.round() as usize)),
            BmaGPrior::Uip => format!("UIP, g = {}", fmt_stata_g(g, 8)),
            BmaGPrior::Ric => format!("RIC, g = {}", fmt_stata_g(g, 8)),
            BmaGPrior::SqrtN => format!("sqrt(n), g = {}", fmt_stata_g(g, 8)),
            BmaGPrior::Fixed(_) => format!("Fixed, g = {}", fmt_stata_g(g, 8)),
            BmaGPrior::Ebl => "EBL".to_string(),
        }
    }

    pub fn is_default(&self) -> bool {
        matches!(self, BmaGPrior::Benchmark)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BmaHeredity {
    Strong,
    Weak,
    None,
}

impl BmaHeredity {
    pub fn label(self) -> &'static str {
        match self {
            BmaHeredity::Strong => "Strong",
            BmaHeredity::Weak => "Weak",
            BmaHeredity::None => "None",
        }
    }
}

#[derive(Debug, Clone)]
pub struct BmaPredictor {
    pub name: String,
    pub raw_var: String,
    pub factor_level: Option<i64>,
    pub raw_var2: Option<String>,
    pub factor_level2: Option<i64>,
    pub group_id: usize,
    pub always: bool,
    pub parents: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct BmaVisitedModel {
    pub mask: u128,
    pub size: usize,
    pub log_ml: f64,
    pub log_prior: f64,
    #[allow(dead_code)]
    pub freq_count: usize,
    pub pmp_a: f64,
    pub pmp_f: f64,
    #[allow(dead_code)]
    pub r2: f64,
    pub s2_delta: f64,
    pub g_used: f64,
    /// Included predictor indices in ascending order.
    pub inc: Vec<usize>,
    pub beta_ols: Vec<f64>,
    pub ztz_inv: Vec<Vec<f64>>,
}

#[derive(Debug, Clone)]
pub struct BmaCoefSamples {
    /// Each row has length `p + 3`: `[beta_0..beta_{p-1}, _cons, sigma2, g]`.
    pub draws: Vec<Vec<f64>>,
    pub mcmcsize: usize,
    pub filename: Option<String>,
}

#[derive(Debug, Clone)]
pub struct BmaResult {
    pub depvar: String,
    pub n_obs: usize,
    pub predictors: Vec<BmaPredictor>,
    pub x_means: Vec<f64>,
    pub y_mean: f64,
    #[allow(dead_code)]
    pub tss: f64,
    #[allow(dead_code)]
    pub ztz: Vec<Vec<f64>>,
    #[allow(dead_code)]
    pub zty: Vec<f64>,
    pub g_val: f64,
    pub g_prior: BmaGPrior,
    pub m_prior: BmaModelPrior,
    pub heredity: BmaHeredity,
    pub has_interactions: bool,
    pub is_sampling: bool,
    pub mcmcsize: usize,
    pub burnin: usize,
    pub thinning: usize,
    pub accept_rate: f64,
    pub samp_corr: f64,
    pub models: Vec<BmaVisitedModel>,
    pub k_models_all: f64,
    pub k_models_cpmp: usize,
    pub msize_mean_a: f64,
    pub msize_mean_f: Option<f64>,
    pub msize_mean_prior: f64,
    pub sigma2_mean: f64,
    /// Unconditional posterior means in original metric, length `p + 1` (`_cons` last).
    pub b_mean: Vec<f64>,
    /// Unconditional posterior SDs in original metric, length `p + 1`.
    pub b_sd: Vec<f64>,
    /// Unconditional posterior covariance matrix `(p + 1) x (p + 1)`.
    pub v_bma: Vec<Vec<f64>>,
    /// PIPs, length `p + 1` (`_cons` = 1.0).
    pub pips: Vec<f64>,
    pub model_filename: Option<String>,
    pub coef_samples: Option<BmaCoefSamples>,
    pub pipcutoff: f64,
    pub cmdline: String,
}

#[derive(Clone)]
struct EvalModel {
    log_ml: f64,
    log_prior: f64,
    r2: f64,
    s2_delta: f64,
    g_used: f64,
    size: usize,
    inc: Vec<usize>,
    beta_ols: Vec<f64>,
    ztz_inv: Vec<Vec<f64>>,
    singular: bool,
}

#[inline]
pub fn heredity_valid(mask: u128, predictors: &[BmaPredictor], heredity: BmaHeredity) -> bool {
    if heredity == BmaHeredity::None {
        return true;
    }
    for (k, pred) in predictors.iter().enumerate() {
        if pred.parents.is_empty() || ((mask >> k) & 1) == 0 {
            continue;
        }
        match heredity {
            BmaHeredity::Strong => {
                if !pred.parents.iter().all(|&pi| ((mask >> pi) & 1) == 1) {
                    return false;
                }
            }
            BmaHeredity::Weak => {
                if !pred.parents.iter().any(|&pi| ((mask >> pi) & 1) == 1) {
                    return false;
                }
            }
            BmaHeredity::None => {}
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn eval_submodel(
    mask: u128,
    n: usize,
    p: usize,
    tss: f64,
    ztz: &[Vec<f64>],
    zty: &[f64],
    g_fixed: f64,
    g_prior: &BmaGPrior,
    m_prior: &BmaModelPrior,
) -> EvalModel {
    let mut inc = Vec::new();
    for k in 0..p {
        if ((mask >> k) & 1) == 1 {
            inc.push(k);
        }
    }
    let pj = inc.len();
    let log_prior = m_prior.log_prob(mask, p, pj);
    if pj == 0 {
        let g_use = match g_prior {
            BmaGPrior::Ebl => 1.0,
            _ => g_fixed,
        };
        return EvalModel {
            log_ml: 0.0,
            log_prior,
            r2: 0.0,
            s2_delta: tss,
            g_used: g_use,
            size: 0,
            inc,
            beta_ols: Vec::new(),
            ztz_inv: Vec::new(),
            singular: false,
        };
    }

    let mut sub = vec![vec![0.0; pj]; pj];
    let mut rhs = vec![0.0; pj];
    for (a, &ia) in inc.iter().enumerate() {
        rhs[a] = zty[ia];
        for (b, &ib) in inc.iter().enumerate() {
            sub[a][b] = ztz[ia][ib];
        }
    }
    let Some(inv) = invert_spd(&sub) else {
        return EvalModel {
            log_ml: f64::NEG_INFINITY,
            log_prior,
            r2: 0.0,
            s2_delta: tss,
            g_used: g_fixed,
            size: pj,
            inc,
            beta_ols: Vec::new(),
            ztz_inv: Vec::new(),
            singular: true,
        };
    };
    let mut beta_ols = vec![0.0; pj];
    let mut ess = 0.0;
    for a in 0..pj {
        let mut s = 0.0;
        for b in 0..pj {
            s += inv[a][b] * rhs[b];
        }
        beta_ols[a] = s;
        ess += s * rhs[a];
    }
    let r2 = if tss > 0.0 {
        (ess / tss).clamp(0.0, 1.0 - 1e-15)
    } else {
        0.0
    };
    let rss = (tss * (1.0 - r2)).max(0.0);
    let nf = n as f64;
    let pjf = pj as f64;
    let g_use = match g_prior {
        BmaGPrior::Ebl => {
            let denom = pjf * (1.0 - r2).max(1e-15);
            let f_stat = ((nf - 1.0 - pjf).max(0.0) * r2) / denom;
            (f_stat - 1.0).max(0.0)
        }
        _ => g_fixed,
    };
    let delta = g_use / (1.0 + g_use);
    let s2_delta = delta * rss + (1.0 - delta) * tss;
    // Eq. (2) in [BMA] bmaregress Methods and formulas (dropping shared TSS constant)
    let log_ml = 0.5 * (nf - pjf - 1.0) * (1.0 + g_use).ln()
        - 0.5 * (nf - 1.0) * (1.0 + g_use * (1.0 - r2)).max(1e-300).ln();

    EvalModel {
        log_ml,
        log_prior,
        r2,
        s2_delta,
        g_used: g_use,
        size: pj,
        inc,
        beta_ols,
        ztz_inv: inv,
        singular: false,
    }
}

#[derive(Debug, Clone)]
pub struct BmaFitOptions {
    pub m_prior: BmaModelPrior,
    pub g_prior: BmaGPrior,
    pub heredity: BmaHeredity,
    pub has_interactions: bool,
    pub force_sampling: bool,
    pub force_enumeration: bool,
    pub mcmcsize: usize,
    pub burnin: usize,
    pub thinning: usize,
    pub seed: u64,
    pub pipcutoff: f64,
}

pub fn fit_bma(
    depvar: &str,
    predictors: Vec<BmaPredictor>,
    x_cols: &[Vec<f64>],
    y: &[f64],
    opts: &BmaFitOptions,
    cmdline: &str,
) -> Result<BmaResult, String> {
    let n = y.len();
    let p = predictors.len();
    if n < 4 {
        return Err("insufficient observations for bmaregress".to_string());
    }
    if p > 120 {
        return Err("bmaregress supports at most 120 expanded predictors".to_string());
    }
    let nf = n as f64;
    let y_mean: f64 = y.iter().sum::<f64>() / nf;
    let mut tss = 0.0;
    for &yi in y {
        let d = yi - y_mean;
        tss += d * d;
    }
    let mut x_means = vec![0.0; p];
    for k in 0..p {
        x_means[k] = x_cols[k].iter().sum::<f64>() / nf;
    }
    let mut ztz = vec![vec![0.0; p]; p];
    let mut zty = vec![0.0; p];
    for i in 0..n {
        let dy = y[i] - y_mean;
        for j in 0..p {
            let zj = x_cols[j][i] - x_means[j];
            zty[j] += zj * dy;
            for k in 0..=j {
                let zk = x_cols[k][i] - x_means[k];
                ztz[j][k] += zj * zk;
            }
        }
    }
    for j in 0..p {
        for k in 0..j {
            ztz[k][j] = ztz[j][k];
        }
    }

    let g_val = opts.g_prior.resolve_g(n, p);
    let use_sampling = if opts.force_sampling {
        true
    } else if opts.force_enumeration {
        false
    } else {
        p > 12
    };
    let k_models_all = 2.0_f64.powi(p as i32);

    let (mut models, accept_rate, samp_corr) = if !use_sampling {
        let total = 1usize << p;
        let mut out = Vec::with_capacity(total);
        for m in 0..total {
            let mask = m as u128;
            if !heredity_valid(mask, &predictors, opts.heredity) {
                continue;
            }
            let ev = eval_submodel(mask, n, p, tss, &ztz, &zty, g_val, &opts.g_prior, &opts.m_prior);
            if ev.singular {
                continue;
            }
            out.push(BmaVisitedModel {
                mask,
                size: ev.size,
                log_ml: ev.log_ml,
                log_prior: ev.log_prior,
                freq_count: 0,
                pmp_a: 0.0,
                pmp_f: 0.0,
                r2: ev.r2,
                s2_delta: ev.s2_delta,
                g_used: ev.g_used,
                inc: ev.inc,
                beta_ols: ev.beta_ols,
                ztz_inv: ev.ztz_inv,
            });
        }
        (out, 1.0, 1.0)
    } else {
        let mut rng = Mt64::new(opts.seed);
        let mut cache: HashMap<u128, EvalModel> = HashMap::new();
        let mut freqs: HashMap<u128, usize> = HashMap::new();

        // Draw initial model from model prior (respecting heredity).
        let q_init = match &opts.m_prior {
            BmaModelPrior::BetaBinomial { a, b } => rng_beta(&mut rng, *a, *b),
            BmaModelPrior::Uniform => 0.5,
            BmaModelPrior::Binomial { probs } => {
                if probs.is_empty() { 0.5 } else { probs[0] }
            }
        };
        let mut cur_mask = 0u128;
        for (k, pred) in predictors.iter().enumerate() {
            if pred.parents.is_empty() {
                let pk = match &opts.m_prior {
                    BmaModelPrior::Binomial { probs } => probs.get(k).copied().unwrap_or(0.5),
                    _ => q_init,
                };
                if rng_uniform(&mut rng) < pk {
                    cur_mask |= 1u128 << k;
                }
            }
        }
        for (k, pred) in predictors.iter().enumerate() {
            if !pred.parents.is_empty() {
                let trial = cur_mask | (1u128 << k);
                if heredity_valid(trial, &predictors, opts.heredity) && rng_uniform(&mut rng) < q_init {
                    cur_mask = trial;
                }
            }
        }
        let mut cur_ev = eval_submodel(
            cur_mask, n, p, tss, &ztz, &zty, g_val, &opts.g_prior, &opts.m_prior,
        );
        if cur_ev.singular {
            cur_mask = 0u128;
            cur_ev = eval_submodel(0, n, p, tss, &ztz, &zty, g_val, &opts.g_prior, &opts.m_prior);
        }
        let mut cur_lp = cur_ev.log_ml + cur_ev.log_prior;
        cache.insert(cur_mask, cur_ev);

        let total_iters = opts.burnin + opts.mcmcsize * opts.thinning;
        let mut samp_acc = 0usize;
        let mut samp_tot = 0usize;
        for it in 0..total_iters {
            let in_burn = it < opts.burnin;
            let idx = ((rng_uniform(&mut rng) * p as f64) as usize).min(p - 1);
            let prop_mask = cur_mask ^ (1u128 << idx);
            if !in_burn {
                samp_tot += 1;
            }
            if heredity_valid(prop_mask, &predictors, opts.heredity) {
                let prop_ev = cache.entry(prop_mask).or_insert_with(|| {
                    eval_submodel(
                        prop_mask, n, p, tss, &ztz, &zty, g_val, &opts.g_prior, &opts.m_prior,
                    )
                });
                if !prop_ev.singular {
                    let prop_lp = prop_ev.log_ml + prop_ev.log_prior;
                    let diff = prop_lp - cur_lp;
                    if diff >= 0.0 || rng_uniform(&mut rng).ln() < diff {
                        cur_mask = prop_mask;
                        cur_lp = prop_lp;
                        if !in_burn {
                            samp_acc += 1;
                        }
                    }
                }
            }
            if !in_burn && (it - opts.burnin).is_multiple_of(opts.thinning) {
                *freqs.entry(cur_mask).or_insert(0) += 1;
            }
        }
        let mut out = Vec::with_capacity(freqs.len());
        for (mask, cnt) in freqs {
            if let Some(ev) = cache.remove(&mask) {
                out.push(BmaVisitedModel {
                    mask,
                    size: ev.size,
                    log_ml: ev.log_ml,
                    log_prior: ev.log_prior,
                    freq_count: cnt,
                    pmp_a: 0.0,
                    pmp_f: cnt as f64 / opts.mcmcsize.max(1) as f64,
                    r2: ev.r2,
                    s2_delta: ev.s2_delta,
                    g_used: ev.g_used,
                    inc: ev.inc,
                    beta_ols: ev.beta_ols,
                    ztz_inv: ev.ztz_inv,
                });
            }
        }
        let ar = samp_acc as f64 / samp_tot.max(1) as f64;
        (out, ar, 0.0)
    };

    if models.is_empty() {
        return Err("no valid models found for bmaregress".to_string());
    }

    // Normalize analytical PMPs using log-sum-exp.
    let lps: Vec<f64> = models.iter().map(|m| m.log_ml + m.log_prior).collect();
    let lse = log_sum_exp(&lps);
    for (m, &lp) in models.iter_mut().zip(lps.iter()) {
        m.pmp_a = (lp - lse).exp();
    }
    models.sort_by(|a, b| b.pmp_a.total_cmp(&a.pmp_a).then_with(|| a.size.cmp(&b.size)));

    let samp_corr = if use_sampling {
        let pa: Vec<f64> = models.iter().map(|m| m.pmp_a).collect();
        let pf: Vec<f64> = models.iter().map(|m| m.pmp_f).collect();
        pearson_corr(&pa, &pf)
    } else {
        samp_corr
    };

    // CPMP >= 0.9 model count.
    let mut cum = 0.0;
    let mut k_models_cpmp = models.len();
    for (i, m) in models.iter().enumerate() {
        cum += m.pmp_a;
        if cum >= 0.9 - 1e-12 {
            k_models_cpmp = i + 1;
            break;
        }
    }

    // PIPs, mean model size, sigma2, and centered -> uncentered moments (Eqs. 11–13).
    let mut pips = vec![0.0; p + 1];
    pips[p] = 1.0; // _cons always included
    let mut msize_mean_a = 0.0;
    let mut msize_mean_f_acc = 0.0;
    let mut sigma2_mean = 0.0;
    let mut mu_c = vec![0.0; p + 1];
    mu_c[p] = y_mean;
    let mut second_c = vec![vec![0.0; p + 1]; p + 1];
    let denom_s2 = (n as f64 - 3.0).max(1.0);

    for m in &models {
        let w = m.pmp_a;
        msize_mean_a += w * m.size as f64;
        if use_sampling {
            msize_mean_f_acc += m.pmp_f * m.size as f64;
        }
        let s2_m = m.s2_delta / denom_s2;
        sigma2_mean += w * s2_m;
        let delta = m.g_used / (1.0 + m.g_used);

        // Conditional intercept moments (orthogonal to Z)
        second_c[p][p] += w * (s2_m / nf + y_mean * y_mean);

        for (a, &ia) in m.inc.iter().enumerate() {
            pips[ia] += w;
            let ma = delta * m.beta_ols[a];
            mu_c[ia] += w * ma;
            for (b, &ib) in m.inc.iter().enumerate() {
                let mb = delta * m.beta_ols[b];
                let cov_ab = s2_m * delta * m.ztz_inv[a][b];
                second_c[ia][ib] += w * (cov_ab + ma * mb);
            }
            second_c[ia][p] += w * ma * y_mean;
            second_c[p][ia] += w * ma * y_mean;
        }
    }

    let mut var_c = vec![vec![0.0; p + 1]; p + 1];
    for j in 0..=p {
        for k in 0..=p {
            var_c[j][k] = second_c[j][k] - mu_c[j] * mu_c[k];
        }
    }

    // Transform back to uncentered parameterization: A = [I_p 0; -x_mean' 1]
    let mut b_mean = mu_c.clone();
    let mut cons_shift = 0.0;
    for j in 0..p {
        cons_shift -= x_means[j] * mu_c[j];
    }
    b_mean[p] = mu_c[p] + cons_shift;

    // V_bma = A * var_c * A'
    let mut v_bma = vec![vec![0.0; p + 1]; p + 1];
    for j in 0..p {
        for k in 0..p {
            v_bma[j][k] = var_c[j][k];
        }
    }
    for j in 0..p {
        let mut s = var_c[j][p];
        for k in 0..p {
            s -= var_c[j][k] * x_means[k];
        }
        v_bma[j][p] = s;
        v_bma[p][j] = s;
    }
    let mut vp = var_c[p][p];
    for j in 0..p {
        vp -= 2.0 * x_means[j] * var_c[j][p];
        for k in 0..p {
            vp += x_means[j] * var_c[j][k] * x_means[k];
        }
    }
    v_bma[p][p] = vp.max(0.0);

    let b_sd: Vec<f64> = (0..=p).map(|j| v_bma[j][j].max(0.0).sqrt()).collect();
    let msize_mean_prior = opts.m_prior.prior_mean_size(p);

    Ok(BmaResult {
        depvar: depvar.to_string(),
        n_obs: n,
        predictors,
        x_means,
        y_mean,
        tss,
        ztz,
        zty,
        g_val,
        g_prior: opts.g_prior.clone(),
        m_prior: opts.m_prior.clone(),
        heredity: opts.heredity,
        has_interactions: opts.has_interactions,
        is_sampling: use_sampling,
        mcmcsize: if use_sampling { opts.mcmcsize } else { 0 },
        burnin: if use_sampling { opts.burnin } else { 0 },
        thinning: if use_sampling { opts.thinning } else { 1 },
        accept_rate,
        samp_corr,
        models,
        k_models_all,
        k_models_cpmp,
        msize_mean_a,
        msize_mean_f: if use_sampling { Some(msize_mean_f_acc) } else { None },
        msize_mean_prior,
        sigma2_mean,
        b_mean,
        b_sd,
        v_bma,
        pips,
        model_filename: None,
        coef_samples: None,
        pipcutoff: opts.pipcutoff,
        cmdline: cmdline.to_string(),
    })
}

/// Sample coefficients from exact posterior conditional on visited models (`bmacoefsample`).
pub fn draw_coef_samples(res: &BmaResult, mcmcsize: usize, seed: u64) -> BmaCoefSamples {
    let mut rng = Mt64::new(seed);
    let p = res.predictors.len();
    let n = res.n_obs as f64;
    let nf = n;

    // Build CDF over analytical PMPs
    let mut cdf = Vec::with_capacity(res.models.len());
    let mut acc = 0.0;
    for m in &res.models {
        acc += m.pmp_a;
        cdf.push(acc);
    }
    if let Some(last) = cdf.last_mut() {
        *last = 1.0;
    }

    // Precompute Cholesky of (Z_j'Z_j)^-1 for each model
    let chols: Vec<Vec<Vec<f64>>> = res
        .models
        .iter()
        .map(|m| cholesky_jitter(&m.ztz_inv))
        .collect();

    let shape = 0.5 * (n - 1.0);
    let mut draws = Vec::with_capacity(mcmcsize);
    for _ in 0..mcmcsize {
        let u = rng_uniform(&mut rng);
        let mi = cdf.partition_point(|&c| c < u).min(res.models.len() - 1);
        let m = &res.models[mi];
        let sigma2 = rng_inv_gamma(&mut rng, shape, 0.5 * m.s2_delta);
        let sigma = sigma2.max(1e-30).sqrt();
        let delta = m.g_used / (1.0 + m.g_used);

        let mut row = vec![0.0; p + 3];
        // Draw centered intercept
        let alpha_c = res.y_mean + (sigma / nf.sqrt()) * rng_normal(&mut rng);
        // Draw included betas
        let pj = m.inc.len();
        if pj > 0 {
            let z: Vec<f64> = (0..pj).map(|_| rng_normal(&mut rng)).collect();
            let sd_mult = sigma * delta.sqrt();
            let l = &chols[mi];
            for a in 0..pj {
                let mut step = 0.0;
                for b in 0..=a {
                    step += l[a][b] * z[b];
                }
                row[m.inc[a]] = delta * m.beta_ols[a] + sd_mult * step;
            }
        }
        // Transform intercept back to uncentered metric
        let mut shift = 0.0;
        for j in 0..p {
            shift -= res.x_means[j] * row[j];
        }
        row[p] = alpha_c + shift;
        row[p + 1] = sigma2;
        row[p + 2] = m.g_used;
        draws.push(row);
    }

    BmaCoefSamples {
        draws,
        mcmcsize,
        filename: None,
    }
}

// ---------------------------------------------------------------------------
// SVG plot renderers for bmagraph
// ---------------------------------------------------------------------------

fn svg_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// Render posterior coefficient density plot (mixture of Student-t + spike at 0).
pub fn render_bma_coefdensity_svg(
    res: &BmaResult,
    indices: &[usize],
    lcolor: &str,
) -> String {
    let k = indices.len().max(1);
    let cols = if k <= 1 { 1 } else if k <= 4 { 2 } else { 3 };
    let rows = k.div_ceil(cols);
    let pw = 360.0;
    let ph = 240.0;
    let w = pw * cols as f64;
    let h = ph * rows as f64;
    let df = (res.n_obs as f64 - 1.0).max(2.0);
    let color = if lcolor.is_empty() { "#1a476f" } else { lcolor };

    let mut out = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
<rect width="{w}" height="{h}" fill="#ffffff"/>"##
    );
    for (pi, &idx) in indices.iter().enumerate() {
        let cx = (pi % cols) as f64 * pw;
        let cy = (pi / cols) as f64 * ph;
        let ml = 46.0;
        let mr = 16.0;
        let mt = 28.0;
        let mb = 36.0;
        let plot_w = pw - ml - mr;
        let plot_h = ph - mt - mb;
        let mean = res.b_mean[idx];
        let sd = res.b_sd[idx].max(1e-6);
        let lo = (mean - 3.5 * sd).min(-0.5 * sd);
        let hi = (mean + 3.5 * sd).max(0.5 * sd);
        let pip = res.pips[idx];
        let p0 = (1.0 - pip).clamp(0.0, 1.0);
        let ng = 80usize;
        let mut xs = Vec::with_capacity(ng);
        let mut ys = Vec::with_capacity(ng);
        for gi in 0..ng {
            let x = lo + (hi - lo) * (gi as f64 / (ng - 1) as f64);
            let mut dens = 0.0;
            for m in &res.models {
                if let Some(pos) = m.inc.iter().position(|&v| v == idx) {
                    let delta = m.g_used / (1.0 + m.g_used);
                    let loc = delta * m.beta_ols[pos];
                    let sc = (m.s2_delta * delta * m.ztz_inv[pos][pos] / df).max(1e-18).sqrt();
                    dens += m.pmp_a * student_t_logpdf(x, df, loc, sc).exp();
                }
            }
            xs.push(x);
            ys.push(dens);
        }
        let max_y = ys.iter().copied().fold(0.0_f64, f64::max).max(1e-9) * 1.1;
        let x0 = cx + ml;
        let y0 = cy + mt;
        let label = if idx < res.predictors.len() {
            res.predictors[idx].name.as_str()
        } else {
            "_cons"
        };
        out.push_str(&format!(
            r##"<text x="{}" y="{}" text-anchor="middle" font-family="sans-serif" font-size="12" fill="#222">{}</text>"##,
            x0 + plot_w / 2.0,
            cy + 18.0,
            svg_escape(label)
        ));
        out.push_str(&format!(
            r##"<rect x="{x0}" y="{y0}" width="{plot_w}" height="{plot_h}" fill="none" stroke="#888" stroke-width="1"/>"##
        ));
        let mut d_path = String::new();
        for gi in 0..ng {
            let px = x0 + ((xs[gi] - lo) / (hi - lo)) * plot_w;
            let py = y0 + plot_h - (ys[gi] / max_y) * plot_h;
            if gi == 0 {
                d_path.push_str(&format!("M{px:.1},{py:.1}"));
            } else {
                d_path.push_str(&format!("L{px:.1},{py:.1}"));
            }
        }
        out.push_str(&format!(
            r#"<path d="{d_path}" fill="none" stroke="{}" stroke-width="1.8"/>"#,
            svg_escape(color)
        ));
        if p0 > 0.001 && lo <= 0.0 && hi >= 0.0 {
            let zx = x0 + ((0.0 - lo) / (hi - lo)) * plot_w;
            let zh = (p0 * plot_h * 0.9).min(plot_h);
            out.push_str(&format!(
                r##"<line x1="{zx:.1}" y1="{:.1}" x2="{zx:.1}" y2="{:.1}" stroke="#90353b" stroke-width="2.5"/>"##,
                y0 + plot_h,
                y0 + plot_h - zh
            ));
        }
    }
    out.push_str("</svg>");
    out
}

/// Render model-size distribution plot (prior vs analytical [and frequency if sampled]).
pub fn render_bma_msize_svg(res: &BmaResult) -> String {
    let p = res.predictors.len();
    let w = 640.0;
    let h = 400.0;
    let (ml, mr, mt, mb) = (60.0, 30.0, 44.0, 56.0);
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let mut p_prior = vec![0.0; p + 1];
    let mut p_anal = vec![0.0; p + 1];
    let mut p_freq = vec![0.0; p + 1];
    for m in &res.models {
        if m.size <= p {
            p_anal[m.size] += m.pmp_a;
            if res.is_sampling {
                p_freq[m.size] += m.pmp_f;
            }
        }
    }
    // Binomial / Beta-binomial prior probability by model size
    for s in 0..=p {
        let log_comb = ln_gamma(p as f64 + 1.0) - ln_gamma(s as f64 + 1.0) - ln_gamma((p - s) as f64 + 1.0);
        let lp = match &res.m_prior {
            BmaModelPrior::Uniform => log_comb - (p as f64) * 2.0_f64.ln(),
            BmaModelPrior::BetaBinomial { a, b } => {
                log_comb + ln_gamma(a + b) - ln_gamma(*a) - ln_gamma(*b) + ln_gamma(a + s as f64)
                    + ln_gamma(b + (p - s) as f64)
                    - ln_gamma(a + b + p as f64)
            }
            BmaModelPrior::Binomial { probs } => {
                let q = probs.first().copied().unwrap_or(0.5).clamp(1e-12, 1.0 - 1e-12);
                log_comb + s as f64 * q.ln() + (p - s) as f64 * (1.0 - q).ln()
            }
        };
        p_prior[s] = lp.exp();
    }
    let max_y = p_prior
        .iter()
        .chain(p_anal.iter())
        .chain(p_freq.iter())
        .copied()
        .fold(0.0_f64, f64::max)
        .max(0.05)
        * 1.15;

    let mut out = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
<rect width="{w}" height="{h}" fill="#ffffff"/>
<text x="{}" y="24" text-anchor="middle" font-family="sans-serif" font-size="14" fill="#222">Model-size distribution ({})</text>
<rect x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="none" stroke="#888"/>"##,
        w / 2.0,
        if res.is_sampling { "MC3 sampling" } else { "enumeration" }
    );
    let draw_line = |vals: &[f64], color: &str, dash: &str| -> String {
        let mut d = String::new();
        for (i, &v) in vals.iter().enumerate() {
            let x = ml + (i as f64 / p.max(1) as f64) * pw;
            let y = mt + ph - (v / max_y) * ph;
            if i == 0 {
                d.push_str(&format!("M{x:.1},{y:.1}"));
            } else {
                d.push_str(&format!("L{x:.1},{y:.1}"));
            }
        }
        format!(r#"<path d="{d}" fill="none" stroke="{color}" stroke-width="2" {dash}/>"#)
    };
    out.push_str(&draw_line(&p_prior, "#888888", r#"stroke-dasharray="4,3""#));
    out.push_str(&draw_line(&p_anal, "#1a476f", ""));
    if res.is_sampling {
        out.push_str(&draw_line(&p_freq, "#90353b", r#"stroke-dasharray="6,2""#));
    }
    out.push_str("</svg>");
    out
}

/// Render analytical vs frequency PMP or cumulative CPMP chart.
pub fn render_bma_pmp_svg(res: &BmaResult, cumulative: bool) -> String {
    let k = res.models.len().min(100);
    let w = 640.0;
    let h = 400.0;
    let (ml, mr, mt, mb) = (60.0, 30.0, 44.0, 56.0);
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let mut ya = Vec::with_capacity(k);
    let mut yf = Vec::with_capacity(k);
    let (mut ca, mut cf) = (0.0, 0.0);
    for m in &res.models[..k] {
        if cumulative {
            ca += m.pmp_a;
            cf += m.pmp_f;
            ya.push(ca);
            yf.push(cf);
        } else {
            ya.push(m.pmp_a);
            yf.push(m.pmp_f);
        }
    }
    let max_y = ya.iter().chain(yf.iter()).copied().fold(0.0_f64, f64::max).max(0.05) * 1.1;
    let title = if cumulative {
        "Cumulative posterior model probabilities (CPMP)"
    } else {
        "Posterior model probabilities (PMP)"
    };
    let mut out = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
<rect width="{w}" height="{h}" fill="#ffffff"/>
<text x="{}" y="24" text-anchor="middle" font-family="sans-serif" font-size="14" fill="#222">{title}</text>
<rect x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="none" stroke="#888"/>"##,
        w / 2.0
    );
    let mut da = String::new();
    let mut df_path = String::new();
    for i in 0..k {
        let x = ml + (i as f64 / k.saturating_sub(1).max(1) as f64) * pw;
        let py_a = mt + ph - (ya[i] / max_y) * ph;
        let py_f = mt + ph - (yf[i] / max_y) * ph;
        if i == 0 {
            da.push_str(&format!("M{x:.1},{py_a:.1}"));
            df_path.push_str(&format!("M{x:.1},{py_f:.1}"));
        } else {
            da.push_str(&format!("L{x:.1},{py_a:.1}"));
            df_path.push_str(&format!("L{x:.1},{py_f:.1}"));
        }
    }
    out.push_str(&format!(r##"<path d="{da}" fill="none" stroke="#1a476f" stroke-width="2"/>"##));
    if res.is_sampling {
        out.push_str(&format!(
            r##"<path d="{df_path}" fill="none" stroke="#90353b" stroke-width="1.8" stroke-dasharray="5,3"/>"##
        ));
    }
    out.push_str("</svg>");
    out
}

/// Render variable-inclusion map across top models.
pub fn render_bma_varmap_svg(
    res: &BmaResult,
    top_k: Option<usize>,
    equalwidths: bool,
    pipcutoff: f64,
) -> String {
    let mut var_idxs: Vec<usize> = (0..res.predictors.len())
        .filter(|&k| res.pips[k] >= pipcutoff)
        .collect();
    var_idxs.sort_by(|&a, &b| res.pips[b].total_cmp(&res.pips[a]));
    if var_idxs.is_empty() {
        var_idxs = (0..res.predictors.len()).collect();
    }
    let m_take = top_k.unwrap_or(res.models.len()).min(res.models.len()).max(1);
    let models = &res.models[..m_take];
    let w = 680.0;
    let h = 420.0;
    let (ml, mr, mt, mb) = (110.0, 20.0, 44.0, 46.0);
    let pw = w - ml - mr;
    let ph = h - mt - mb;
    let row_h = ph / var_idxs.len().max(1) as f64;
    let total_pmp: f64 = models.iter().map(|m| m.pmp_a).sum::<f64>().max(1e-12);

    let mut out = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
<rect width="{w}" height="{h}" fill="#ffffff"/>
<text x="{}" y="24" text-anchor="middle" font-family="sans-serif" font-size="14" fill="#222">Variable-inclusion map (top {m_take}, {})</text>"##,
        w / 2.0,
        if equalwidths { "equal widths" } else { "PMP widths" }
    );
    let mut x_cur = ml;
    for m in models {
        let cw = if equalwidths {
            pw / m_take as f64
        } else {
            (m.pmp_a / total_pmp) * pw
        };
        for (ri, &vi) in var_idxs.iter().enumerate() {
            let y_cur = mt + ri as f64 * row_h;
            let fill = if let Some(pos) = m.inc.iter().position(|&v| v == vi) {
                if m.beta_ols[pos] >= 0.0 {
                    "#1a476f"
                } else {
                    "#90353b"
                }
            } else {
                "#f2f2f2"
            };
            out.push_str(&format!(
                r##"<rect x="{x_cur:.2}" y="{y_cur:.2}" width="{cw:.2}" height="{row_h:.2}" fill="{fill}" stroke="#ddd" stroke-width="0.4"/>"##
            ));
        }
        x_cur += cw;
    }
    for (ri, &vi) in var_idxs.iter().enumerate() {
        let y_mid = mt + (ri as f64 + 0.5) * row_h + 4.0;
        out.push_str(&format!(
            r##"<text x="{}" y="{y_mid:.1}" text-anchor="end" font-family="sans-serif" font-size="11" fill="#222">{}</text>"##,
            ml - 6.0,
            svg_escape(&res.predictors[vi].name)
        ));
    }
    out.push_str("</svg>");
    out
}
