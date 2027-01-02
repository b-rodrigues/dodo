#![allow(clippy::needless_range_loop)]
//! Pure numerical engines for Stata 19 `[XT]` nonlinear panel models:
//! - Population-averaged GEE (`xtgee`, `xtprobit, pa`, `xtlogit, pa`, `xtcloglog, pa`)
//! - Random-effects binary MLE via 1D Gauss-Hermite quadrature (`xtprobit`, `xtlogit`, `xtcloglog`)
//! - Random-effects ordered MLE via 1D Gauss-Hermite quadrature (`xtologit`, `xtoprobit`)
//! - Exact Krailo-Pike conditional scores for fixed-effects logit (`xtlogit, fe`)

use std::f64::consts::PI;

use crate::regression::{
    chi2_sf, invert_matrix, normal_cdf, sandwich_matrix, solve_linear_system,
};
use crate::xt::{gh_rule, log_sum_exp, IntMethod};

// ---------------------------------------------------------------------------
// Tail-safe special functions
// ---------------------------------------------------------------------------

/// Standard normal density `phi(x)`.
#[inline]
pub fn normal_pdf(x: f64) -> f64 {
    (-0.5 * x * x).exp() / (2.0 * PI).sqrt()
}

/// Log standard normal density `ln phi(x)`.
#[inline]
pub fn normal_log_pdf(x: f64) -> f64 {
    -0.5 * x * x - 0.5 * (2.0 * PI).ln()
}

/// Tail-safe inverse Mills ratio `lambda(z) = phi(z) / Phi(z)` and `ln Phi(z)`.
/// Uses Laplace continued fraction for `z < -5.0` so extreme negative tails
/// never underflow to `0 / 0`.
pub fn normal_log_cdf_and_mills(z: f64) -> (f64, f64) {
    if z >= -5.0 {
        let p = normal_cdf(z).max(1e-300);
        let lp = p.ln();
        let mills = (normal_log_pdf(z) - lp).exp();
        (lp, mills)
    } else {
        // Upper tail continued fraction for erfcx(|z|/sqrt(2)) = sqrt(2/pi) / mills(z)
        // Standard Laplace CF for mills(z) = phi(z)/Phi(z) = |z| + 1/(|z| + 2/(|z| + 3/(...)))
        let az = -z;
        let mut cf = az;
        for k in (1..=30).rev() {
            cf = az + (k as f64) / cf;
        }
        let mills = cf;
        // ln Phi(z) = ln phi(z) - ln mills(z)
        let lp = normal_log_pdf(z) - mills.ln();
        (lp, mills)
    }
}

/// Numerically stable logistic sigmoid `1 / (1 + exp(-x))`.
#[inline]
pub fn logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

/// Numerically stable `ln(logistic(x))`.
#[inline]
pub fn log_logistic(x: f64) -> f64 {
    if x >= 0.0 {
        -(-x).exp().ln_1p()
    } else {
        x - x.exp().ln_1p()
    }
}

/// Inverse standard normal CDF (Acklam's rational approximation, accurate to ~1.15e-9).
pub fn inv_normal_cdf(p: f64) -> f64 {
    let p = p.clamp(1e-12, 1.0 - 1e-12);
    const A: [f64; 6] = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-3,
        -3.223_964_580_411_365e-1,
        -2.400_758_277_161_838,
        -2.549_732_539_343_734,
        4.374_664_141_464_968,
        2.938_163_982_698_783,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-3,
        3.224_671_290_700_398e-1,
        2.445_134_137_142_996,
        3.754_408_661_907_416,
    ];
    const P_LOW: f64 = 0.02425;
    const P_HIGH: f64 = 1.0 - P_LOW;
    if p < P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= P_HIGH {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    }
}

/// Cholesky-based positive-definiteness test for a symmetric matrix.
fn is_pos_def(m: &[Vec<f64>]) -> bool {
    let n = m.len();
    let mut l = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = m[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s.partial_cmp(&1e-12) != Some(std::cmp::Ordering::Greater) {
                    return false;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    true
}

/// Invert a symmetric matrix with progressive ridge fallback if nearly singular.
fn safe_invert_sym(m: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    if let Ok(inv) = invert_matrix(m) {
        return Ok(inv);
    }
    let p = m.len();
    let mut scale = 0.0_f64;
    for (i, row) in m.iter().enumerate() {
        scale = scale.max(row[i].abs());
    }
    let base = scale.max(1.0);
    let mut lam = 1e-10 * base;
    for _ in 0..10 {
        let mut mr = m.to_vec();
        for (i, row) in mr.iter_mut().enumerate().take(p) {
            row[i] += lam;
        }
        if let Ok(inv) = invert_matrix(&mr) {
            return Ok(inv);
        }
        lam *= 10.0;
    }
    Err("matrix inversion failed (singular Hessian)".to_string())
}

/// Solve `A x = b` with optional Levenberg-Marquardt damping if `A` is singular.
fn solve_pd_step(neg_h: &[Vec<f64>], grad: &[f64]) -> Vec<f64> {
    let p = grad.len();
    if let Ok(step) = solve_linear_system(neg_h, grad) {
        let dir: f64 = step.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        if dir > 0.0 && dir.is_finite() && step.iter().all(|v| v.is_finite()) {
            return step;
        }
    }
    let max_diag = neg_h
        .iter()
        .enumerate()
        .map(|(i, r)| r[i].abs())
        .fold(1.0_f64, f64::max);
    let mut lam = 1e-6 * max_diag;
    for _ in 0..14 {
        let mut a = neg_h.to_vec();
        for (i, row) in a.iter_mut().enumerate().take(p) {
            row[i] = row[i].max(0.0) + lam;
        }
        if let Ok(step) = solve_linear_system(&a, grad) {
            let dir: f64 = step.iter().zip(grad.iter()).map(|(u, v)| u * v).sum();
            if dir > 0.0 && dir.is_finite() && step.iter().all(|v| v.is_finite()) {
                return step;
            }
        }
        lam *= 10.0;
    }
    // Steepest ascent fallback
    let gnorm = grad.iter().map(|g| g * g).sum::<f64>().sqrt().max(1.0);
    grad.iter().map(|g| g / gnorm).collect()
}

/// Wald chi2 test of `beta[idxs] = 0`.
fn wald_chi2_subset(beta: &[f64], vcov: &[Vec<f64>], idxs: &[usize]) -> (f64, usize) {
    let df = idxs.len();
    if df == 0 {
        return (0.0, 0);
    }
    let mut vsub = vec![vec![0.0; df]; df];
    let mut bsub = Vec::with_capacity(df);
    for (a, &ia) in idxs.iter().enumerate() {
        bsub.push(beta[ia]);
        for (b, &ib) in idxs.iter().enumerate() {
            vsub[a][b] = vcov[ia][ib];
        }
    }
    let Ok(vinv) = invert_matrix(&vsub) else {
        return (0.0, df);
    };
    let mut q = 0.0;
    for a in 0..df {
        for b in 0..df {
            q += bsub[a] * vinv[a][b] * bsub[b];
        }
    }
    (q.max(0.0), df)
}

// ---------------------------------------------------------------------------
// 1. Generalized Estimating Equations (GEE) engine
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum GeeFamily {
    Gaussian,
    Binomial,
    Poisson,
    Gamma,
    IGaussian,
    NBinomial(f64),
}

impl GeeFamily {
    pub fn e_name(self) -> &'static str {
        match self {
            Self::Gaussian => "gaussian",
            Self::Binomial => "binomial",
            Self::Poisson => "poisson",
            Self::Gamma => "gamma",
            Self::IGaussian => "igaussian",
            Self::NBinomial(_) => "nbinomial",
        }
    }

    pub fn display_name(self) -> &'static str {
        match self {
            Self::Gaussian => "Gaussian",
            Self::Binomial => "Binomial",
            Self::Poisson => "Poisson",
            Self::Gamma => "Gamma",
            Self::IGaussian => "Inverse Gaussian",
            Self::NBinomial(_) => "Negative binomial",
        }
    }

    pub fn default_link(self) -> GeeLink {
        match self {
            Self::Gaussian => GeeLink::Identity,
            Self::Binomial => GeeLink::Logit,
            Self::Poisson | Self::NBinomial(_) => GeeLink::Log,
            Self::Gamma => GeeLink::Reciprocal,
            Self::IGaussian => GeeLink::Power(-2.0),
        }
    }

    pub fn is_fixed_scale_by_default(self) -> bool {
        matches!(self, Self::Binomial | Self::Poisson | Self::NBinomial(_))
    }

    fn var_fn(self, mu: f64) -> f64 {
        match self {
            Self::Gaussian => 1.0,
            Self::Binomial => (mu * (1.0 - mu)).max(1e-12),
            Self::Poisson => mu.max(1e-12),
            Self::Gamma => (mu * mu).max(1e-12),
            Self::IGaussian => (mu * mu * mu).max(1e-12),
            Self::NBinomial(k) => (mu + k * mu * mu).max(1e-12),
        }
    }

    fn obs_deviance(self, y: f64, mu: f64) -> f64 {
        match self {
            Self::Gaussian => (y - mu) * (y - mu),
            Self::Binomial => {
                let mc = mu.clamp(1e-15, 1.0 - 1e-15);
                let mut d = 0.0;
                if y > 0.0 {
                    d += y * (y / mc).ln();
                }
                if y < 1.0 {
                    d += (1.0 - y) * ((1.0 - y) / (1.0 - mc)).ln();
                }
                2.0 * d
            }
            Self::Poisson => {
                let mc = mu.max(1e-15);
                let t1 = if y > 0.0 { y * (y / mc).ln() } else { 0.0 };
                2.0 * (t1 - (y - mc))
            }
            Self::Gamma => {
                let mc = mu.max(1e-15);
                let yc = y.max(1e-15);
                2.0 * (-(yc / mc).ln() + (yc - mc) / mc)
            }
            Self::IGaussian => {
                let mc = mu.max(1e-15);
                let yc = y.max(1e-15);
                ((yc - mc) * (yc - mc)) / (yc * mc * mc)
            }
            Self::NBinomial(k) => {
                let mc = mu.max(1e-15);
                let t1 = if y > 0.0 { y * (y / mc).ln() } else { 0.0 };
                let r = 1.0 / k.max(1e-12);
                2.0 * (t1 - (y + r) * ((y + r) / (mc + r)).ln())
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum GeeLink {
    Identity,
    Logit,
    Probit,
    Cloglog,
    Log,
    Reciprocal,
    Power(f64),
}

impl GeeLink {
    pub fn e_name(self) -> &'static str {
        match self {
            Self::Identity => "identity",
            Self::Logit => "logit",
            Self::Probit => "probit",
            Self::Cloglog => "cloglog",
            Self::Log => "log",
            Self::Reciprocal => "reciprocal",
            Self::Power(_) => "power",
        }
    }

    pub fn display_name(self) -> &'static str {
        match self {
            Self::Identity => "Identity",
            Self::Logit => "Logit",
            Self::Probit => "Probit",
            Self::Cloglog => "Complementary log-log",
            Self::Log => "Log",
            Self::Reciprocal => "Reciprocal",
            Self::Power(_) => "Power",
        }
    }

    pub fn inv_link(self, eta: f64) -> f64 {
        match self {
            Self::Identity => eta,
            Self::Logit => logistic(eta.clamp(-35.0, 35.0)),
            Self::Probit => normal_cdf(eta.clamp(-12.0, 12.0)),
            Self::Cloglog => {
                let lam = eta.clamp(-35.0, 3.6).exp();
                -(-lam).exp_m1()
            }
            Self::Log => eta.clamp(-35.0, 35.0).exp(),
            Self::Reciprocal => {
                if eta.abs() < 1e-12 {
                    1e12_f64.copysign(eta)
                } else {
                    1.0 / eta
                }
            }
            Self::Power(p) => {
                if p.abs() < 1e-12 {
                    eta.clamp(-35.0, 35.0).exp()
                } else {
                    eta.max(1e-12).powf(1.0 / p)
                }
            }
        }
    }

    pub fn dmu_deta(self, eta: f64, mu: f64) -> f64 {
        match self {
            Self::Identity => 1.0,
            Self::Logit => (mu * (1.0 - mu)).max(1e-15),
            Self::Probit => normal_pdf(eta.clamp(-12.0, 12.0)).max(1e-15),
            Self::Cloglog => {
                let lam = eta.clamp(-35.0, 3.6).exp();
                (lam * (1.0 - mu)).max(1e-15)
            }
            Self::Log => mu.max(1e-15),
            Self::Reciprocal => -(mu * mu),
            Self::Power(p) => {
                if p.abs() < 1e-12 {
                    mu.max(1e-15)
                } else {
                    (1.0 / p) * eta.max(1e-12).powf(1.0 / p - 1.0)
                }
            }
        }
    }
}

/// True when `(family, link)` is the canonical GLM link (used for `"Robust"` vs `"Semirobust"`).
pub fn is_canonical_link(fam: GeeFamily, link: GeeLink) -> bool {
    matches!(
        (fam, link),
        (GeeFamily::Gaussian, GeeLink::Identity)
            | (GeeFamily::Binomial, GeeLink::Logit)
            | (GeeFamily::Poisson, GeeLink::Log)
            | (GeeFamily::Gamma, GeeLink::Reciprocal)
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum GeeCorr {
    Independent,
    Exchangeable,
    Unstructured,
    Ar(usize),
    Stationary(usize),
    Nonstationary(usize),
}

impl GeeCorr {
    pub fn e_name(self) -> String {
        match self {
            Self::Independent => "independent".to_string(),
            Self::Exchangeable => "exchangeable".to_string(),
            Self::Unstructured => "unstructured".to_string(),
            Self::Ar(k) => format!("AR {k}"),
            Self::Stationary(k) => format!("stationary {k}"),
            Self::Nonstationary(k) => format!("nonstationary {k}"),
        }
    }

    pub fn display_name(self) -> String {
        match self {
            Self::Independent => "independent".to_string(),
            Self::Exchangeable => "exchangeable".to_string(),
            Self::Unstructured => "unstructured".to_string(),
            Self::Ar(k) => format!("AR({k})"),
            Self::Stationary(k) => format!("stationary({k})"),
            Self::Nonstationary(k) => format!("nonstationary({k})"),
        }
    }

    pub fn uses_time_var(self) -> bool {
        !matches!(self, Self::Independent | Self::Exchangeable)
    }
}

#[derive(Debug, Clone, Copy)]
pub enum GeeScaleOpt {
    Default,
    X2,
    Dev,
    Fixed(f64),
}

#[derive(Debug, Clone)]
pub struct GeeInput {
    pub y: Vec<f64>,
    pub x: Vec<Vec<f64>>,
    pub offset: Vec<f64>,
    pub panel_keys: Vec<usize>,
    pub time_vals: Vec<f64>,
    pub family: GeeFamily,
    pub link: GeeLink,
    pub corr: GeeCorr,
    pub nmp: bool,
    pub scale_opt: GeeScaleOpt,
    pub robust: bool,
    pub panel_cluster_ids: Option<Vec<usize>>,
    pub n_clusters: usize,
    pub rgf: bool,
    pub max_iter: usize,
    pub tol: f64,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct GeeResult {
    pub beta: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub v_modelbased: Vec<Vec<f64>>,
    pub ses: Vec<f64>,
    pub corr_mat: Vec<Vec<f64>>,
    pub alpha: f64,
    pub phi: f64,
    pub pearson_chi2: f64,
    pub df_pear: usize,
    pub deviance: f64,
    pub dispers: f64,
    pub chi2_dis: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub n_obs: usize,
    pub n_groups: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub n_iter: usize,
    pub final_tol: f64,
    pub iter_log: Vec<(usize, f64)>,
}

/// Fit a GEE population-averaged model matching Stata 19 `[XT] xtgee`.
#[allow(clippy::needless_range_loop)]
pub fn fit_xtgee_engine(inp: &GeeInput, k_x: usize) -> Result<GeeResult, String> {
    let n_obs = inp.y.len();
    let p = if n_obs > 0 { inp.x[0].len() } else { 0 };
    if n_obs < p || p == 0 {
        return Err("insufficient observations".to_string());
    }

    // Group rows by panel key preserving sorted panel order
    let max_pk = inp.panel_keys.iter().copied().max().unwrap_or(0);
    let mut raw_panels: Vec<Vec<usize>> = vec![Vec::new(); max_pk + 1];
    for (i, &pk) in inp.panel_keys.iter().enumerate() {
        raw_panels[pk].push(i);
    }
    let mut panels: Vec<Vec<usize>> = raw_panels.into_iter().filter(|g| !g.is_empty()).collect();
    for grp in &mut panels {
        grp.sort_by(|&a, &b| inp.time_vals[a].total_cmp(&inp.time_vals[b]));
    }
    let n_groups = panels.len();
    let g_min = panels.iter().map(|g| g.len()).min().unwrap_or(0);
    let g_max = panels.iter().map(|g| g.len()).max().unwrap_or(0);
    let g_avg = (n_obs as f64) / (n_groups.max(1) as f64);

    // Map each observation to its time slot 0..r_dim for time-indexed correlation structures
    let mut unique_t: Vec<f64> = Vec::new();
    let (r_dim, t_slot): (usize, Vec<usize>) = if inp.corr.uses_time_var() {
        let mut ts: Vec<f64> = inp.time_vals.clone();
        ts.sort_by(|a, b| a.total_cmp(b));
        for v in ts {
            if unique_t.is_empty() || (v - *unique_t.last().unwrap()).abs() > 1e-12 {
                unique_t.push(v);
            }
        }
        let dim = unique_t.len().max(1);
        let slots: Vec<usize> = inp
            .time_vals
            .iter()
            .map(|&v| {
                unique_t
                    .iter()
                    .position(|&u| (u - v).abs() <= 1e-12)
                    .unwrap_or(0)
            })
            .collect();
        (dim, slots)
    } else {
        let mut slots = vec![0usize; n_obs];
        for grp in &panels {
            for (loc, &obs) in grp.iter().enumerate() {
                slots[obs] = loc;
            }
        }
        (g_max.max(1), slots)
    };

    // Warm-start with independent GLM Fisher scoring
    let mut beta = vec![0.0_f64; p];
    let has_cons = k_x < p;
    if has_cons {
        let mean_y = inp.y.iter().sum::<f64>() / (n_obs as f64);
        let mean_off = inp.offset.iter().sum::<f64>() / (n_obs as f64);
        let init_c = match inp.link {
            GeeLink::Identity => mean_y - mean_off,
            GeeLink::Logit => {
                let mp = mean_y.clamp(1e-4, 1.0 - 1e-4);
                (mp / (1.0 - mp)).ln() - mean_off
            }
            GeeLink::Probit => {
                let mp = mean_y.clamp(1e-4, 1.0 - 1e-4);
                inv_normal_cdf(mp) - mean_off
            }
            GeeLink::Cloglog => {
                let mp = mean_y.clamp(1e-4, 1.0 - 1e-4);
                (-(1.0 - mp).ln()).ln() - mean_off
            }
            GeeLink::Log => mean_y.max(1e-4).ln() - mean_off,
            GeeLink::Reciprocal => 1.0 / mean_y.max(1e-4) - mean_off,
            GeeLink::Power(pw) => {
                if pw.abs() < 1e-12 {
                    mean_y.max(1e-4).ln() - mean_off
                } else {
                    mean_y.max(1e-4).powf(pw) - mean_off
                }
            }
        };
        if init_c.is_finite() {
            beta[p - 1] = init_c;
        }
    }
    for _ in 0..25 {
        let mut h = vec![vec![0.0; p]; p];
        let mut g = vec![0.0; p];
        for i in 0..n_obs {
            let mut eta = inp.offset[i];
            for j in 0..p {
                eta += inp.x[i][j] * beta[j];
            }
            let mu = inp.link.inv_link(eta);
            let dm = inp.link.dmu_deta(eta, mu);
            let v = inp.family.var_fn(mu);
            let wt = dm * dm / v;
            let sc = (inp.y[i] - mu) * dm / v;
            for a in 0..p {
                let xa = inp.x[i][a];
                g[a] += sc * xa;
                for b in a..p {
                    h[a][b] += wt * xa * inp.x[i][b];
                }
            }
        }
        for a in 0..p {
            for b in 0..a {
                h[a][b] = h[b][a];
            }
        }
        let Ok(delta) = solve_linear_system(&h, &g) else {
            break;
        };
        let mut max_d = 0.0_f64;
        for j in 0..p {
            beta[j] += delta[j];
            max_d = max_d.max(delta[j].abs());
        }
        if max_d < 1e-10 {
            break;
        }
    }

    let df_pear = if inp.nmp {
        n_obs.saturating_sub(p).max(1)
    } else {
        n_obs.max(1)
    };

    let mut r_mat = vec![vec![0.0_f64; r_dim]; r_dim];
    for i in 0..r_dim {
        r_mat[i][i] = 1.0;
    }
    let mut alpha_corr = 0.0_f64;
    let mut r_all = vec![0.0_f64; n_obs];
    let mut dm_all = vec![0.0_f64; n_obs];
    let mut sv_all = vec![0.0_f64; n_obs];
    let mut mu_all = vec![0.0_f64; n_obs];
    let mut pearson_chi2 = 0.0_f64;
    let mut bread = vec![vec![0.0_f64; p]; p];
    let mut meat = vec![vec![0.0_f64; p]; p];
    let mut iter_log: Vec<(usize, f64)> = Vec::new();
    let mut final_tol = 0.0_f64;
    let mut n_iter = 0usize;

    let nmp_dp = if inp.nmp { p as f64 } else { 0.0 };
    let max_it = inp.max_iter.max(1);
    let mut converged = false;

    for it in 1..=max_it + 1 {
        let mut sq_sum = 0.0_f64;
        for i in 0..n_obs {
            let mut eta = inp.offset[i];
            for j in 0..p {
                eta += inp.x[i][j] * beta[j];
            }
            let mu = inp.link.inv_link(eta);
            let dm = inp.link.dmu_deta(eta, mu);
            let sv = inp.family.var_fn(mu).sqrt();
            let r = (inp.y[i] - mu) / sv;
            mu_all[i] = mu;
            r_all[i] = r;
            dm_all[i] = dm;
            sv_all[i] = sv;
            sq_sum += r * r;
        }
        pearson_chi2 = sq_sum;
        let phi_r = (sq_sum / (df_pear as f64)).max(1e-12);

        // Estimate working correlation matrix R
        for row in &mut r_mat {
            row.fill(0.0);
        }
        for i in 0..r_dim {
            r_mat[i][i] = 1.0;
        }
        match inp.corr {
            GeeCorr::Independent => {
                alpha_corr = 0.0;
            }
            GeeCorr::Exchangeable => {
                let mut num = 0.0_f64;
                let mut den = 0.0_f64;
                for grp in &panels {
                    let ni = grp.len();
                    if ni < 2 {
                        continue;
                    }
                    let mut sr = 0.0;
                    let mut sr2 = 0.0;
                    for &obs in grp {
                        let ri = r_all[obs];
                        sr += ri;
                        sr2 += ri * ri;
                    }
                    num += sr * sr - sr2;
                    den += (ni * (ni - 1)) as f64;
                }
                alpha_corr = if den > 0.0 {
                    (num / (phi_r * (den - 2.0 * nmp_dp).max(1.0))).clamp(-1.0 / ((g_max as f64 - 1.0).max(1.0)) + 1e-6, 0.999)
                } else {
                    0.0
                };
                for i in 0..r_dim {
                    for j in 0..r_dim {
                        if i != j {
                            r_mat[i][j] = alpha_corr;
                        }
                    }
                }
            }
            GeeCorr::Unstructured => {
                let mut s_mat = vec![vec![0.0_f64; r_dim]; r_dim];
                let mut c_mat = vec![vec![0usize; r_dim]; r_dim];
                for grp in &panels {
                    let ni = grp.len();
                    for a in 0..ni {
                        let oa = grp[a];
                        let sa = t_slot[oa];
                        let ra = r_all[oa];
                        for b in (a + 1)..ni {
                            let ob = grp[b];
                            let sb = t_slot[ob];
                            let prod = ra * r_all[ob];
                            s_mat[sa][sb] += prod;
                            s_mat[sb][sa] += prod;
                            c_mat[sa][sb] += 1;
                            c_mat[sb][sa] += 1;
                        }
                    }
                }
                for a in 0..r_dim {
                    for b in (a + 1)..r_dim {
                        let val = if c_mat[a][b] > 0 {
                            (s_mat[a][b] / (((c_mat[a][b] as f64) - nmp_dp).max(1.0) * phi_r)).clamp(-0.999, 0.999)
                        } else {
                            0.0
                        };
                        r_mat[a][b] = val;
                        r_mat[b][a] = val;
                    }
                }
                alpha_corr = if r_dim > 1 { r_mat[1][0] } else { 0.0 };
            }
            GeeCorr::Ar(lag) => {
                let m_ord = lag.max(1).min(r_dim.saturating_sub(1).max(1));
                let mut r_hat = vec![0.0_f64; r_dim.max(m_ord + 1)];
                r_hat[0] = 1.0;
                for d in 1..=m_ord {
                    let mut num = 0.0_f64;
                    let mut den = 0.0_f64;
                    for grp in &panels {
                        let ni = grp.len();
                        for a in 0..ni {
                            for b in (a + 1)..ni {
                                if t_slot[grp[b]].abs_diff(t_slot[grp[a]]) == d {
                                    num += r_all[grp[a]] * r_all[grp[b]];
                                    den += 1.0;
                                }
                            }
                        }
                    }
                    r_hat[d] = if den > 0.0 {
                        (num / (phi_r * (den - nmp_dp).max(1.0))).clamp(-0.99, 0.99)
                    } else {
                        0.0
                    };
                }
                if m_ord == 1 {
                    alpha_corr = r_hat[1];
                    for d in 1..r_dim {
                        r_hat[d] = alpha_corr.powi(d as i32);
                    }
                } else {
                    let mut yw = vec![vec![0.0_f64; m_ord]; m_ord];
                    for i in 0..m_ord {
                        for j in 0..m_ord {
                            yw[i][j] = r_hat[i.abs_diff(j)];
                        }
                    }
                    let phi_ar = solve_linear_system(&yw, &r_hat[1..=m_ord])
                        .unwrap_or_else(|_| vec![0.0; m_ord]);
                    for d in (m_ord + 1)..r_dim {
                        let mut s = 0.0;
                        for j in 1..=m_ord {
                            s += phi_ar[j - 1] * r_hat[d - j];
                        }
                        r_hat[d] = s.clamp(-0.99, 0.99);
                    }
                    alpha_corr = r_hat[1];
                }
                for a in 0..r_dim {
                    for b in (a + 1)..r_dim {
                        let v = r_hat[b - a];
                        r_mat[a][b] = v;
                        r_mat[b][a] = v;
                    }
                }
            }
            GeeCorr::Stationary(g_lag) => {
                let mut nums = vec![0.0_f64; g_lag + 1];
                let mut dens = vec![0.0_f64; g_lag + 1];
                for grp in &panels {
                    let ni = grp.len();
                    for a in 0..ni {
                        for b in (a + 1)..ni {
                            let d = t_slot[grp[b]].abs_diff(t_slot[grp[a]]);
                            if d >= 1 && d <= g_lag {
                                nums[d] += r_all[grp[a]] * r_all[grp[b]];
                                dens[d] += 1.0;
                            }
                        }
                    }
                }
                for a in 0..r_dim {
                    for b in (a + 1)..r_dim {
                        let d = b - a;
                        let v = if d <= g_lag && dens[d] > 0.0 {
                            (nums[d] / ((dens[d] - nmp_dp).max(1.0) * phi_r)).clamp(-0.99, 0.99)
                        } else {
                            0.0
                        };
                        r_mat[a][b] = v;
                        r_mat[b][a] = v;
                    }
                }
                alpha_corr = if r_dim > 1 { r_mat[1][0] } else { 0.0 };
            }
            GeeCorr::Nonstationary(g_lag) => {
                let mut s_mat = vec![vec![0.0_f64; r_dim]; r_dim];
                let mut c_mat = vec![vec![0usize; r_dim]; r_dim];
                for grp in &panels {
                    let ni = grp.len();
                    for a in 0..ni {
                        let sa = t_slot[grp[a]];
                        for b in (a + 1)..ni {
                            let sb = t_slot[grp[b]];
                            if sa.abs_diff(sb) <= g_lag {
                                let prod = r_all[grp[a]] * r_all[grp[b]];
                                s_mat[sa][sb] += prod;
                                s_mat[sb][sa] += prod;
                                c_mat[sa][sb] += 1;
                                c_mat[sb][sa] += 1;
                            }
                        }
                    }
                }
                for a in 0..r_dim {
                    for b in (a + 1)..r_dim {
                        let v = if b - a <= g_lag && c_mat[a][b] > 0 {
                            (s_mat[a][b] / (((c_mat[a][b] as f64) - nmp_dp).max(1.0) * phi_r)).clamp(-0.99, 0.99)
                        } else {
                            0.0
                        };
                        r_mat[a][b] = v;
                        r_mat[b][a] = v;
                    }
                }
                alpha_corr = if r_dim > 1 { r_mat[1][0] } else { 0.0 };
            }
        }

        // Accumulate H = sum D_i' R_i^{-1} D_i, g = sum D_i' R_i^{-1} r_i, M = sum g_i g_i'
        let mut h = vec![vec![0.0_f64; p]; p];
        let mut g = vec![0.0_f64; p];
        for row in &mut meat {
            row.fill(0.0);
        }

        let mut c_scores = inp
            .panel_cluster_ids
            .as_ref()
            .map(|_| vec![vec![0.0_f64; p]; inp.n_clusters.max(1)]);
        for (pi, grp) in panels.iter().enumerate() {
            let ni = grp.len();
            let mut rg = vec![0.0_f64; ni];
            let mut dg = vec![vec![0.0_f64; p]; ni];
            for (loc, &obs) in grp.iter().enumerate() {
                rg[loc] = r_all[obs];
                let fac = dm_all[obs] / sv_all[obs];
                for j in 0..p {
                    dg[loc][j] = fac * inp.x[obs][j];
                }
            }
            let mut gi = vec![0.0_f64; p];
            match inp.corr {
                GeeCorr::Independent => {
                    for k in 0..ni {
                        for j in 0..p {
                            gi[j] += dg[k][j] * rg[k];
                        }
                    }
                    for a in 0..p {
                        for b in a..p {
                            let mut dot = 0.0;
                            for k in 0..ni {
                                dot += dg[k][a] * dg[k][b];
                            }
                            h[a][b] += dot;
                        }
                    }
                }
                GeeCorr::Exchangeable if ni > 1 && alpha_corr.abs() > 1e-12 => {
                    let c1 = 1.0 / (1.0 - alpha_corr);
                    let c2 = alpha_corr / (1.0 + (ni as f64 - 1.0) * alpha_corr);
                    let sum_r: f64 = rg.iter().sum();
                    let mut cs_d = vec![0.0_f64; p];
                    for k in 0..ni {
                        let rinv_rk = c1 * (rg[k] - c2 * sum_r);
                        for j in 0..p {
                            let dkj = dg[k][j];
                            gi[j] += dkj * rinv_rk;
                            cs_d[j] += dkj;
                        }
                    }
                    for a in 0..p {
                        for b in a..p {
                            let mut dot = 0.0;
                            for k in 0..ni {
                                dot += dg[k][a] * dg[k][b];
                            }
                            h[a][b] += c1 * (dot - c2 * cs_d[a] * cs_d[b]);
                        }
                    }
                }
                GeeCorr::Exchangeable => {
                    for k in 0..ni {
                        for j in 0..p {
                            gi[j] += dg[k][j] * rg[k];
                        }
                    }
                    for a in 0..p {
                        for b in a..p {
                            let mut dot = 0.0;
                            for k in 0..ni {
                                dot += dg[k][a] * dg[k][b];
                            }
                            h[a][b] += dot;
                        }
                    }
                }
                _ => {
                    // Build submatrix R_i indexed by each obs's time slot
                    let mut ri_mat = vec![vec![0.0_f64; ni]; ni];
                    for a in 0..ni {
                        let sa = t_slot[grp[a]];
                        for b in 0..ni {
                            let sb = t_slot[grp[b]];
                            ri_mat[a][b] = r_mat[sa][sb];
                        }
                    }
                    if !is_pos_def(&ri_mat) {
                        return Err(crate::errors::rc_err(
                            459,
                            "working correlation matrix not positive definite; convergence not achieved",
                        ));
                    }
                    let rinv_r = match solve_linear_system(&ri_mat, &rg) {
                        Ok(v) => v,
                        Err(_) => {
                            let inv_ri = safe_invert_sym(&ri_mat)?;
                            let mut v = vec![0.0; ni];
                            for a in 0..ni {
                                for b in 0..ni {
                                    v[a] += inv_ri[a][b] * rg[b];
                                }
                            }
                            v
                        }
                    };
                    for k in 0..ni {
                        for j in 0..p {
                            gi[j] += dg[k][j] * rinv_r[k];
                        }
                    }
                    let rinv_ri_opt = safe_invert_sym(&ri_mat).ok();
                    if let Some(inv_ri) = rinv_ri_opt {
                        // Compute R_i^{-1} D_i once per panel
                        let mut rd = vec![vec![0.0_f64; p]; ni];
                        for a in 0..ni {
                            for b in 0..ni {
                                let w = inv_ri[a][b];
                                for j in 0..p {
                                    rd[a][j] += w * dg[b][j];
                                }
                            }
                        }
                        for a in 0..p {
                            for b in a..p {
                                let mut s = 0.0;
                                for k in 0..ni {
                                    s += dg[k][a] * rd[k][b];
                                }
                                h[a][b] += s;
                            }
                        }
                    } else {
                        return Err(crate::errors::rc_err(
                            459,
                            "working correlation matrix not positive definite; convergence not achieved",
                        ));
                    }
                }
            }
            for a in 0..p {
                g[a] += gi[a];
                if let (Some(cids), Some(cs)) = (&inp.panel_cluster_ids, &mut c_scores) {
                    cs[cids[pi]][a] += gi[a];
                } else {
                    for b in a..p {
                        meat[a][b] += gi[a] * gi[b];
                    }
                }
            }
        }
        if let Some(cs) = c_scores {
            for row_s in &cs {
                for a in 0..p {
                    for b in a..p {
                        meat[a][b] += row_s[a] * row_s[b];
                    }
                }
            }
        }
        for a in 0..p {
            for b in 0..a {
                h[a][b] = h[b][a];
                meat[a][b] = meat[b][a];
            }
        }
        bread = safe_invert_sym(&h)?;
        if converged || it > max_it {
            break;
        }
        let delta = solve_linear_system(&h, &g).unwrap_or_else(|_| vec![0.0; p]);
        let mut max_rel = 0.0_f64;
        for j in 0..p {
            beta[j] += delta[j];
            let rel = delta[j].abs() / (beta[j].abs() + 1e-3);
            max_rel = max_rel.max(rel);
        }
        n_iter = it;
        final_tol = max_rel;
        iter_log.push((it, max_rel));
        if max_rel < inp.tol {
            converged = true;
        }
    }

    let mut deviance = 0.0_f64;
    for i in 0..n_obs {
        deviance += inp.family.obs_deviance(inp.y[i], mu_all[i]);
    }
    let dispers = deviance / (df_pear as f64);
    let chi2_dis = pearson_chi2 / (df_pear as f64);
    let scale_phi = match inp.scale_opt {
        GeeScaleOpt::Fixed(v) => v,
        GeeScaleOpt::X2 => chi2_dis,
        GeeScaleOpt::Dev => dispers,
        GeeScaleOpt::Default => {
            if inp.family.is_fixed_scale_by_default() {
                1.0
            } else {
                chi2_dis
            }
        }
    };

    let v_modelbased: Vec<Vec<f64>> = bread
        .iter()
        .map(|r| r.iter().map(|&v| v * scale_phi).collect())
        .collect();
    let vcov = if inp.robust {
        let g_eff = if inp.panel_cluster_ids.is_some() {
            inp.n_clusters.max(1)
        } else {
            n_groups
        };
        let c_scale = if g_eff > 1 {
            (g_eff as f64) / ((g_eff - 1) as f64)
        } else {
            1.0
        };
        let rgf_scale = if inp.rgf && n_obs > p {
            (n_obs.saturating_sub(1) as f64) / ((n_obs - p) as f64)
        } else {
            1.0
        };
        sandwich_matrix(&bread, &meat, c_scale * rgf_scale)
    } else {
        v_modelbased.clone()
    };
    let ses: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
    let slope_idxs: Vec<usize> = (0..k_x.min(p)).collect();
    let (chi2, df_m) = wald_chi2_subset(&beta, &vcov, &slope_idxs);
    let p_val = if df_m > 0 {
        chi2_sf(chi2, df_m as f64)
    } else {
        0.0
    };

    Ok(GeeResult {
        beta,
        vcov,
        v_modelbased,
        ses,
        corr_mat: r_mat,
        alpha: alpha_corr,
        phi: scale_phi,
        pearson_chi2,
        df_pear,
        deviance,
        dispers,
        chi2_dis,
        chi2,
        df_m,
        p_val,
        n_obs,
        n_groups,
        g_min,
        g_avg,
        g_max,
        n_iter,
        final_tol,
        iter_log,
    })
}

// ---------------------------------------------------------------------------
// 2. Random-Effects Binary Panel MLE (`xtprobit`, `xtlogit`, `xtcloglog`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ReBinaryLink {
    Probit,
    Logit,
    Cloglog,
}

impl ReBinaryLink {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Probit => "probit",
            Self::Logit => "logit",
            Self::Cloglog => "cloglog",
        }
    }

    pub fn rho_denom(self) -> f64 {
        match self {
            Self::Probit => 1.0,
            Self::Logit => PI * PI / 3.0,
            Self::Cloglog => PI * PI / 6.0,
        }
    }

    pub fn prob(self, lp: f64) -> f64 {
        match self {
            Self::Probit => normal_cdf(lp),
            Self::Logit => logistic(lp),
            Self::Cloglog => {
                if lp > 3.6 {
                    1.0
                } else {
                    -(-lp.exp()).exp_m1()
                }
            }
        }
    }

    /// Return `(log_p, d1_lp, d2_lp)` for binary outcome `y_pos` at linear predictor `lp`.
    #[inline]
    pub fn obs_log_lik_derivs(self, y_pos: bool, lp: f64) -> (f64, f64, f64) {
        match self {
            Self::Probit => {
                let s = if y_pos { 1.0 } else { -1.0 };
                let z = s * lp;
                let (lnp, mills) = normal_log_cdf_and_mills(z);
                (lnp, s * mills, -mills * (z + mills))
            }
            Self::Logit => {
                let s = if y_pos { 1.0 } else { -1.0 };
                let lnp = log_logistic(s * lp);
                let p = logistic(lp);
                let yv = if y_pos { 1.0 } else { 0.0 };
                (lnp, yv - p, -p * (1.0 - p))
            }
            Self::Cloglog => {
                if !y_pos {
                    let lam = lp.clamp(-35.0, 35.0).exp();
                    (-lam, -lam, -lam)
                } else if lp < -27.0 {
                    let lam = lp.clamp(-35.0, 35.0).exp();
                    (lp - 0.5 * lam, 1.0 - 0.5 * lam, -0.5 * lam)
                } else if lp > 3.6 {
                    (0.0, 0.0, 0.0)
                } else {
                    let lam = lp.exp();
                    let em = (-lam).exp();
                    let q = (-(-lam).exp_m1()).max(1e-300);
                    let r = lam * em / q;
                    (q.ln(), r, r * (1.0 - lam - r))
                }
            }
        }
    }
}

pub struct ReBinaryInput {
    pub y: Vec<bool>,
    pub x: Vec<Vec<f64>>,
    pub offset: Vec<f64>,
    pub panels: Vec<Vec<usize>>,
    pub cluster_of_panel: Vec<usize>,
    pub link: ReBinaryLink,
    pub intmethod: IntMethod,
    pub intpoints: usize,
    pub init_override: Option<Vec<f64>>,
    pub max_iter: usize,
    pub robust: bool,
    pub n_clust: Option<usize>,
}

#[derive(Debug, Clone)]
pub struct ReBinaryResult {
    pub theta: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub v_modelbased: Vec<Vec<f64>>,
    pub ses: Vec<f64>,
    pub ll: f64,
    pub ll_0: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub sigma_u: f64,
    pub sigma_u_se: f64,
    pub rho: f64,
    pub rho_se: f64,
    pub n_obs: usize,
    pub n_groups: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub n_iter: usize,
    pub converged: bool,
    pub iter_log: Vec<(usize, f64)>,
}

/// Fit pooled binary GLM via exact Newton-Raphson (for comparison model `ll_c` and warm start).
#[allow(clippy::needless_range_loop)]
fn fit_pooled_binary(
    y: &[bool],
    x: &[Vec<f64>],
    offset: &[f64],
    link: ReBinaryLink,
) -> (Vec<f64>, f64) {
    let n = y.len();
    let p = x[0].len();
    let mut beta = vec![0.0_f64; p];
    let mut ll = f64::NEG_INFINITY;
    for _ in 0..30 {
        let mut g = vec![0.0_f64; p];
        let mut neg_h = vec![vec![0.0_f64; p]; p];
        let mut ll_cur = 0.0_f64;
        for i in 0..n {
            let mut lp = offset[i];
            for j in 0..p {
                lp += x[i][j] * beta[j];
            }
            let (lnp, d1, d2) = link.obs_log_lik_derivs(y[i], lp);
            ll_cur += lnp;
            let w = (-d2).max(0.0);
            for a in 0..p {
                let xa = x[i][a];
                g[a] += d1 * xa;
                for b in a..p {
                    neg_h[a][b] += w * xa * x[i][b];
                }
            }
        }
        for a in 0..p {
            for b in 0..a {
                neg_h[a][b] = neg_h[b][a];
            }
        }
        ll = ll_cur;
        let step = solve_pd_step(&neg_h, &g);
        let g_dot: f64 = g.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
        if g_dot < 1e-12 && step.iter().map(|v| v.abs()).fold(0.0, f64::max) < 1e-9 {
            break;
        }
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        while alpha > 1e-8 {
            let cand: Vec<f64> = (0..p).map(|j| beta[j] + alpha * step[j]).collect();
            let mut ll_n = 0.0_f64;
            for i in 0..n {
                let mut lp = offset[i];
                for j in 0..p {
                    lp += x[i][j] * cand[j];
                }
                ll_n += link.obs_log_lik_derivs(y[i], lp).0;
            }
            if ll_n.is_finite() && ll_n >= ll_cur - 1e-12 {
                beta = cand;
                ll = ll_n;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    (beta, ll)
}

/// Fit random-effects binary panel model (`xtprobit`, `xtlogit`, `xtcloglog`) via
/// exact analytical Newton-Raphson with Naylor-Smith mean-variance adaptive or
/// nonadaptive Gauss-Hermite quadrature.
#[allow(clippy::needless_range_loop)]
pub fn fit_xt_re_binary(inp: &ReBinaryInput, k_x: usize) -> Result<ReBinaryResult, String> {
    let n_obs = inp.y.len();
    let n_groups = inp.panels.len();
    if n_obs == 0 || n_groups == 0 {
        return Err("insufficient observations".to_string());
    }
    let p = inp.x[0].len();
    let q = p + 1; // [beta_0..beta_{p-1}, lnsig2u]
    let rule = gh_rule(inp.intpoints);
    let nq = rule.z.len();
    let g_min = inp.panels.iter().map(|g| g.len()).min().unwrap_or(0);
    let g_max = inp.panels.iter().map(|g| g.len()).max().unwrap_or(0);
    let g_avg = (n_obs as f64) / (n_groups as f64);

    // Pooled comparison model
    let (beta_c, ll_c) = fit_pooled_binary(&inp.y, &inp.x, &inp.offset, inp.link);

    // Initial parameters (Stata rho-grid search via nonadaptive Gauss-Hermite when no override)
    let mut theta = if let Some(ref ov) = inp.init_override {
        if ov.len() == q {
            ov.clone()
        } else {
            let mut t = beta_c.clone();
            t.push(0.0);
            t
        }
    } else {
        let sigma_eps2 = match inp.link {
            ReBinaryLink::Probit => 1.0,
            ReBinaryLink::Logit => std::f64::consts::PI.powi(2) / 3.0,
            ReBinaryLink::Cloglog => std::f64::consts::PI.powi(2) / 6.0,
        };
        let eta_c: Vec<f64> = (0..n_obs)
            .map(|i| {
                let mut e = inp.offset[i];
                for j in 0..p {
                    e += inp.x[i][j] * beta_c[j];
                }
                e
            })
            .collect();
        let mut best_ll = ll_c;
        let mut best_lns2 = 0.0_f64;
        for step_i in 1..=8 {
            let rho = (step_i as f64) * 0.1;
            let sig2 = (rho / (1.0 - rho)) * sigma_eps2;
            let sigu = sig2.sqrt();
            let mut ll_gh = 0.0_f64;
            let mut lt = vec![0.0_f64; nq];
            for grp in &inp.panels {
                for k in 0..nq {
                    let vk = sigu * rule.z[k];
                    let mut ll_g = 0.0_f64;
                    for &obs in grp {
                        ll_g += inp.link.obs_log_lik_derivs(inp.y[obs], eta_c[obs] + vk).0;
                    }
                    lt[k] = rule.log_w[k] + ll_g;
                }
                ll_gh += log_sum_exp(&lt);
            }
            if ll_gh.is_finite() && ll_gh > best_ll {
                best_ll = ll_gh;
                best_lns2 = sig2.ln();
            } else {
                break;
            }
        }
        let mut t = beta_c.clone();
        t.push(best_lns2);
        t
    };

    // Precompute eta buffer
    let adapt_v = |th: &[f64], mu_prev: &[f64], tau_prev: &[f64]| -> (Vec<f64>, Vec<f64>) {
        let lns2 = th[p].clamp(-12.0, 12.0);
        let sig2 = lns2.exp();
        let sigu = sig2.sqrt();
        let mut mu = mu_prev.to_vec();
        let mut tau = tau_prev.to_vec();
        let mut lt = vec![0.0_f64; nq];
        let mut vs = vec![0.0_f64; nq];
        let mut pk = vec![0.0_f64; nq];
        for (gi, grp) in inp.panels.iter().enumerate() {
            let mut m = mu[gi];
            let mut t = if inp.intmethod == IntMethod::Aghermite {
                sigu
            } else {
                tau[gi]
            };
            let max_ad = if inp.intmethod == IntMethod::Ghermite { 0 } else { 40 };
            for _ in 0..max_ad {
                let log_t = t.ln();
                for k in 0..nq {
                    let vk = m + t * rule.z[k];
                    vs[k] = vk;
                    let mut ll_g = 0.0_f64;
                    for &obs in grp {
                        let mut lp = inp.offset[obs] + vk;
                        for j in 0..p {
                            lp += inp.x[obs][j] * th[j];
                        }
                        ll_g += inp.link.obs_log_lik_derivs(inp.y[obs], lp).0;
                    }
                    lt[k] = log_t + rule.log_w[k] + 0.5 * rule.z[k] * rule.z[k]
                        - 0.5 * lns2
                        - 0.5 * vk * vk / sig2
                        + ll_g;
                }
                let lg = log_sum_exp(&lt);
                let mut m_new = 0.0_f64;
                for k in 0..nq {
                    let w = (lt[k] - lg).exp();
                    pk[k] = w;
                    m_new += w * vs[k];
                }
                let t_new = if inp.intmethod == IntMethod::Mvaghermite {
                    let mut var_new = 0.0_f64;
                    for k in 0..nq {
                        let d = vs[k] - m_new;
                        var_new += pk[k] * d * d;
                    }
                    var_new.max(1e-8).sqrt()
                } else {
                    sigu
                };
                if (m_new - m).abs() < 1e-10 && (t_new - t).abs() < 1e-10 {
                    m = m_new;
                    t = t_new;
                    break;
                }
                m = m_new;
                t = t_new;
            }
            mu[gi] = m;
            tau[gi] = t;
        }
        (mu, tau)
    };

    // Evaluate (ll, grad, H, panel_scores) analytically
    #[allow(clippy::type_complexity)]
    let eval_all = |th: &[f64],
                    mu: &[f64],
                    tau: &[f64],
                    need_derivs: bool|
     -> (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let lns2 = th[p].clamp(-12.0, 12.0);
        let sig2 = lns2.exp();
        let sigu = sig2.sqrt();
        let mut ll = 0.0_f64;
        let mut grad = vec![0.0_f64; q];
        let mut hess = vec![vec![0.0_f64; q]; q];
        let mut pscores: Vec<Vec<f64>> = if need_derivs && inp.robust {
            vec![vec![0.0_f64; q]; n_groups]
        } else {
            Vec::new()
        };

        let mut lt = vec![0.0_f64; nq];
        let mut gk = vec![vec![0.0_f64; q]; nq];
        let mut hk = vec![vec![vec![0.0_f64; q]; q]; nq];
        let mut gi_buf = vec![0.0_f64; q];
        let mut eta_buf = Vec::new();
        let mut x_sum_d1 = vec![0.0_f64; p];
        let mut x_sum_d2 = vec![0.0_f64; p];

        for (gi, grp) in inp.panels.iter().enumerate() {
            eta_buf.clear();
            for &obs in grp {
                let mut e = inp.offset[obs];
                for j in 0..p {
                    e += inp.x[obs][j] * th[j];
                }
                eta_buf.push(e);
            }
            let use_v_space = inp.intmethod != IntMethod::Ghermite;
            let log_t = if use_v_space { tau[gi].ln() } else { 0.0 };

            for k in 0..nq {
                let vk = if use_v_space {
                    mu[gi] + tau[gi] * rule.z[k]
                } else {
                    sigu * rule.z[k]
                };
                let mut ll_g = 0.0_f64;
                if need_derivs {
                    x_sum_d1.fill(0.0);
                    x_sum_d2.fill(0.0);
                    let hmat = &mut hk[k];
                    for r in hmat.iter_mut() {
                        r.fill(0.0);
                    }
                    let mut sum_d1 = 0.0_f64;
                    let mut sum_d2 = 0.0_f64;
                    for (loc, &obs) in grp.iter().enumerate() {
                        let (lnp, d1, d2) = inp.link.obs_log_lik_derivs(inp.y[obs], eta_buf[loc] + vk);
                        ll_g += lnp;
                        sum_d1 += d1;
                        sum_d2 += d2;
                        let xr = &inp.x[obs];
                        for a in 0..p {
                            let xa = xr[a];
                            x_sum_d1[a] += d1 * xa;
                            x_sum_d2[a] += d2 * xa;
                            let d2xa = d2 * xa;
                            for b in a..p {
                                hmat[a][b] += d2xa * xr[b];
                            }
                        }
                    }
                    gk[k][..p].copy_from_slice(&x_sum_d1[..p]);
                    if use_v_space {
                        let v2s = (vk * vk) / sig2;
                        gk[k][p] = -0.5 + 0.5 * v2s;
                        hmat[p][p] = -0.5 * v2s;
                    } else {
                        gk[k][p] = 0.5 * vk * sum_d1;
                        for a in 0..p {
                            hmat[a][p] = 0.5 * vk * x_sum_d2[a];
                        }
                        hmat[p][p] = 0.25 * vk * vk * sum_d2 + 0.25 * vk * sum_d1;
                    }
                    for a in 0..q {
                        for b in 0..a {
                            hmat[a][b] = hmat[b][a];
                        }
                    }
                } else {
                    for (loc, &obs) in grp.iter().enumerate() {
                        ll_g += inp.link.obs_log_lik_derivs(inp.y[obs], eta_buf[loc] + vk).0;
                    }
                }
                lt[k] = if use_v_space {
                    log_t + rule.log_w[k] + 0.5 * rule.z[k] * rule.z[k]
                        - 0.5 * lns2
                        - 0.5 * vk * vk / sig2
                        + ll_g
                } else {
                    rule.log_w[k] + ll_g
                };
            }
            let lg = log_sum_exp(&lt);
            ll += lg;
            if need_derivs {
                gi_buf.fill(0.0);
                for k in 0..nq {
                    let pk = (lt[k] - lg).exp();
                    for a in 0..q {
                        gi_buf[a] += pk * gk[k][a];
                    }
                }
                for a in 0..q {
                    grad[a] += gi_buf[a];
                }
                if inp.robust {
                    pscores[gi].copy_from_slice(&gi_buf);
                }
                for k in 0..nq {
                    let pk = (lt[k] - lg).exp();
                    for a in 0..q {
                        let da = gk[k][a] - gi_buf[a];
                        for b in a..q {
                            let db = gk[k][b] - gi_buf[b];
                            hess[a][b] += pk * (hk[k][a][b] + da * db);
                        }
                    }
                }
            }
        }
        if need_derivs {
            for a in 0..q {
                for b in 0..a {
                    hess[a][b] = hess[b][a];
                }
            }
        }
        (ll, grad, hess, pscores)
    };

    let init_tau = if inp.intmethod == IntMethod::Aghermite {
        (0.5 * theta[p].clamp(-12.0, 12.0)).exp()
    } else {
        1.0
    };
    let (mut mu_ad, mut tau_ad) = if inp.intmethod == IntMethod::Ghermite {
        (vec![0.0; n_groups], vec![1.0; n_groups])
    } else {
        adapt_v(&theta, &vec![0.0; n_groups], &vec![init_tau; n_groups])
    };
    let (mut ll, mut grad, mut hess) = {
        let r = eval_all(&theta, &mu_ad, &tau_ad, true);
        (r.0, r.1, r.2)
    };
    let mut iter_log = vec![(0usize, ll)];
    let mut fixed = inp.intmethod == IntMethod::Ghermite;
    let mut converged = false;
    let mut n_iter = 0usize;
    let mut last_rel_dl = f64::INFINITY;

    for it in 1..=inp.max_iter.max(1) {
        let neg_h: Vec<Vec<f64>> = hess.iter().map(|r| r.iter().map(|&v| -v).collect()).collect();
        let step = solve_pd_step(&neg_h, &grad);
        let g_dot: f64 = grad.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
        if fixed && it > 1 && g_dot < 1e-5 && last_rel_dl < 1e-7 {
            converged = true;
            break;
        }
        let mut accepted = false;
        let mut th_next = theta.clone();
        if !fixed {
            for k in 0..=20 {
                let alpha = 0.5_f64.powi(k);
                for j in 0..q {
                    th_next[j] = theta[j] + alpha * step[j];
                }
                th_next[p] = th_next[p].clamp(-12.0, 12.0);
                let (m_c, t_c) = adapt_v(&th_next, &mu_ad, &tau_ad);
                let cand_ll = eval_all(&th_next, &m_c, &t_c, false).0;
                if cand_ll.is_finite()
                    && (cand_ll >= ll || (k == 20 && g_dot < 1e-5 && (ll - cand_ll) < 1e-11))
                {
                    last_rel_dl = (cand_ll - ll).abs() / (ll.abs() + 1e-3);
                    theta = th_next;
                    mu_ad = m_c;
                    tau_ad = t_c;
                    if last_rel_dl < 1e-6 {
                        fixed = true;
                    }
                    accepted = true;
                    break;
                }
            }
            if !accepted {
                fixed = true;
                continue;
            }
        } else {
            for k in 0..=20 {
                let alpha = 0.5_f64.powi(k);
                for j in 0..q {
                    th_next[j] = theta[j] + alpha * step[j];
                }
                th_next[p] = th_next[p].clamp(-12.0, 12.0);
                let cand_ll = eval_all(&th_next, &mu_ad, &tau_ad, false).0;
                if cand_ll.is_finite() && cand_ll >= ll - 1e-12 {
                    last_rel_dl = (cand_ll - ll).abs() / (ll.abs() + 1e-3);
                    theta = th_next;
                    accepted = true;
                    break;
                }
            }
            if !accepted {
                converged = g_dot < 1e-4;
                break;
            }
        }
        let ev = eval_all(&theta, &mu_ad, &tau_ad, true);
        ll = ev.0;
        grad = ev.1;
        hess = ev.2;
        n_iter = it;
        iter_log.push((it, ll));
    }

    let final_ev = eval_all(&theta, &mu_ad, &tau_ad, true);
    ll = final_ev.0;
    hess = final_ev.2;
    let pscores = final_ev.3;
    let neg_h: Vec<Vec<f64>> = hess.iter().map(|r| r.iter().map(|&v| -v).collect()).collect();
    let v_modelbased = safe_invert_sym(&neg_h)?;
    let vcov = if inp.robust {
        let max_c = inp.cluster_of_panel.iter().copied().max().unwrap_or(0);
        let mut cscores = vec![vec![0.0_f64; q]; max_c + 1];
        for (gi, sc) in pscores.iter().enumerate() {
            let ck = inp.cluster_of_panel[gi];
            for j in 0..q {
                cscores[ck][j] += sc[j];
            }
        }
        let mut meat = vec![vec![0.0_f64; q]; q];
        for sc in &cscores {
            for a in 0..q {
                for b in 0..q {
                    meat[a][b] += sc[a] * sc[b];
                }
            }
        }
        let m_c = inp.n_clust.unwrap_or(n_groups);
        let scale = if m_c > 1 {
            (m_c as f64) / ((m_c - 1) as f64)
        } else {
            1.0
        };
        sandwich_matrix(&v_modelbased, &meat, scale)
    } else {
        v_modelbased.clone()
    };

    let ses: Vec<f64> = (0..q).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
    let lns2 = theta[p];
    let sig2 = lns2.exp();
    let sigma_u = sig2.sqrt();
    let se_lns2 = ses[p];
    let sigma_u_se = 0.5 * sigma_u * se_lns2;
    let denom = inp.link.rho_denom();
    let rho = sig2 / (sig2 + denom);
    let rho_se = rho * (1.0 - rho) * se_lns2;
    let slope_idxs: Vec<usize> = (0..k_x.min(p)).collect();
    let (chi2, df_m) = wald_chi2_subset(&theta, &vcov, &slope_idxs);
    let p_val = if df_m > 0 {
        chi2_sf(chi2, df_m as f64)
    } else {
        0.0
    };
    let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
    let p_c = if chi2_c <= 0.0 { 1.0 } else { 0.5 * chi2_sf(chi2_c, 1.0) };

    // Constant-only LL approximation (pooled constant-only or NAN)
    let pos_cnt = inp.y.iter().filter(|&&b| b).count() as f64;
    let pm = (pos_cnt / (n_obs as f64)).clamp(1e-12, 1.0 - 1e-12);
    let ll_0 = pos_cnt * pm.ln() + ((n_obs as f64) - pos_cnt) * (1.0 - pm).ln();

    Ok(ReBinaryResult {
        theta,
        vcov,
        v_modelbased,
        ses,
        ll,
        ll_0,
        ll_c,
        chi2,
        df_m,
        p_val,
        chi2_c,
        p_c,
        sigma_u,
        sigma_u_se,
        rho,
        rho_se,
        n_obs,
        n_groups,
        g_min,
        g_avg,
        g_max,
        n_iter,
        converged,
        iter_log,
    })
}

/// Exact Krailo-Pike conditional logit observation scores `y_it - P(d_t=1 | sum d = s_i)`
/// for `xtlogit, fe` (`predict ..., score`).
pub fn clogit_cond_scores(y_grp: &[bool], eta_grp: &[f64]) -> Vec<f64> {
    let t = y_grp.len();
    let s_tot: usize = y_grp.iter().filter(|&&b| b).count();
    if t == 0 || s_tot == 0 || s_tot == t {
        return vec![0.0; t];
    }
    let neg_inf = f64::NEG_INFINITY;
    // Forward DP: fwd[i][k] = log B_k(eta[0..i])
    let mut fwd = vec![vec![neg_inf; s_tot + 1]; t + 1];
    fwd[0][0] = 0.0;
    for i in 0..t {
        let ei = eta_grp[i];
        let k_max = (i + 1).min(s_tot);
        for k in 0..=k_max {
            let a = fwd[i][k];
            let b = if k > 0 && fwd[i][k - 1].is_finite() {
                fwd[i][k - 1] + ei
            } else {
                neg_inf
            };
            fwd[i + 1][k] = log_add_exp(a, b);
        }
    }
    // Backward DP: bwd[i][k] = log B_k(eta[i..t])
    let mut bwd = vec![vec![neg_inf; s_tot + 1]; t + 1];
    bwd[t][0] = 0.0;
    for i in (0..t).rev() {
        let ei = eta_grp[i];
        let k_max = (t - i).min(s_tot);
        for k in 0..=k_max {
            let a = bwd[i + 1][k];
            let b = if k > 0 && bwd[i + 1][k - 1].is_finite() {
                bwd[i + 1][k - 1] + ei
            } else {
                neg_inf
            };
            bwd[i][k] = log_add_exp(a, b);
        }
    }
    let log_den = fwd[t][s_tot];
    let mut out = vec![0.0_f64; t];
    for i in 0..t {
        let ei = eta_grp[i];
        let mut terms = Vec::with_capacity(s_tot);
        for k in 0..s_tot {
            let r = s_tot - 1 - k;
            let fa = fwd[i][k];
            let ba = bwd[i + 1][r];
            if fa.is_finite() && ba.is_finite() {
                terms.push(fa + ba);
            }
        }
        let p_i = if terms.is_empty() || !log_den.is_finite() {
            0.0
        } else {
            (ei + log_sum_exp(&terms) - log_den).exp()
        };
        out[i] = (if y_grp[i] { 1.0 } else { 0.0 }) - p_i;
    }
    out
}

#[inline]
fn log_add_exp(a: f64, b: f64) -> f64 {
    if !a.is_finite() {
        return b;
    }
    if !b.is_finite() {
        return a;
    }
    if a >= b {
        a + (b - a).exp().ln_1p()
    } else {
        b + (a - b).exp().ln_1p()
    }
}

// ---------------------------------------------------------------------------
// 3. Random-Effects Ordered Panel MLE (`xtologit`, `xtoprobit`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum OrderedLink {
    Logit,
    Probit,
}

impl OrderedLink {
    pub fn cdf(self, x: f64) -> f64 {
        match self {
            Self::Logit => logistic(x),
            Self::Probit => normal_cdf(x),
        }
    }

    pub fn sf(self, x: f64) -> f64 {
        match self {
            Self::Logit => logistic(-x),
            Self::Probit => normal_cdf(-x),
        }
    }

    pub fn pdf(self, x: f64) -> f64 {
        match self {
            Self::Logit => {
                let p = logistic(x);
                p * (1.0 - p)
            }
            Self::Probit => normal_pdf(x),
        }
    }

    pub fn dpdf(self, x: f64) -> f64 {
        match self {
            Self::Logit => {
                let p = logistic(x);
                p * (1.0 - p) * (1.0 - 2.0 * p)
            }
            Self::Probit => -x * normal_pdf(x),
        }
    }

    pub fn inv_cdf(self, p: f64) -> f64 {
        let pc = p.clamp(1e-6, 1.0 - 1e-6);
        match self {
            Self::Logit => (pc / (1.0 - pc)).ln(),
            Self::Probit => inv_normal_cdf(pc),
        }
    }

    /// Return `(log_p, d_lp, d_ca, d_cb, d2_lp, d2_ca, d2_cb, d2_lp_ca, d2_lp_cb, d2_ca_cb)`
    /// for `P(y = cat | lp, cuts) = F(cut_c - lp) - F(cut_{c-1} - lp)`.
    /// Upper cut index `c == n_cuts` means `a = +inf`; lower cut `c == 0` means `b = -inf`.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn obs_derivs(
        self,
        cat: usize,
        n_cuts: usize,
        lp: f64,
        cuts: &[f64],
    ) -> (f64, f64, f64, f64, f64, f64, f64, f64, f64, f64) {
        let has_a = cat < n_cuts;
        let has_b = cat > 0;
        let a = if has_a { cuts[cat] - lp } else { f64::INFINITY };
        let b = if has_b { cuts[cat - 1] - lp } else { f64::NEG_INFINITY };
        let prob = if !has_a {
            self.sf(b)
        } else if !has_b {
            self.cdf(a)
        } else if b > 0.0 {
            self.sf(b) - self.sf(a)
        } else {
            self.cdf(a) - self.cdf(b)
        };
        let p_c = prob.max(1e-300);
        let lnp = p_c.ln();
        let fa = if has_a { self.pdf(a) } else { 0.0 };
        let fb = if has_b { self.pdf(b) } else { 0.0 };
        let fpa = if has_a { self.dpdf(a) } else { 0.0 };
        let fpb = if has_b { self.dpdf(b) } else { 0.0 };
        let da = fa / p_c;
        let db = -fb / p_c;
        let d_lp = -(da + db);
        let daa = fpa / p_c - da * da;
        let dbb = -fpb / p_c - db * db;
        let dab = -da * db;
        let d2_lp = daa + dbb + 2.0 * dab;
        let d2_lp_ca = -(daa + dab);
        let d2_lp_cb = -(dbb + dab);
        (lnp, d_lp, da, db, d2_lp, daa, dbb, d2_lp_ca, d2_lp_cb, dab)
    }
}

pub struct ReOrderedInput {
    pub y_idx: Vec<usize>,
    pub categories: Vec<f64>,
    pub x: Vec<Vec<f64>>,
    pub offset: Vec<f64>,
    pub panels: Vec<Vec<usize>>,
    pub cluster_of_panel: Vec<usize>,
    pub link: OrderedLink,
    pub intmethod: IntMethod,
    pub intpoints: usize,
    pub init_override: Option<Vec<f64>>,
    pub max_iter: usize,
    pub robust: bool,
    pub n_clust: Option<usize>,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct ReOrderedResult {
    /// Raw optimization parameters `[beta..., cut_1..cut_{K-1}, lnsig2u]`.
    pub raw_theta: Vec<f64>,
    /// Reported parameters `[beta..., cut_1..cut_{K-1}, sigma2_u]`.
    pub coefs: Vec<f64>,
    /// Variance matrix for reported parameters (last row/col scaled by `sigma2_u`).
    pub vcov: Vec<Vec<f64>>,
    pub v_modelbased: Vec<Vec<f64>>,
    pub ses: Vec<f64>,
    pub lnsig2u: f64,
    pub lnsig2u_se: f64,
    pub sigma2_u: f64,
    pub sigma2_u_se: f64,
    pub sigma_u: f64,
    pub categories: Vec<f64>,
    pub ll: f64,
    pub ll_0: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub n_obs: usize,
    pub n_groups: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub n_iter: usize,
    pub converged: bool,
    pub iter_log: Vec<(usize, f64)>,
}

#[allow(clippy::needless_range_loop)]
fn fit_pooled_ordered(
    y_idx: &[usize],
    n_cats: usize,
    x: &[Vec<f64>],
    offset: &[f64],
    link: OrderedLink,
) -> (Vec<f64>, f64) {
    let n = y_idx.len();
    let k_x = x[0].len();
    let n_cuts = n_cats - 1;
    let q = k_x + n_cuts;

    let mut counts = vec![0usize; n_cats];
    for &c in y_idx {
        counts[c] += 1;
    }
    let mut theta = vec![0.0_f64; q];
    let mut cum = 0.0_f64;
    for j in 0..n_cuts {
        cum += (counts[j] as f64) / (n as f64);
        theta[k_x + j] = link.inv_cdf(cum);
    }
    for j in 1..n_cuts {
        if theta[k_x + j] <= theta[k_x + j - 1] + 1e-4 {
            theta[k_x + j] = theta[k_x + j - 1] + 0.1;
        }
    }

    let mut ll = f64::NEG_INFINITY;
    for _ in 0..35 {
        let mut g = vec![0.0_f64; q];
        let mut neg_h = vec![vec![0.0_f64; q]; q];
        let cuts = &theta[k_x..q];
        let mut ll_cur = 0.0_f64;
        for i in 0..n {
            let mut lp = offset[i];
            for j in 0..k_x {
                lp += x[i][j] * theta[j];
            }
            let c = y_idx[i];
            let (lnp, d_lp, da, db, d2_lp, daa, dbb, d2_lp_ca, d2_lp_cb, dab) =
                link.obs_derivs(c, n_cuts, lp, cuts);
            ll_cur += lnp;
            let xr = &x[i];
            for a in 0..k_x {
                g[a] += d_lp * xr[a];
                for b in a..k_x {
                    neg_h[a][b] -= d2_lp * xr[a] * xr[b];
                }
            }
            if c < n_cuts {
                let ia = k_x + c;
                g[ia] += da;
                neg_h[ia][ia] -= daa;
                for a in 0..k_x {
                    neg_h[a][ia] -= d2_lp_ca * xr[a];
                }
            }
            if c > 0 {
                let ib = k_x + c - 1;
                g[ib] += db;
                neg_h[ib][ib] -= dbb;
                for a in 0..k_x {
                    neg_h[a][ib] -= d2_lp_cb * xr[a];
                }
            }
            if c > 0 && c < n_cuts {
                let ia = k_x + c;
                let ib = k_x + c - 1;
                neg_h[ib][ia] -= dab;
            }
        }
        for a in 0..q {
            for b in 0..a {
                neg_h[a][b] = neg_h[b][a];
            }
        }
        ll = ll_cur;
        let step = solve_pd_step(&neg_h, &g);
        let g_dot: f64 = g.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
        if g_dot < 1e-12 && step.iter().map(|v| v.abs()).fold(0.0, f64::max) < 1e-9 {
            break;
        }
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        while alpha > 1e-8 {
            let cand: Vec<f64> = (0..q).map(|j| theta[j] + alpha * step[j]).collect();
            let cuts_c = &cand[k_x..q];
            if cuts_c.windows(2).any(|w| w[1] <= w[0] + 1e-8) {
                alpha *= 0.5;
                continue;
            }
            let mut ll_n = 0.0_f64;
            for i in 0..n {
                let mut lp = offset[i];
                for j in 0..k_x {
                    lp += x[i][j] * cand[j];
                }
                ll_n += link.obs_derivs(y_idx[i], n_cuts, lp, cuts_c).0;
            }
            if ll_n.is_finite() && ll_n >= ll_cur - 1e-12 {
                theta = cand;
                ll = ll_n;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    (theta, ll)
}

/// Fit random-effects ordered logit/probit model (`xtologit`, `xtoprobit`) via
/// exact analytical Newton-Raphson with 1D Gauss-Hermite quadrature.
#[allow(clippy::needless_range_loop)]
pub fn fit_xt_re_ordered(inp: &ReOrderedInput) -> Result<ReOrderedResult, String> {
    let n_obs = inp.y_idx.len();
    let n_groups = inp.panels.len();
    let n_cats = inp.categories.len();
    if n_obs == 0 || n_groups == 0 || n_cats < 2 {
        return Err("insufficient observations or outcome categories".to_string());
    }
    let k_x = inp.x[0].len();
    let n_cuts = n_cats - 1;
    let p_ord = k_x + n_cuts;
    let q = p_ord + 1; // [beta..., cuts..., lnsig2u]
    let rule = gh_rule(inp.intpoints);
    let nq = rule.z.len();
    let g_min = inp.panels.iter().map(|g| g.len()).min().unwrap_or(0);
    let g_max = inp.panels.iter().map(|g| g.len()).max().unwrap_or(0);
    let g_avg = (n_obs as f64) / (n_groups as f64);

    let (theta_c, ll_c) = fit_pooled_ordered(&inp.y_idx, n_cats, &inp.x, &inp.offset, inp.link);

    let mut theta = if let Some(ref ov) = inp.init_override {
        if ov.len() == q {
            ov.clone()
        } else {
            let mut t = theta_c.clone();
            t.push(-2.0);
            t
        }
    } else {
        let mut t = theta_c.clone();
        t.push(-2.0);
        t
    };

    let adapt_v = |th: &[f64], mu_prev: &[f64], tau_prev: &[f64]| -> (Vec<f64>, Vec<f64>) {
        let cuts = &th[k_x..p_ord];
        let lns2 = th[p_ord].clamp(-12.0, 12.0);
        let sig2 = lns2.exp();
        let sigu = sig2.sqrt();
        let mut mu = mu_prev.to_vec();
        let mut tau = tau_prev.to_vec();
        let mut lt = vec![0.0_f64; nq];
        let mut vs = vec![0.0_f64; nq];
        let mut pk = vec![0.0_f64; nq];
        for (gi, grp) in inp.panels.iter().enumerate() {
            let mut m = mu[gi];
            let mut t = if inp.intmethod == IntMethod::Aghermite {
                sigu
            } else {
                tau[gi]
            };
            let max_ad = if inp.intmethod == IntMethod::Ghermite { 0 } else { 40 };
            for _ in 0..max_ad {
                let log_t = t.ln();
                for k in 0..nq {
                    let vk = m + t * rule.z[k];
                    vs[k] = vk;
                    let mut ll_g = 0.0_f64;
                    for &obs in grp {
                        let mut lp = inp.offset[obs] + vk;
                        for j in 0..k_x {
                            lp += inp.x[obs][j] * th[j];
                        }
                        ll_g += inp.link.obs_derivs(inp.y_idx[obs], n_cuts, lp, cuts).0;
                    }
                    lt[k] = log_t + rule.log_w[k] + 0.5 * rule.z[k] * rule.z[k]
                        - 0.5 * lns2
                        - 0.5 * vk * vk / sig2
                        + ll_g;
                }
                let lg = log_sum_exp(&lt);
                let mut m_new = 0.0_f64;
                for k in 0..nq {
                    let w = (lt[k] - lg).exp();
                    pk[k] = w;
                    m_new += w * vs[k];
                }
                let t_new = if inp.intmethod == IntMethod::Mvaghermite {
                    let mut var_new = 0.0_f64;
                    for k in 0..nq {
                        let d = vs[k] - m_new;
                        var_new += pk[k] * d * d;
                    }
                    var_new.max(1e-8).sqrt()
                } else {
                    sigu
                };
                if (m_new - m).abs() < 1e-10 && (t_new - t).abs() < 1e-10 {
                    m = m_new;
                    t = t_new;
                    break;
                }
                m = m_new;
                t = t_new;
            }
            mu[gi] = m;
            tau[gi] = t;
        }
        (mu, tau)
    };

    #[allow(clippy::type_complexity)]
    let eval_all = |th: &[f64],
                    mu: &[f64],
                    tau: &[f64],
                    need_derivs: bool|
     -> (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let cuts = &th[k_x..p_ord];
        let lns2 = th[p_ord].clamp(-12.0, 12.0);
        let sig2 = lns2.exp();
        let sigu = sig2.sqrt();
        let mut ll = 0.0_f64;
        let mut grad = vec![0.0_f64; q];
        let mut hess = vec![vec![0.0_f64; q]; q];
        let mut pscores: Vec<Vec<f64>> = if need_derivs && inp.robust {
            vec![vec![0.0_f64; q]; n_groups]
        } else {
            Vec::new()
        };

        let mut lt = vec![0.0_f64; nq];
        let mut gk = vec![vec![0.0_f64; q]; nq];
        let mut hk = vec![vec![vec![0.0_f64; q]; q]; nq];
        let mut gi_buf = vec![0.0_f64; q];
        let mut eta_buf = Vec::new();
        let use_v_space = inp.intmethod != IntMethod::Ghermite;

        for (gi, grp) in inp.panels.iter().enumerate() {
            eta_buf.clear();
            for &obs in grp {
                let mut e = inp.offset[obs];
                for j in 0..k_x {
                    e += inp.x[obs][j] * th[j];
                }
                eta_buf.push(e);
            }
            let log_t = if use_v_space { tau[gi].ln() } else { 0.0 };
            for k in 0..nq {
                let vk = if use_v_space {
                    mu[gi] + tau[gi] * rule.z[k]
                } else {
                    sigu * rule.z[k]
                };
                let mut ll_g = 0.0_f64;
                if need_derivs {
                    gk[k].fill(0.0);
                    let hmat = &mut hk[k];
                    for r in hmat.iter_mut() {
                        r.fill(0.0);
                    }
                    let mut sum_dlp = 0.0_f64;
                    let mut sum_d2lp = 0.0_f64;
                    let mut x_d2lp = vec![0.0_f64; k_x];
                    let mut c_d2lp = vec![0.0_f64; n_cuts];
                    for (loc, &obs) in grp.iter().enumerate() {
                        let c = inp.y_idx[obs];
                        let (lnp, d_lp, da, db, d2_lp, daa, dbb, d2_lp_ca, d2_lp_cb, dab) =
                            inp.link.obs_derivs(c, n_cuts, eta_buf[loc] + vk, cuts);
                        ll_g += lnp;
                        sum_dlp += d_lp;
                        sum_d2lp += d2_lp;
                        let xr = &inp.x[obs];
                        for a in 0..k_x {
                            gk[k][a] += d_lp * xr[a];
                            x_d2lp[a] += d2_lp * xr[a];
                            for b in a..k_x {
                                hmat[a][b] += d2_lp * xr[a] * xr[b];
                            }
                        }
                        if c < n_cuts {
                            let ia = k_x + c;
                            gk[k][ia] += da;
                            hmat[ia][ia] += daa;
                            c_d2lp[c] += d2_lp_ca;
                            for a in 0..k_x {
                                hmat[a][ia] += d2_lp_ca * xr[a];
                            }
                        }
                        if c > 0 {
                            let ib = k_x + c - 1;
                            gk[k][ib] += db;
                            hmat[ib][ib] += dbb;
                            c_d2lp[c - 1] += d2_lp_cb;
                            for a in 0..k_x {
                                hmat[a][ib] += d2_lp_cb * xr[a];
                            }
                        }
                        if c > 0 && c < n_cuts {
                            hmat[k_x + c - 1][k_x + c] += dab;
                        }
                    }
                    if use_v_space {
                        let v2s = (vk * vk) / sig2;
                        gk[k][p_ord] = -0.5 + 0.5 * v2s;
                        hmat[p_ord][p_ord] = -0.5 * v2s;
                    } else {
                        gk[k][p_ord] = 0.5 * vk * sum_dlp;
                        for a in 0..k_x {
                            hmat[a][p_ord] = 0.5 * vk * x_d2lp[a];
                        }
                        for j in 0..n_cuts {
                            hmat[k_x + j][p_ord] = 0.5 * vk * c_d2lp[j];
                        }
                        hmat[p_ord][p_ord] = 0.25 * vk * vk * sum_d2lp + 0.25 * vk * sum_dlp;
                    }
                    for a in 0..q {
                        for b in 0..a {
                            hmat[a][b] = hmat[b][a];
                        }
                    }
                } else {
                    for (loc, &obs) in grp.iter().enumerate() {
                        ll_g += inp
                            .link
                            .obs_derivs(inp.y_idx[obs], n_cuts, eta_buf[loc] + vk, cuts)
                            .0;
                    }
                }
                lt[k] = if use_v_space {
                    log_t + rule.log_w[k] + 0.5 * rule.z[k] * rule.z[k]
                        - 0.5 * lns2
                        - 0.5 * vk * vk / sig2
                        + ll_g
                } else {
                    rule.log_w[k] + ll_g
                };
            }
            let lg = log_sum_exp(&lt);
            ll += lg;
            if need_derivs {
                gi_buf.fill(0.0);
                for k in 0..nq {
                    let pk = (lt[k] - lg).exp();
                    for a in 0..q {
                        gi_buf[a] += pk * gk[k][a];
                    }
                }
                for a in 0..q {
                    grad[a] += gi_buf[a];
                }
                if inp.robust {
                    pscores[gi].copy_from_slice(&gi_buf);
                }
                for k in 0..nq {
                    let pk = (lt[k] - lg).exp();
                    for a in 0..q {
                        let da = gk[k][a] - gi_buf[a];
                        for b in a..q {
                            let db = gk[k][b] - gi_buf[b];
                            hess[a][b] += pk * (hk[k][a][b] + da * db);
                        }
                    }
                }
            }
        }
        if need_derivs {
            for a in 0..q {
                for b in 0..a {
                    hess[a][b] = hess[b][a];
                }
            }
        }
        (ll, grad, hess, pscores)
    };

    let init_tau = if inp.intmethod == IntMethod::Aghermite {
        (0.5 * theta[p_ord].clamp(-12.0, 12.0)).exp()
    } else {
        1.0
    };
    let (mut mu_ad, mut tau_ad) = if inp.intmethod == IntMethod::Ghermite {
        (vec![0.0; n_groups], vec![1.0; n_groups])
    } else {
        adapt_v(&theta, &vec![0.0; n_groups], &vec![init_tau; n_groups])
    };
    let (mut ll, mut grad, mut hess, _) = eval_all(&theta, &mu_ad, &tau_ad, true);
    let mut iter_log = vec![(0usize, ll)];
    let mut fixed = inp.intmethod == IntMethod::Ghermite;
    let mut converged = false;
    let mut n_iter = 0usize;

    for it in 1..=inp.max_iter.max(1) {
        let neg_h: Vec<Vec<f64>> = hess.iter().map(|r| r.iter().map(|&v| -v).collect()).collect();
        let step = solve_pd_step(&neg_h, &grad);
        let g_dot: f64 = grad.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
        let max_s = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if fixed && g_dot < 1e-14 && max_s < 1e-10 {
            converged = true;
            break;
        }
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        let mut th_next = theta.clone();
        let mut ll_next = ll;
        while alpha > 1e-8 {
            for j in 0..q {
                th_next[j] = theta[j] + alpha * step[j];
            }
            th_next[p_ord] = th_next[p_ord].clamp(-12.0, 12.0);
            if th_next[k_x..p_ord].windows(2).any(|w| w[1] <= w[0] + 1e-8) {
                alpha *= 0.5;
                continue;
            }
            let cand_ll = eval_all(&th_next, &mu_ad, &tau_ad, false).0;
            if cand_ll.is_finite() && cand_ll >= ll - 1e-10 {
                ll_next = cand_ll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            if fixed {
                converged = g_dot < 1e-4;
                break;
            }
            fixed = true;
            continue;
        }
        let rel_dl = (ll_next - ll).abs() / (ll.abs() + 1e-8);
        theta = th_next;
        if !fixed {
            let (m2, t2) = adapt_v(&theta, &mu_ad, &tau_ad);
            mu_ad = m2;
            tau_ad = t2;
            if rel_dl < 1e-6 {
                fixed = true;
            }
        }
        let ev = eval_all(&theta, &mu_ad, &tau_ad, true);
        ll = ev.0;
        grad = ev.1;
        hess = ev.2;
        n_iter = it;
        iter_log.push((it, ll));
        if fixed && g_dot < 1e-14 && rel_dl < 1e-14 {
            converged = true;
            break;
        }
    }

    let final_ev = eval_all(&theta, &mu_ad, &tau_ad, true);
    ll = final_ev.0;
    hess = final_ev.2;
    let pscores = final_ev.3;
    let neg_h: Vec<Vec<f64>> = hess.iter().map(|r| r.iter().map(|&v| -v).collect()).collect();
    let v_raw_mb = safe_invert_sym(&neg_h)?;
    let v_raw = if inp.robust {
        let max_c = inp.cluster_of_panel.iter().copied().max().unwrap_or(0);
        let mut cscores = vec![vec![0.0_f64; q]; max_c + 1];
        for (gi, sc) in pscores.iter().enumerate() {
            let ck = inp.cluster_of_panel[gi];
            for j in 0..q {
                cscores[ck][j] += sc[j];
            }
        }
        let mut meat = vec![vec![0.0_f64; q]; q];
        for sc in &cscores {
            for a in 0..q {
                for b in 0..q {
                    meat[a][b] += sc[a] * sc[b];
                }
            }
        }
        let m_c = inp.n_clust.unwrap_or(n_groups);
        let scale = if m_c > 1 {
            (m_c as f64) / ((m_c - 1) as f64)
        } else {
            1.0
        };
        sandwich_matrix(&v_raw_mb, &meat, scale)
    } else {
        v_raw_mb.clone()
    };

    let lnsig2u = theta[p_ord];
    let lnsig2u_se = v_raw[p_ord][p_ord].max(0.0).sqrt();
    let sigma2_u = lnsig2u.exp();
    let sigma2_u_se = sigma2_u * lnsig2u_se;
    let sigma_u = sigma2_u.sqrt();

    // Transform last coordinate from lnsig2u to sigma2_u in reported coefs & V
    let mut coefs = theta.clone();
    coefs[p_ord] = sigma2_u;
    let mut vcov = v_raw.clone();
    let mut v_modelbased = v_raw_mb;
    for j in 0..q {
        vcov[p_ord][j] *= sigma2_u;
        vcov[j][p_ord] *= sigma2_u;
        v_modelbased[p_ord][j] *= sigma2_u;
        v_modelbased[j][p_ord] *= sigma2_u;
    }
    let ses: Vec<f64> = (0..q).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
    let slope_idxs: Vec<usize> = (0..k_x).collect();
    let (chi2, df_m) = wald_chi2_subset(&coefs, &vcov, &slope_idxs);
    let p_val = if df_m > 0 {
        chi2_sf(chi2, df_m as f64)
    } else {
        0.0
    };
    let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
    let p_c = if chi2_c <= 0.0 { 1.0 } else { 0.5 * chi2_sf(chi2_c, 1.0) };

    let mut counts = vec![0usize; n_cats];
    for &c in &inp.y_idx {
        counts[c] += 1;
    }
    let ll_0: f64 = counts
        .iter()
        .filter(|&&c| c > 0)
        .map(|&c| {
            let pf = (c as f64) / (n_obs as f64);
            (c as f64) * pf.ln()
        })
        .sum();

    Ok(ReOrderedResult {
        raw_theta: theta,
        coefs,
        vcov,
        v_modelbased,
        ses,
        lnsig2u,
        lnsig2u_se,
        sigma2_u,
        sigma2_u_se,
        sigma_u,
        categories: inp.categories.clone(),
        ll,
        ll_0,
        ll_c,
        chi2,
        df_m,
        p_val,
        chi2_c,
        p_c,
        n_obs,
        n_groups,
        g_min,
        g_avg,
        g_max,
        n_iter,
        converged,
        iter_log,
    })
}
