//! Generalized linear mixed-effects (`meglm`, `melogit`, `meprobit`, `mecloglog`,
//! `meologit`, `meoprobit`, `mepoisson`, `menbreg`) engine.
//!
//! Uses:
//! - Recursive nested multivariate adaptive Gauss–Hermite quadrature (`mvaghermite`,
//!   `mcaghermite`, `pcaghermite`, `ghermite`) following Pinheiro & Chao (2006)
//!   for arbitrary nesting depth (2-level, 3-level, 4-level, ...).
//! - Exact joint Laplace approximation (`laplace`, `pclaplace`) for crossed-effects
//!   models (`|| _all: R.var`) and when explicitly requested.
//! - Exact baseline GLM fit for smart starting values and LR test footer.

use std::collections::{BTreeMap, HashMap};

use crate::dataset::{Cell, Dataset};
use crate::erm::{cholesky_lower_mat, gauss_hermite_prob};
use crate::errors::rc_err;
use crate::regression::{
    chi2_sf, expand_rhs_design_with_cons, invert_matrix, jacobi_eigen_symmetric, ln_normal_cdf,
    normal_cdf, normal_inv_cdf, normal_pdf, solve_linear_system, DesignTerm,
};

use super::parser::ParsedMeCommand;
use super::{
    IntMethod, MeCommand, MeFamily, MeFittedModel, MeGroupSummary, MeLink, MeResidualResult,
    MeSurvDist, MeVce, PwScale, ReCovResult, ReCovType, ResidualCovSpec,
};

const TWO_PI: f64 = std::f64::consts::TAU;

// ---------------------------------------------------------------------------
// Data structures
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct SvyGlmmInfo {
    /// Dataset column index of PSU variable (`None` for single-stage observation/cluster PSUs).
    pub psu_col: Option<usize>,
    /// Dataset column index of strata variable (`None` if unstratified).
    pub strata_col: Option<usize>,
    /// Per-dataset-row PSU key (supports numeric and string PSU vars).
    pub psu_keys: Vec<String>,
    /// Per-dataset-row stratum key (supports numeric and string strata vars; empty string if unstratified).
    pub strata_keys: Vec<String>,
    /// Optional subpopulation indicator mask (length = dataset row count).
    pub subpop_mask: Option<Vec<bool>>,
}

#[derive(Debug, Clone)]
pub struct GlmmObs {
    pub row: usize,
    pub y: f64,
    pub y2: f64,
    /// `0=uncensored, 1=left, 2=right, 3=interval` (for `Tobit` / `Intreg`)
    pub censor_kind: u8,
    pub t0: f64,
    pub t1: f64,
    pub ln_t1: f64,
    pub fail: bool,
    pub cat_idx: usize,
    pub n_trials: f64,
    pub offset: f64,
    pub log_const: f64,
    pub x: Vec<f64>,
    pub w1: f64,
    /// For nested models: RE design vector `z` at each equation index
    pub z_by_eq: Vec<Vec<f64>>,
    /// For nested models: concatenated RE design vector `z` per unique hierarchy level
    pub z_by_lvl: Vec<Vec<f64>>,
    /// For crossed models: `(global_col_idx, z_val)` sparse entries
    pub crossed_z: Vec<(usize, f64)>,
}

#[derive(Debug, Clone)]
pub struct GlmmNode {
    /// Hierarchy level index (`0..ivars.len()`), NOT RE equation index.
    pub lvl_idx: usize,
    pub q: usize,
    pub sg_global_id: usize,
    pub w: f64,
    pub children: Vec<GlmmNode>,
    pub obs: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct GlmmReLayout {
    pub eq_idx: usize,
    pub q: usize,
    pub cov_type: ReCovType,
    pub is_r_factor: bool,
    pub offset: usize,
    pub n_params: usize,
    /// Fixed covariance matrix for `cov(fixed(mat))`
    pub fixed_cov: Option<Vec<Vec<f64>>>,
    /// Free entry pattern for `cov(fixed(mat))` with `.` entries
    pub pattern_mat: Option<Vec<Vec<i32>>>,
    pub pattern_map: Vec<i32>,
    /// For crossed models: list of global column ranges `(start, len)` belonging to this equation
    pub crossed_ranges: Vec<(usize, usize)>,
    /// For crossed models: group key string corresponding to each `sg_id` in `crossed_ranges`
    pub crossed_keys: Vec<String>,
    /// For crossed `R.var` with `cov(exchangeable)`: sorted `R.var` category keys mapped to columns `0..q`
    pub crossed_r_keys: Vec<String>,
}

/// Precomputed row-major tensor-product Gauss-Hermite quadrature grid.
#[derive(Debug, Clone)]
pub struct FlatQuadGrid {
    pub n_pts: usize,
    /// Row-major `n_pts * q` nodes `z_k`.
    pub nodes: Vec<f64>,
    /// Length `n_pts`: `log(w_k) + 0.5 * ||z_k||^2` (for adaptive quadrature).
    pub log_w_adj: Vec<f64>,
    /// Length `n_pts`: `log(w_k)` (for non-adaptive `IntMethod::Ghermite`).
    pub log_w: Vec<f64>,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct GlmmCache {
    pub family: MeFamily,
    pub link: MeLink,
    pub obs: Vec<GlmmObs>,
    pub top_nodes: Vec<GlmmNode>,
    pub re_layouts: Vec<GlmmReLayout>,
    /// RE equation indices belonging to each unique hierarchy level (`0..ivars.len()`)
    pub lvl_eqs: Vec<Vec<usize>>,
    pub p_fe: usize,
    pub n_aux: usize,
    pub n_cuts: usize,
    pub categories: Vec<f64>,
    pub non_omitted_fe_idx: Vec<usize>,
    pub int_method: IntMethod,
    pub int_points: usize,
    pub is_crossed: bool,
    pub crossed_total_q: usize,
    pub total_sg_per_eq: Vec<usize>,
    /// Fitted parameter vector in optimization metric: `[beta, aux_opt, re_opt]`
    pub opt_params: Vec<f64>,
    pub n_obs_eff: f64,
    pub gh_nodes: Vec<f64>,
    pub gh_weights: Vec<f64>,
    pub lvl_grids: Vec<FlatQuadGrid>,
    pub has_weights: bool,
    pub is_pweight: bool,
    pub top_level_var: String,
    pub depvar_col: usize,
    pub offset_col: Option<usize>,
    pub offset_is_log: bool,
    pub binomial_col: Option<usize>,
    pub binomial_const: Option<f64>,
    /// Cached cluster-level EB modes (crossed models)
    pub crossed_modes: Vec<f64>,
    pub crossed_ses: Vec<f64>,
    /// Parametric survival metadata (`mestreg`)
    pub surv_dist: Option<MeSurvDist>,
    pub surv_aft: bool,
    pub t_col: Option<usize>,
    pub t0_col: Option<usize>,
    pub d_col: Option<usize>,
}

// ---------------------------------------------------------------------------
// Math helpers
// ---------------------------------------------------------------------------

#[inline]
fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

#[inline]
fn log1p_exp(x: f64) -> f64 {
    if x > 35.0 {
        x
    } else if x < -35.0 {
        x.exp()
    } else {
        (1.0 + x.exp()).ln()
    }
}

fn logsumexp(xs: &[f64]) -> f64 {
    let mut m = f64::NEG_INFINITY;
    for &x in xs {
        if x > m {
            m = x;
        }
    }
    if !m.is_finite() {
        return -1e30;
    }
    let s: f64 = xs.iter().map(|&x| (x - m).exp()).sum();
    m + s.ln()
}

fn ln_gamma(x: f64) -> f64 {
    // Lanczos approximation (g=7, n=9) accurate to ~15 digits
    #[allow(clippy::excessive_precision)]
    const C: [f64; 9] = [
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    ];
    if x < 0.5 {
        let s = (std::f64::consts::PI * x).sin().abs().max(1e-300);
        std::f64::consts::PI.ln() - s.ln() - ln_gamma(1.0 - x)
    } else {
        let xm1 = x - 1.0;
        let mut a = C[0];
        for (i, &c) in C.iter().enumerate().skip(1) {
            a += c / (xm1 + i as f64);
        }
        let t = xm1 + 7.5;
        0.5 * TWO_PI.ln() + (xm1 + 0.5) * t.ln() - t + a.ln()
    }
}

/// Regularized upper incomplete gamma function `Q(k, x) = Gamma(k, x) / Gamma(k)`.
fn gamma_q(k: f64, x: f64) -> f64 {
    if k <= 0.0 {
        return 0.0;
    }
    if x <= 0.0 {
        return 1.0;
    }
    let gln = ln_gamma(k);
    if x < k + 1.0 {
        // Series for P(k, x)
        let mut ap = k;
        let mut sum = 1.0 / k;
        let mut del = sum;
        for _ in 0..200 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-14 {
                break;
            }
        }
        let p = sum * (-x + k * x.ln() - gln).exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Modified Lentz continued fraction for Q(k, x)
        let fpmin = 1e-300_f64;
        let mut b = x + 1.0 - k;
        let mut c = 1.0 / fpmin;
        let mut d = 1.0 / b.max(fpmin);
        let mut h = d;
        for i in 1..=200 {
            let an = -(i as f64) * (i as f64 - k);
            b += 2.0;
            d = an * d + b;
            if d.abs() < fpmin { d = fpmin; }
            c = b + an / c;
            if c.abs() < fpmin { c = fpmin; }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-14 {
                break;
            }
        }
        ((-x + k * x.ln() - gln).exp() * h).clamp(0.0, 1.0)
    }
}

/// Stable `ln(Phi(z_hi) - Phi(z_lo))`, `(P, d1_ll/d_eta, neg_d2_ll/d_eta2)` for normal interval.
#[inline]
fn normal_interval_ll_d1_nd2(y1: f64, y2: f64, eta: f64, sigma: f64) -> (f64, f64, f64) {
    let zh = (y2 - eta) / sigma;
    let zl = (y1 - eta) / sigma;
    let p_raw = if zl > 0.0 && zh > 0.0 {
        normal_cdf(-zl) - normal_cdf(-zh)
    } else {
        normal_cdf(zh) - normal_cdf(zl)
    };
    let p = p_raw.max(1e-300);
    let fh = normal_pdf(zh);
    let fl = normal_pdf(zl);
    let d1 = -(fh - fl) / (sigma * p);
    let d2_num = (zh * fh - zl * fl) / (sigma * sigma * p);
    let nd2 = (d2_num + d1 * d1).max(0.0);
    (p.ln(), d1, nd2)
}

/// Survival observation log-likelihood `(ln_g, ln_S)` at time `t` for `MeSurvDist`.
#[inline]
fn surv_ln_g_ln_s(dist: MeSurvDist, aft: bool, t: f64, ln_t: f64, eta: f64, aux_vals: &[f64]) -> (f64, f64) {
    if t <= 0.0 {
        return (0.0, 0.0);
    }
    match dist {
        MeSurvDist::Exponential => {
            let e = if aft { -eta } else { eta };
            let ln_s = -(e + ln_t).clamp(-700.0, 50.0).exp();
            let ln_g = e + ln_s;
            (ln_g, ln_s)
        }
        MeSurvDist::Weibull => {
            let ln_p = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0);
            let p = ln_p.exp();
            let e = if aft { -p * eta } else { eta };
            let ln_s = -(e + p * ln_t).clamp(-700.0, 50.0).exp();
            let ln_g = ln_p + e + (p - 1.0) * ln_t + ln_s;
            (ln_g, ln_s)
        }
        MeSurvDist::Lognormal => {
            let lns = aux_vals.first().copied().unwrap_or(0.0).clamp(-12.0, 12.0);
            let s = lns.exp();
            let z = (ln_t - eta) / s;
            let ln_s = ln_normal_cdf(-z.clamp(-30.0, 30.0));
            let ln_g = -ln_t - lns - 0.5 * TWO_PI.ln() - 0.5 * z * z;
            (ln_g, ln_s)
        }
        MeSurvDist::Loglogistic => {
            let lng = aux_vals.first().copied().unwrap_or(0.0).clamp(-12.0, 12.0);
            let g = lng.exp();
            let z = (ln_t - eta) / g;
            let l1p = log1p_exp(z);
            let ln_s = -l1p;
            let ln_g = -lng - ln_t + z - 2.0 * l1p;
            (ln_g, ln_s)
        }
        MeSurvDist::Gamma => {
            // Stata 19 2-parameter gamma AFT: k = exp(-2*logs), scale = exp(eta)/k
            let logs = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0);
            let k = (-2.0 * logs).exp();
            let ec = eta.clamp(-40.0, 40.0);
            let x = (k.ln() + ln_t - ec).clamp(-700.0, 700.0).exp();
            let ln_s = gamma_q(k, x).max(1e-300).ln();
            let ln_g = k * (k.ln() - ec) + (k - 1.0) * ln_t - x - ln_gamma(k);
            (ln_g, ln_s)
        }
    }
}

/// Fast survival `(ll, d1, nd2)` for `obs_ll_d1_nd2`.
#[inline]
fn surv_obs_ll_d1_nd2(
    dist: MeSurvDist,
    aft: bool,
    obs: &GlmmObs,
    eta: f64,
    aux_vals: &[f64],
) -> (f64, f64, f64) {
    let d = if obs.fail { 1.0 } else { 0.0 };
    match dist {
        MeSurvDist::Exponential => {
            let e = if aft { -eta } else { eta };
            let l1 = (e + obs.ln_t1).clamp(-700.0, 50.0).exp();
            let l0 = if obs.t0 > 0.0 {
                (e + obs.t0.ln()).clamp(-700.0, 50.0).exp()
            } else {
                0.0
            };
            let ldt = (l1 - l0).max(0.0);
            let d1 = if aft { -(d - ldt) } else { d - ldt };
            (d * e - ldt, d1, ldt)
        }
        MeSurvDist::Weibull => {
            let ln_p = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0);
            let p = ln_p.exp();
            let e = if aft { -p * eta } else { eta };
            let l1 = (e + p * obs.ln_t1).clamp(-700.0, 50.0).exp();
            let l0 = if obs.t0 > 0.0 {
                (e + p * obs.t0.ln()).clamp(-700.0, 50.0).exp()
            } else {
                0.0
            };
            let ldt = (l1 - l0).max(0.0);
            let ll = d * (ln_p + e + (p - 1.0) * obs.ln_t1) - ldt;
            if aft {
                (ll, -p * (d - ldt), (p * p * ldt).max(0.0))
            } else {
                (ll, d - ldt, ldt.max(0.0))
            }
        }
        _ => {
            let eval_ll = |ev_e: f64| -> f64 {
                let (ln_g, ln_s) = surv_ln_g_ln_s(dist, aft, obs.t1, obs.ln_t1, ev_e, aux_vals);
                let ln_s0 = if obs.t0 > 0.0 {
                    surv_ln_g_ln_s(dist, aft, obs.t0, obs.t0.ln(), ev_e, aux_vals).1
                } else {
                    0.0
                };
                if obs.fail { ln_g - ln_s0 } else { ln_s - ln_s0 }
            };
            let ll = eval_ll(eta);
            let h = 1e-4;
            let lp = eval_ll(eta + h);
            let lm = eval_ll(eta - h);
            (ll, (lp - lm) / (2.0 * h), (-(lp - 2.0 * ll + lm) / (h * h)).max(0.0))
        }
    }
}

fn chol_logdet(a: &[Vec<f64>]) -> Option<(Vec<Vec<f64>>, f64)> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    let mut ld = 0.0;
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
                let d = s.sqrt();
                l[i][j] = d;
                ld += 2.0 * d.ln();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some((l, ld))
}

fn solve_lower(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut x = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for j in 0..i {
            s -= l[i][j] * x[j];
        }
        x[i] = s / l[i][i];
    }
    x
}

fn invert_lower(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let mut linv = vec![vec![0.0; n]; n];
    for i in 0..n {
        let mut e = vec![0.0; n];
        e[i] = 1.0;
        let col = solve_lower(l, &e);
        for j in i..n {
            linv[j][i] = col[j];
        }
    }
    linv
}

fn symmetrize(a: &mut [Vec<f64>]) {
    let n = a.len();
    for i in 0..n {
        for j in (i + 1)..n {
            let v = 0.5 * (a[i][j] + a[j][i]);
            a[i][j] = v;
            a[j][i] = v;
        }
    }
}

fn pinv_symmetric(a: &[Vec<f64>], tol_rel: f64) -> Vec<Vec<f64>> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    let mut sym = a.to_vec();
    symmetrize(&mut sym);
    let (evals, evecs) = jacobi_eigen_symmetric(&sym);
    let max_ev = evals.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
    let thresh = max_ev * tol_rel;
    let mut out = vec![vec![0.0; n]; n];
    for k in 0..n {
        if evals[k].abs() > thresh {
            let inv = 1.0 / evals[k];
            for i in 0..n {
                for j in 0..n {
                    out[i][j] += inv * evecs[i][k] * evecs[j][k];
                }
            }
        }
    }
    symmetrize(&mut out);
    out
}

fn mat_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter()
        .map(|row| row.iter().zip(x.iter()).map(|(u, v)| u * v).sum())
        .collect()
}

#[inline]
fn dot_slice(a: &[f64], b: &[f64]) -> f64 {
    match a.len() {
        0 => 0.0,
        1 => a[0] * b[0],
        2 => a[0] * b[0] + a[1] * b[1],
        3 => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
        4 => a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3],
        _ => a.iter().zip(b.iter()).map(|(x, y)| x * y).sum(),
    }
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    dot_slice(a, b)
}

fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    if m == 0 || b.is_empty() {
        return Vec::new();
    }
    let k = a[0].len();
    let n = b[0].len();
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for r in 0..k {
            let air = a[i][r];
            if air == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += air * b[r][j];
            }
        }
    }
    out
}

fn mat_mul_t_right(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let n = b.len();
    if m == 0 || n == 0 {
        return vec![vec![0.0; n]; m];
    }
    let k = a[0].len();
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for j in 0..n {
            let mut s = 0.0;
            for r in 0..k {
                s += a[i][r] * b[j][r];
            }
            out[i][j] = s;
        }
    }
    out
}

fn logit_clamped(p: f64) -> f64 {
    let q = p.clamp(1e-6, 1.0 - 1e-6);
    (q / (1.0 - q)).ln()
}

// ---------------------------------------------------------------------------
// Family × Link observation log-likelihood, 1st & 2nd derivatives wrt eta
// ---------------------------------------------------------------------------

/// Incomplete beta integral `B_{2/3, 2/3}(x) = \int_0^x t^{-1/3} (1-t)^{-1/3} dt`.
/// Substitutes `t = u^3` so `dt = 3 u^2 du` removes the `t^{-1/3}` singularity at `t = 0`:
/// `B_{2/3, 2/3}(x) = 3 \int_0^{x^{1/3}} u (1 - u^3)^{-1/3} du`, using symmetry around `x = 0.5`.
pub fn beta_2_3_inc(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    // 16-point Gauss-Legendre nodes/weights on [-1, 1]
    const GL_X: [f64; 16] = [
        -0.9894009349916499, -0.9445750230732326, -0.8656312023878318, -0.755_404_408_355_003,
        -0.6178762444026438, -0.4580167776572274, -0.2816035507792589, -0.0950125098376374,
         0.0950125098376374,  0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
         0.755_404_408_355_003,  0.8656312023878318,  0.9445750230732326,  0.9894009349916499,
    ];
    const GL_W: [f64; 16] = [
        0.0271524594117541, 0.0622535239386479, 0.0951585116824928, 0.1246289712555339,
        0.1495959888165767, 0.1691565193950025, 0.1826034150449236, 0.1894506104550685,
        0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
        0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
    ];
    let int_0_to = |upper_x: f64| -> f64 {
        if upper_x <= 0.0 {
            return 0.0;
        }
        let b = upper_x.cbrt();
        let half = 0.5 * b;
        let mut s = 0.0;
        for i in 0..16 {
            let u = half * (GL_X[i] + 1.0);
            let one_m_u3 = (1.0 - u * u * u).max(1e-18);
            s += GL_W[i] * u * one_m_u3.powf(-1.0 / 3.0);
        }
        3.0 * half * s
    };
    if x <= 0.5 {
        int_0_to(x)
    } else {
        // B_{2/3, 2/3}(1) = 2 * B_{2/3, 2/3}(0.5)
        let half_b = int_0_to(0.5);
        2.0 * half_b - int_0_to(1.0 - x)
    }
}

/// Anscombe variance-stabilizing integral `\int_0^x t^{-1/3}(1 + \alpha t)^{-1/3} dt`
/// evaluated via substitution `t = u^3` (`3 \int_0^{x^{1/3}} u (1 + \alpha u^3)^{-1/3} du`).
fn nb_anscombe_int(x: f64, alpha: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    const GL_X: [f64; 16] = [
        -0.9894009349916499, -0.9445750230732326, -0.8656312023878318, -0.755_404_408_355_003,
        -0.6178762444026438, -0.4580167776572274, -0.2816035507792589, -0.0950125098376374,
         0.0950125098376374,  0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
         0.755_404_408_355_003,  0.8656312023878318,  0.9445750230732326,  0.9894009349916499,
    ];
    const GL_W: [f64; 16] = [
        0.0271524594117541, 0.0622535239386479, 0.0951585116824928, 0.1246289712555339,
        0.1495959888165767, 0.1691565193950025, 0.1826034150449236, 0.1894506104550685,
        0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
        0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
    ];
    let b = x.cbrt();
    let half = 0.5 * b;
    let mut s = 0.0;
    for i in 0..16 {
        let u = half * (GL_X[i] + 1.0);
        s += GL_W[i] * u * (1.0 + alpha * u * u * u).max(1e-18).powf(-1.0 / 3.0);
    }
    3.0 * half * s
}

/// Evaluate marginal expected outcome `E_u[g^{-1}(xb + u)]` via Gauss-Hermite quadrature
/// (analytic for log link).
pub fn eval_glmm_marginal_mu(
    family: MeFamily,
    link: MeLink,
    xb: f64,
    v_re: f64,
    n_trials: f64,
    aux_vals: &[f64],
    outcome_idx: Option<usize>,
    gh_z: &[f64],
    gh_w: &[f64],
) -> f64 {
    let sd_re = v_re.max(0.0).sqrt();
    if family == MeFamily::Ordinal {
        let c_idx = outcome_idx.unwrap_or(0);
        if sd_re < 1e-12 {
            let fh = if c_idx >= aux_vals.len() { 1.0 } else { cum_cdf(link, aux_vals[c_idx] - xb) };
            let fl = if c_idx == 0 { 0.0 } else { cum_cdf(link, aux_vals[c_idx - 1] - xb) };
            return (fh - fl).clamp(0.0, 1.0);
        }
        let mut acc = 0.0;
        for (&z, &w) in gh_z.iter().zip(gh_w.iter()) {
            let eta = xb + sd_re * z;
            let fh = if c_idx >= aux_vals.len() { 1.0 } else { cum_cdf(link, aux_vals[c_idx] - eta) };
            let fl = if c_idx == 0 { 0.0 } else { cum_cdf(link, aux_vals[c_idx - 1] - eta) };
            acc += w * (fh - fl).clamp(0.0, 1.0);
        }
        return acc.clamp(0.0, 1.0);
    }
    let mu = if link == MeLink::Log {
        (xb + 0.5 * v_re.max(0.0)).clamp(-40.0, 40.0).exp()
    } else if link == MeLink::Identity || sd_re < 1e-12 {
        inv_link(link, xb)
    } else {
        let mut acc = 0.0;
        for (&z, &w) in gh_z.iter().zip(gh_w.iter()) {
            acc += w * inv_link(link, xb + sd_re * z);
        }
        acc
    };
    if family == MeFamily::Binomial {
        mu * n_trials
    } else {
        mu
    }
}

/// Public wrapper around Gauss-Hermite quadrature nodes/weights for standard normal.
pub fn glmm_gh_prob(n_pts: usize) -> (Vec<f64>, Vec<f64>) {
    gauss_hermite_prob(n_pts)
}

/// Inverse link function `mu = g^{-1}(eta)`.
pub fn inv_link(link: MeLink, eta: f64) -> f64 {
    match link {
        MeLink::Identity => eta,
        MeLink::Log => eta.clamp(-40.0, 40.0).exp(),
        MeLink::Logit => sigmoid(eta.clamp(-40.0, 40.0)),
        MeLink::Probit => normal_cdf(eta.clamp(-12.0, 12.0)),
        MeLink::Cloglog => {
            let e = eta.clamp(-40.0, 20.0).exp();
            if e > 36.0 {
                1.0
            } else {
                -((-e).exp_m1())
            }
        }
    }
}

/// Cumulative link function `F(z)` for ordinal/binary models.
fn cum_cdf(link: MeLink, z: f64) -> f64 {
    match link {
        MeLink::Logit => sigmoid(z.clamp(-40.0, 40.0)),
        MeLink::Probit => normal_cdf(z.clamp(-12.0, 12.0)),
        MeLink::Cloglog => {
            let e = z.clamp(-40.0, 20.0).exp();
            if e > 36.0 { 1.0 } else { -((-e).exp_m1()) }
        }
        _ => sigmoid(z.clamp(-40.0, 40.0)),
    }
}

/// Unpack ordered cutpoints from unconstrained opt vector (`cut1, ln(d2), ln(d3), ...`).
fn unpack_cuts(aux_opt: &[f64]) -> Vec<f64> {
    let mut cuts = Vec::with_capacity(aux_opt.len());
    let mut prev = 0.0;
    for (i, &v) in aux_opt.iter().enumerate() {
        let c = if i == 0 {
            v
        } else {
            prev + v.clamp(-15.0, 15.0).exp()
        };
        cuts.push(c);
        prev = c;
    }
    cuts
}

/// Compute `(ll, d_ll/d_eta, neg_d2_ll/d_eta2)` for a single observation.
#[inline]
fn obs_ll_d1_nd2(
    family: MeFamily,
    link: MeLink,
    obs: &GlmmObs,
    eta: f64,
    aux_vals: &[f64],
) -> (f64, f64, f64) {
    match family {
        MeFamily::Gaussian => {
            let var_e = if let Some(&lns) = aux_vals.first() {
                (2.0 * lns.clamp(-18.0, 18.0)).exp()
            } else {
                1.0
            };
            let mu = inv_link(link, eta);
            let r = obs.y - mu;
            let ll = -0.5 * (TWO_PI.ln() + var_e.ln() + r * r / var_e);
            if link == MeLink::Identity {
                (ll, r / var_e, 1.0 / var_e)
            } else {
                let dmu = mu; // log link
                (ll, r * dmu / var_e, ((dmu * dmu - r * dmu) / var_e).max(0.0))
            }
        }
        MeFamily::Bernoulli | MeFamily::Binomial => {
            let y = obs.y;
            let n = if family == MeFamily::Bernoulli { 1.0 } else { obs.n_trials };
            let log_binom = if family == MeFamily::Binomial {
                obs.log_const
            } else {
                0.0
            };
            match link {
                MeLink::Logit => {
                    let p = sigmoid(eta);
                    let ll = log_binom + y * eta - n * log1p_exp(eta);
                    let d1 = y - n * p;
                    let nd2 = n * p * (1.0 - p);
                    (ll, d1, nd2.max(0.0))
                }
                MeLink::Probit => {
                    let z = eta.clamp(-12.0, 12.0);
                    let phi = normal_pdf(z);
                    let p = normal_cdf(z).clamp(1e-15, 1.0 - 1e-15);
                    let q = (1.0 - p).clamp(1e-15, 1.0);
                    let ln_p = ln_normal_cdf(z);
                    let ln_q = ln_normal_cdf(-z);
                    let ll = log_binom + y * ln_p + (n - y) * ln_q;
                    let r1 = phi / p;
                    let r0 = phi / q;
                    let d1 = y * r1 - (n - y) * r0;
                    let nd2 = y * (r1 * (z + r1)) + (n - y) * (r0 * (r0 - z));
                    (ll, d1, nd2.max(0.0))
                }
                MeLink::Cloglog => {
                    let e = eta.clamp(-35.0, 15.0).exp();
                    let s = (-e).exp().clamp(1e-300, 1.0);
                    let p = (-(-e).exp_m1()).max(1e-300);
                    let ln_q = -e;
                    let ln_p = if e < 1e-6 {
                        eta.clamp(-35.0, 15.0) - 0.5 * e
                    } else {
                        p.ln()
                    };
                    let ll = log_binom + y * ln_p + (n - y) * ln_q;
                    // d(ln p)/d(eta) = e * s / p; analytic limit as e->0 is 1 - e/2
                    let g1 = if e < 1e-6 { 1.0 - 0.5 * e } else { e * s / p };
                    let d1 = y * g1 - (n - y) * e;
                    // d^2(ln p)/d(eta)^2 = g1 * (1 - e - g1)
                    let nd2 = (n - y) * e - y * g1 * (1.0 - e - g1);
                    (ll, d1, nd2.max(0.0))
                }
                _ => {
                    let p = sigmoid(eta);
                    let ll = log_binom + y * eta - n * log1p_exp(eta);
                    (ll, y - n * p, n * p * (1.0 - p))
                }
            }
        }
        MeFamily::Ordinal => {
            let k_idx = obs.cat_idx;
            let k_cuts = aux_vals.len();
            let f_hi = if k_idx >= k_cuts {
                1.0
            } else {
                cum_cdf(link, aux_vals[k_idx] - eta)
            };
            let f_lo = if k_idx == 0 {
                0.0
            } else {
                cum_cdf(link, aux_vals[k_idx - 1] - eta)
            };
            let p = (f_hi - f_lo).max(1e-15);
            let ll = p.ln();
            // Numerical 1st & 2nd derivatives wrt eta for rock-solid ordinal stability
            let h = 1e-4;
            let eval_p = |e_val: f64| -> f64 {
                let fh = if k_idx >= k_cuts { 1.0 } else { cum_cdf(link, aux_vals[k_idx] - e_val) };
                let fl = if k_idx == 0 { 0.0 } else { cum_cdf(link, aux_vals[k_idx - 1] - e_val) };
                (fh - fl).max(1e-15).ln()
            };
            let lp = eval_p(eta + h);
            let lm = eval_p(eta - h);
            let d1 = (lp - lm) / (2.0 * h);
            let nd2 = (-(lp - 2.0 * ll + lm) / (h * h)).max(0.0);
            (ll, d1, nd2)
        }
        MeFamily::Poisson => {
            let ec = eta.clamp(-35.0, 25.0);
            let mu = ec.exp();
            let ll = obs.y * ec - mu + obs.log_const;
            (ll, obs.y - mu, mu)
        }
        MeFamily::NbinomialMean => {
            let ec = eta.clamp(-35.0, 25.0);
            let mu = ec.exp();
            let alpha = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
            let r = 1.0 / alpha.max(1e-12);
            let y = obs.y;
            let ll = ln_gamma(y + r) - ln_gamma(r) + obs.log_const
                + r * (r / (r + mu)).ln()
                + y * (mu / (r + mu)).ln();
            let denom = r + mu;
            let d1 = r * (y - mu) / denom;
            let nd2 = r * mu * (r + y) / (denom * denom);
            (ll, d1, nd2.max(0.0))
        }
        MeFamily::NbinomialConstant => {
            let ec = eta.clamp(-35.0, 25.0);
            let mu = ec.exp();
            let delta = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
            let r = (mu / delta.max(1e-12)).max(1e-12);
            let y = obs.y;
            let ll = ln_gamma(y + r) - ln_gamma(r) + obs.log_const
                - r * (1.0 + delta).ln()
                + y * (delta / (1.0 + delta)).ln();
            let h = 1e-4;
            let ev = |ev_e: f64| -> f64 {
                let m = ev_e.clamp(-35.0, 25.0).exp();
                let rv = (m / delta.max(1e-12)).max(1e-12);
                ln_gamma(y + rv) - ln_gamma(rv) + obs.log_const
                    - rv * (1.0 + delta).ln()
                    + y * (delta / (1.0 + delta)).ln()
            };
            let lp = ev(eta + h);
            let lm = ev(eta - h);
            (ll, (lp - lm) / (2.0 * h), (-(lp - 2.0 * ll + lm) / (h * h)).max(0.0))
        }
        MeFamily::Gamma => {
            let mu = inv_link(link, eta).max(1e-12);
            let logs = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0);
            let k = (-2.0 * logs).exp();
            let y = obs.y.max(1e-12);
            let ll = k * (k * y / mu).ln() - ln_gamma(k) + obs.log_const - k * y / mu;
            if link == MeLink::Log {
                let d1 = k * (y / mu - 1.0);
                let nd2 = k * y / mu;
                (ll, d1, nd2.max(0.0))
            } else {
                let h = 1e-4;
                let ev = |ev_e: f64| -> f64 {
                    let m = inv_link(link, ev_e).max(1e-12);
                    k * (k * y / m).ln() - ln_gamma(k) + obs.log_const - k * y / m
                };
                let lp = ev(eta + h);
                let lm = ev(eta - h);
                (ll, (lp - lm) / (2.0 * h), (-(lp - 2.0 * ll + lm) / (h * h)).max(0.0))
            }
        }
        MeFamily::Tobit | MeFamily::Intreg => {
            let lns = aux_vals.first().copied().unwrap_or(0.0).clamp(-18.0, 18.0);
            let sigma = lns.exp();
            match obs.censor_kind {
                0 => {
                    let r = obs.y - eta;
                    let var_e = sigma * sigma;
                    let ll = -0.5 * (TWO_PI.ln() + 2.0 * lns + r * r / var_e);
                    (ll, r / var_e, 1.0 / var_e)
                }
                1 => {
                    // Left-censored: P(Y* <= y2)
                    let z = ((obs.y2 - eta) / sigma).clamp(-30.0, 30.0);
                    let ll = ln_normal_cdf(z);
                    let p = normal_cdf(z).max(1e-300);
                    let r = if z < -8.0 { -z } else { normal_pdf(z) / p };
                    let d1 = -r / sigma;
                    let nd2 = (r * (z + r) / (sigma * sigma)).max(0.0);
                    (ll, d1, nd2)
                }
                2 => {
                    // Right-censored: P(Y* >= y)
                    let z = ((eta - obs.y) / sigma).clamp(-30.0, 30.0);
                    let ll = ln_normal_cdf(z);
                    let p = normal_cdf(z).max(1e-300);
                    let r = if z < -8.0 { -z } else { normal_pdf(z) / p };
                    let d1 = r / sigma;
                    let nd2 = (r * (z + r) / (sigma * sigma)).max(0.0);
                    (ll, d1, nd2)
                }
                _ => {
                    // Interval-censored: P(y <= Y* <= y2)
                    normal_interval_ll_d1_nd2(obs.y, obs.y2, eta, sigma)
                }
            }
        }
        MeFamily::Survival => {
            let (dist, aft) = match obs.cat_idx {
                1 => (MeSurvDist::Exponential, false),
                2 => (MeSurvDist::Exponential, true),
                3 => (MeSurvDist::Weibull, false),
                4 => (MeSurvDist::Weibull, true),
                5 => (MeSurvDist::Lognormal, true),
                6 => (MeSurvDist::Loglogistic, true),
                _ => (MeSurvDist::Gamma, true),
            };
            surv_obs_ll_d1_nd2(dist, aft, obs, eta, aux_vals)
        }
    }
}

/// Fast log-likelihood-only kernel (skips derivatives and redundant special-function calls).
#[inline]
fn obs_ll_only(
    family: MeFamily,
    link: MeLink,
    obs: &GlmmObs,
    eta: f64,
    aux_vals: &[f64],
) -> f64 {
    match family {
        MeFamily::Gaussian => {
            let lns = aux_vals.first().copied().unwrap_or(0.0).clamp(-18.0, 18.0);
            let var_e = (2.0 * lns).exp();
            let mu = inv_link(link, eta);
            let r = obs.y - mu;
            -0.5 * (TWO_PI.ln() + 2.0 * lns + r * r / var_e)
        }
        MeFamily::Bernoulli | MeFamily::Binomial => {
            let y = obs.y;
            let n = if family == MeFamily::Bernoulli { 1.0 } else { obs.n_trials };
            let log_binom = if family == MeFamily::Binomial {
                obs.log_const
            } else {
                0.0
            };
            match link {
                MeLink::Probit => {
                    let z = eta.clamp(-12.0, 12.0);
                    log_binom + y * ln_normal_cdf(z) + (n - y) * ln_normal_cdf(-z)
                }
                MeLink::Cloglog => {
                    let ec = eta.clamp(-35.0, 15.0);
                    let e = ec.exp();
                    let ln_q = -e;
                    let ln_p = if e < 1e-6 {
                        ec - 0.5 * e
                    } else {
                        (-(-e).exp_m1()).max(1e-300).ln()
                    };
                    log_binom + y * ln_p + (n - y) * ln_q
                }
                _ => log_binom + y * eta - n * log1p_exp(eta),
            }
        }
        MeFamily::Ordinal => {
            let k_idx = obs.cat_idx;
            let k_cuts = aux_vals.len();
            let f_hi = if k_idx >= k_cuts {
                1.0
            } else {
                cum_cdf(link, aux_vals[k_idx] - eta)
            };
            let f_lo = if k_idx == 0 {
                0.0
            } else {
                cum_cdf(link, aux_vals[k_idx - 1] - eta)
            };
            (f_hi - f_lo).max(1e-15).ln()
        }
        MeFamily::Poisson => {
            let ec = eta.clamp(-35.0, 25.0);
            obs.y * ec - ec.exp() + obs.log_const
        }
        MeFamily::NbinomialMean => {
            let ec = eta.clamp(-35.0, 25.0);
            let mu = ec.exp();
            let alpha = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
            let r = 1.0 / alpha.max(1e-12);
            let y = obs.y;
            ln_gamma(y + r) - ln_gamma(r) + obs.log_const
                + r * (r / (r + mu)).ln()
                + y * (mu / (r + mu)).ln()
        }
        MeFamily::NbinomialConstant => {
            let ec = eta.clamp(-35.0, 25.0);
            let mu = ec.exp();
            let delta = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
            let r = (mu / delta.max(1e-12)).max(1e-12);
            let y = obs.y;
            ln_gamma(y + r) - ln_gamma(r) + obs.log_const
                - r * (1.0 + delta).ln()
                + y * (delta / (1.0 + delta)).ln()
        }
        MeFamily::Gamma => {
            let mu = inv_link(link, eta).max(1e-12);
            let logs = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0);
            let k = (-2.0 * logs).exp();
            let y = obs.y.max(1e-12);
            k * (k * y / mu).ln() - ln_gamma(k) + obs.log_const - k * y / mu
        }
        MeFamily::Tobit | MeFamily::Intreg => {
            let lns = aux_vals.first().copied().unwrap_or(0.0).clamp(-18.0, 18.0);
            let sigma = lns.exp();
            match obs.censor_kind {
                0 => {
                    let r = obs.y - eta;
                    let var_e = sigma * sigma;
                    -0.5 * (TWO_PI.ln() + 2.0 * lns + r * r / var_e)
                }
                1 => {
                    let z = ((obs.y2 - eta) / sigma).clamp(-30.0, 30.0);
                    ln_normal_cdf(z)
                }
                2 => {
                    let z = ((eta - obs.y) / sigma).clamp(-30.0, 30.0);
                    ln_normal_cdf(z)
                }
                _ => normal_interval_ll_d1_nd2(obs.y, obs.y2, eta, sigma).0,
            }
        }
        MeFamily::Survival => {
            let (dist, aft) = match obs.cat_idx {
                1 => (MeSurvDist::Exponential, false),
                2 => (MeSurvDist::Exponential, true),
                3 => (MeSurvDist::Weibull, false),
                4 => (MeSurvDist::Weibull, true),
                5 => (MeSurvDist::Lognormal, true),
                6 => (MeSurvDist::Loglogistic, true),
                _ => (MeSurvDist::Gamma, true),
            };
            surv_obs_ll_d1_nd2(dist, aft, obs, eta, aux_vals).0
        }
    }
}

/// Fast `(ll, d_ll/d_eta)` kernel for analytical gradient accumulation.
#[inline]
fn obs_ll_d1(
    family: MeFamily,
    link: MeLink,
    obs: &GlmmObs,
    eta: f64,
    aux_vals: &[f64],
) -> (f64, f64) {
    match family {
        MeFamily::Gaussian => {
            let lns = aux_vals.first().copied().unwrap_or(0.0).clamp(-18.0, 18.0);
            let var_e = (2.0 * lns).exp();
            let mu = inv_link(link, eta);
            let r = obs.y - mu;
            let ll = -0.5 * (TWO_PI.ln() + 2.0 * lns + r * r / var_e);
            if link == MeLink::Identity {
                (ll, r / var_e)
            } else {
                (ll, r * mu / var_e)
            }
        }
        MeFamily::Bernoulli | MeFamily::Binomial => {
            let y = obs.y;
            let n = if family == MeFamily::Bernoulli { 1.0 } else { obs.n_trials };
            let log_binom = if family == MeFamily::Binomial {
                obs.log_const
            } else {
                0.0
            };
            match link {
                MeLink::Probit => {
                    let z = eta.clamp(-12.0, 12.0);
                    let phi = normal_pdf(z);
                    let p = normal_cdf(z).clamp(1e-15, 1.0 - 1e-15);
                    let q = (1.0 - p).clamp(1e-15, 1.0);
                    let ll = log_binom + y * ln_normal_cdf(z) + (n - y) * ln_normal_cdf(-z);
                    (ll, y * (phi / p) - (n - y) * (phi / q))
                }
                MeLink::Cloglog => {
                    let ec = eta.clamp(-35.0, 15.0);
                    let e = ec.exp();
                    let s = (-e).exp().clamp(1e-300, 1.0);
                    let p = (-(-e).exp_m1()).max(1e-300);
                    let ln_q = -e;
                    let (ln_p, g1) = if e < 1e-6 {
                        (ec - 0.5 * e, 1.0 - 0.5 * e)
                    } else {
                        (p.ln(), e * s / p)
                    };
                    (log_binom + y * ln_p + (n - y) * ln_q, y * g1 - (n - y) * e)
                }
                _ => {
                    let p = sigmoid(eta);
                    (log_binom + y * eta - n * log1p_exp(eta), y - n * p)
                }
            }
        }
        MeFamily::Poisson => {
            let ec = eta.clamp(-35.0, 25.0);
            let mu = ec.exp();
            (obs.y * ec - mu + obs.log_const, obs.y - mu)
        }
        MeFamily::NbinomialMean => {
            let ec = eta.clamp(-35.0, 25.0);
            let mu = ec.exp();
            let alpha = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
            let r = 1.0 / alpha.max(1e-12);
            let y = obs.y;
            let denom = r + mu;
            let ll = ln_gamma(y + r) - ln_gamma(r) + obs.log_const
                + r * (r / denom).ln()
                + y * (mu / denom).ln();
            (ll, r * (y - mu) / denom)
        }
        MeFamily::Gamma if link == MeLink::Log => {
            let mu = inv_link(link, eta).max(1e-12);
            let logs = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0);
            let k = (-2.0 * logs).exp();
            let y = obs.y.max(1e-12);
            let ll = k * (k * y / mu).ln() - ln_gamma(k) + obs.log_const - k * y / mu;
            (ll, k * (y / mu - 1.0))
        }
        MeFamily::Tobit | MeFamily::Intreg if obs.censor_kind <= 2 => {
            let lns = aux_vals.first().copied().unwrap_or(0.0).clamp(-18.0, 18.0);
            let sigma = lns.exp();
            match obs.censor_kind {
                0 => {
                    let r = obs.y - eta;
                    let var_e = sigma * sigma;
                    (-0.5 * (TWO_PI.ln() + 2.0 * lns + r * r / var_e), r / var_e)
                }
                1 => {
                    let z = ((obs.y2 - eta) / sigma).clamp(-30.0, 30.0);
                    let ll = ln_normal_cdf(z);
                    let p = normal_cdf(z).max(1e-300);
                    let r = if z < -8.0 { -z } else { normal_pdf(z) / p };
                    (ll, -r / sigma)
                }
                _ => {
                    let z = ((eta - obs.y) / sigma).clamp(-30.0, 30.0);
                    let ll = ln_normal_cdf(z);
                    let p = normal_cdf(z).max(1e-300);
                    let r = if z < -8.0 { -z } else { normal_pdf(z) / p };
                    (ll, r / sigma)
                }
            }
        }
        _ => {
            let (ll, d1, _) = obs_ll_d1_nd2(family, link, obs, eta, aux_vals);
            (ll, d1)
        }
    }
}

// ---------------------------------------------------------------------------
// RE covariance unpacking (log-Cholesky parameterization)
// ---------------------------------------------------------------------------

fn unpack_glmm_re_cov(lay: &GlmmReLayout, theta_re: &[f64]) -> Vec<Vec<f64>> {
    let q = lay.q;
    let slice = &theta_re[lay.offset..lay.offset + lay.n_params];
    match &lay.cov_type {
        ReCovType::Identity => {
            let v = (2.0 * slice[0].clamp(-16.0, 16.0)).exp();
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                g[i][i] = v;
            }
            g
        }
        ReCovType::Independent => {
            let mut g = vec![vec![0.0; q]; q];
            if lay.is_r_factor {
                let v = (2.0 * slice[0].clamp(-16.0, 16.0)).exp();
                for i in 0..q {
                    g[i][i] = v;
                }
            } else {
                for i in 0..q {
                    g[i][i] = (2.0 * slice[i].clamp(-16.0, 16.0)).exp();
                }
            }
            g
        }
        ReCovType::Exchangeable => {
            let v = (2.0 * slice[0].clamp(-16.0, 16.0)).exp();
            let lo = if q > 1 { -1.0 / (q as f64 - 1.0) + 1e-4 } else { -0.9999 };
            let hi = 1.0 - 1e-4;
            let rho = lo + (hi - lo) * sigmoid(slice[1].clamp(-20.0, 20.0));
            let c = v * rho;
            let mut g = vec![vec![c; q]; q];
            for i in 0..q {
                g[i][i] = v;
            }
            g
        }
        ReCovType::Unstructured => {
            let mut l = vec![vec![0.0; q]; q];
            let mut k = 0usize;
            for i in 0..q {
                l[i][i] = slice[k].clamp(-14.0, 14.0).exp();
                k += 1;
            }
            for i in 0..q {
                for j in 0..i {
                    l[i][j] = slice[k].clamp(-1e4, 1e4);
                    k += 1;
                }
            }
            mat_mul_t_right(&l, &l)
        }
        ReCovType::Fixed(_) => {
            let mut g = if let Some(ref fm) = lay.fixed_cov {
                fm.clone()
            } else {
                let mut id = vec![vec![0.0; q]; q];
                for i in 0..q {
                    id[i][i] = 1.0;
                }
                id
            };
            if let Some(ref pm) = lay.pattern_mat {
                for i in 0..q {
                    for j in i..q {
                        let code = pm[i][j];
                        if code != 0 {
                            if let Some(pos) = lay.pattern_map.iter().position(|&c| c == code) {
                                let v = if i == j {
                                    (2.0 * slice[pos].clamp(-16.0, 16.0)).exp()
                                } else {
                                    slice[pos]
                                };
                                g[i][j] = v;
                                g[j][i] = v;
                            }
                        }
                    }
                }
            }
            g
        }
        _ => {
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                g[i][i] = 1.0;
            }
            g
        }
    }
}

fn build_lvl_lgs(cache: &GlmmCache, lg_mats: &[Vec<Vec<f64>>]) -> Vec<Vec<Vec<f64>>> {
    cache
        .lvl_eqs
        .iter()
        .map(|eqs| {
            if eqs.len() == 1 {
                lg_mats[eqs[0]].clone()
            } else {
                let q_tot: usize = eqs.iter().map(|&e| lg_mats[e].len()).sum();
                let mut blk = vec![vec![0.0; q_tot]; q_tot];
                let mut off = 0usize;
                for &e in eqs {
                    let m = &lg_mats[e];
                    let qe = m.len();
                    for i in 0..qe {
                        for j in 0..qe {
                            blk[off + i][off + j] = m[i][j];
                        }
                    }
                    off += qe;
                }
                blk
            }
        })
        .collect()
}

fn build_lvl_flat_grids(
    re_layouts: &[GlmmReLayout],
    lvl_eqs: &[Vec<usize>],
    gh_nodes: &[f64],
    gh_weights: &[f64],
) -> Result<Vec<FlatQuadGrid>, String> {
    lvl_eqs
        .iter()
        .map(|eqs| {
            let q_tot: usize = eqs.iter().map(|&e| re_layouts[e].q).sum();
            tensor_flat_quad_grid(gh_nodes, gh_weights, q_tot)
        })
        .collect()
}

fn cov_sqrt(g: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let q = g.len();
    if let Some(l) = cholesky_lower_mat(g) {
        return l;
    }
    let mut sym = g.to_vec();
    symmetrize(&mut sym);
    let (evals, evecs) = jacobi_eigen_symmetric(&sym);
    let mut l = vec![vec![0.0; q]; q];
    for j in 0..q {
        let s = evals[j].max(0.0).sqrt();
        for i in 0..q {
            l[i][j] = evecs[i][j] * s;
        }
    }
    l
}

fn fill_zt_lg(obs: &[GlmmObs], node_obs: &[usize], eq: usize, lg: &[Vec<f64>], out: &mut Vec<f64>) {
    let q = lg.len();
    out.clear();
    out.reserve(node_obs.len() * q);
    for &oi in node_obs {
        let zi = &obs[oi].z_by_lvl[eq];
        for j in 0..q {
            let mut s = 0.0;
            for r in 0..q {
                s += lg[r][j] * zi[r];
            }
            out.push(s);
        }
    }
}

fn glmm_n_threads(cache: &GlmmCache) -> usize {
    let max_n_pts = cache.lvl_grids.iter().map(|g| g.n_pts).max().unwrap_or(1);
    let work = cache.obs.len().saturating_mul(max_n_pts);
    if work >= 25_000 && cache.top_nodes.len() >= 4 {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
            .clamp(1, 8)
            .min(cache.top_nodes.len() / 2)
    } else {
        1
    }
}

/// Build flat row-major tensor-product quadrature grid in `q` dimensions.
fn tensor_flat_quad_grid(nodes_1d: &[f64], weights_1d: &[f64], q: usize) -> Result<FlatQuadGrid, String> {
    if q == 0 {
        return Ok(FlatQuadGrid {
            n_pts: 1,
            nodes: Vec::new(),
            log_w_adj: vec![0.0],
            log_w: vec![0.0],
        });
    }
    let n_eff = nodes_1d.len();
    const MAX_QUAD_PTS: usize = 100_000;
    let total = n_eff
        .checked_pow(q as u32)
        .filter(|&t| t <= MAX_QUAD_PTS)
        .ok_or_else(|| {
            rc_err(
                498,
                "too many quadrature points; specify fewer intpoints() or intmethod(laplace)",
            )
        })?;
    let mut nodes = Vec::with_capacity(total * q);
    let mut log_w_adj = Vec::with_capacity(total);
    let mut log_w = Vec::with_capacity(total);
    let lw1: Vec<f64> = weights_1d.iter().map(|w| w.ln()).collect();
    let mut idx = vec![0usize; q];
    for _ in 0..total {
        let mut lw = 0.0;
        let mut norm2 = 0.0;
        for d in 0..q {
            let z = nodes_1d[idx[d]];
            nodes.push(z);
            lw += lw1[idx[d]];
            norm2 += z * z;
        }
        log_w.push(lw);
        log_w_adj.push(lw + 0.5 * norm2);
        for d in (0..q).rev() {
            idx[d] += 1;
            if idx[d] < n_eff {
                break;
            }
            idx[d] = 0;
        }
    }
    Ok(FlatQuadGrid {
        n_pts: total,
        nodes,
        log_w_adj,
        log_w,
    })
}

/// Find posterior mode `alpha_hat` and Hessian `H` for a leaf node given fixed outer `eta_outer`
/// and precomputed flat row-major `zt_lg` (`obs_indices.len() * q`).
#[allow(clippy::too_many_arguments)]
fn solve_leaf_mode(
    obs_list: &[GlmmObs],
    obs_indices: &[usize],
    eta_outer: &[f64],
    zt_lg: &[f64],
    q: usize,
    family: MeFamily,
    link: MeLink,
    aux_vals: &[f64],
    init_alpha: Option<&[f64]>,
) -> (Vec<f64>, Vec<Vec<f64>>, f64) {
    let mut alpha = match init_alpha {
        Some(ia) if ia.len() == q => ia.to_vec(),
        _ => vec![0.0; q],
    };

    let eval_g = |a: &[f64]| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let mut g_val = -0.5 * dot_slice(a, a);
        let mut grad = a.iter().map(|&v| -v).collect::<Vec<_>>();
        let mut hess = vec![vec![0.0; q]; q];
        for i in 0..q {
            hess[i][i] = 1.0;
        }
        for (pos, &oi) in obs_indices.iter().enumerate() {
            let o = &obs_list[oi];
            let zt = &zt_lg[pos * q..(pos + 1) * q];
            let eta = eta_outer[oi] + dot_slice(zt, a);
            let (ll, d1, nd2) = obs_ll_d1_nd2(family, link, o, eta, aux_vals);
            let w = o.w1;
            g_val += w * ll;
            for j in 0..q {
                grad[j] += w * d1 * zt[j];
                let wnd2_j = w * nd2 * zt[j];
                if wnd2_j != 0.0 {
                    for k in j..q {
                        hess[j][k] += wnd2_j * zt[k];
                    }
                }
            }
        }
        for j in 0..q {
            for k in (j + 1)..q {
                hess[k][j] = hess[j][k];
            }
        }
        (g_val, grad, hess)
    };

    let (mut g_val, mut grad, mut hess) = eval_g(&alpha);
    for _ in 0..35 {
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-11 {
            break;
        }
        let step = solve_linear_system(&hess, &grad).unwrap_or_else(|_| grad.clone());
        let dir_d = dot_slice(&grad, &step);
        let mut lam = 1.0;
        let mut improved = false;
        while lam > 1e-6 {
            let cand: Vec<f64> = alpha
                .iter()
                .zip(step.iter())
                .map(|(ai, si)| (ai + lam * si).clamp(-30.0, 30.0))
                .collect();
            let (gc, grc, hc) = eval_g(&cand);
            if gc.is_finite() && gc >= g_val - 1e-12 {
                alpha = cand;
                g_val = gc;
                grad = grc;
                hess = hc;
                improved = true;
                break;
            }
            if dir_d <= 0.0 {
                break;
            }
            lam *= 0.5;
        }
        if !improved {
            break;
        }
    }
    (alpha, hess, g_val)
}

/// Evaluate log marginal likelihood of a subtree rooted at `node` given `eta_outer`.
#[allow(clippy::too_many_arguments)]
fn eval_node_loglik(
    cache: &GlmmCache,
    node: &GlmmNode,
    eta_outer: &[f64],
    lg_mats: &[Vec<Vec<f64>>],
    aux_vals: &[f64],
    method: IntMethod,
    force_laplace: bool,
) -> Option<f64> {
    let eq = node.lvl_idx;
    let q = node.q;
    let lg = &lg_mats[eq];

    if node.children.is_empty() {
        let mut zt_lg = Vec::with_capacity(node.obs.len() * q);
        fill_zt_lg(&cache.obs, &node.obs, eq, lg, &mut zt_lg);
        let (alpha_hat, hess, g_hat) = solve_leaf_mode(
            &cache.obs,
            &node.obs,
            eta_outer,
            &zt_lg,
            q,
            cache.family,
            cache.link,
            aux_vals,
            None,
        );
        if force_laplace || method.is_laplace() {
            let (_, ld_h) = chol_logdet(&hess)?;
            return Some(node.w * (g_hat - 0.5 * ld_h));
        }

        let (mut mu, mut c_mat, mut ld_c) = if method == IntMethod::Ghermite {
            let mut id = vec![vec![0.0; q]; q];
            for i in 0..q {
                id[i][i] = 1.0;
            }
            (vec![0.0; q], id, 0.0)
        } else {
            let (lh, _) = chol_logdet(&hess)?;
            let linv = invert_lower(&lh);
            // C = L_H^{-T} so C C^T = H^{-1}
            let mut c = vec![vec![0.0; q]; q];
            let mut ld = 0.0;
            for i in 0..q {
                ld += linv[i][i].ln();
                for j in i..q {
                    c[i][j] = linv[j][i];
                }
            }
            (alpha_hat, c, ld)
        };

        let grid = &cache.lvl_grids[eq];
        let n_pts = grid.n_pts;
        let max_mv = if method == IntMethod::Mvaghermite {
            if q >= 4 { 6 } else { 25 }
        } else {
            1
        };
        let mv_tol = if q >= 4 { 1e-7 } else { 1e-10 };
        let use_gh = method == IntMethod::Ghermite;
        let mut terms = vec![0.0; n_pts];
        let mut a_pts = vec![0.0; n_pts * q];
        let mut ws = if method == IntMethod::Mvaghermite {
            vec![0.0; n_pts]
        } else {
            Vec::new()
        };
        let mut lse = 0.0;
        let fam = cache.family;
        let lnk = cache.link;
        let n_obs = node.obs.len();
        for mv_iter in 0..max_mv {
            for k in 0..n_pts {
                let zk = &grid.nodes[k * q..(k + 1) * q];
                let ak = &mut a_pts[k * q..(k + 1) * q];
                let mut norm2 = 0.0;
                for i in 0..q {
                    let mut v = mu[i];
                    let ci = &c_mat[i];
                    for j in 0..q {
                        v += ci[j] * zk[j];
                    }
                    ak[i] = v;
                    norm2 += v * v;
                }
                let mut lp = if use_gh {
                    grid.log_w[k]
                } else {
                    grid.log_w_adj[k] + ld_c - 0.5 * norm2
                };
                for pos in 0..n_obs {
                    let oi = node.obs[pos];
                    let o = &cache.obs[oi];
                    let eta = eta_outer[oi] + dot_slice(&zt_lg[pos * q..(pos + 1) * q], ak);
                    lp += o.w1 * obs_ll_only(fam, lnk, o, eta, aux_vals);
                }
                terms[k] = lp;
            }
            lse = logsumexp(&terms);
            if method != IntMethod::Mvaghermite || mv_iter + 1 >= max_mv {
                break;
            }
            let mut mu_new = vec![0.0; q];
            for k in 0..n_pts {
                let wk = (terms[k] - lse).exp();
                ws[k] = wk;
                let ak = &a_pts[k * q..(k + 1) * q];
                for j in 0..q {
                    mu_new[j] += wk * ak[j];
                }
            }
            let mut cov_new = vec![vec![0.0; q]; q];
            for k in 0..n_pts {
                let wk = ws[k];
                if wk < 1e-18 {
                    continue;
                }
                let ak = &a_pts[k * q..(k + 1) * q];
                for a in 0..q {
                    let da = ak[a] - mu_new[a];
                    for b in a..q {
                        let inc = wk * da * (ak[b] - mu_new[b]);
                        cov_new[a][b] += inc;
                        if a != b {
                            cov_new[b][a] += inc;
                        }
                    }
                }
            }
            for i in 0..q {
                if cov_new[i][i] < 1e-10 {
                    cov_new[i][i] = 1e-10;
                }
            }
            let Some((c_new, ld_cov)) = chol_logdet(&cov_new) else {
                break;
            };
            let ld_c_new = 0.5 * ld_cov;
            let mut max_d = 0.0_f64;
            for i in 0..q {
                max_d = max_d.max((mu_new[i] - mu[i]).abs());
                for j in 0..q {
                    max_d = max_d.max((c_new[i][j] - c_mat[i][j]).abs());
                }
            }
            mu = mu_new;
            c_mat = c_new;
            ld_c = ld_c_new;
            if max_d < mv_tol {
                break;
            }
        }
        Some(node.w * lse)
    } else {
        // Internal node in 3+ level nested hierarchy.
        // Exact mode + conditional-Cholesky adaptive GHQ (Pinheiro & Chao 2006).
        eval_nested_tree_loglik(cache, node, eta_outer, lg_mats, aux_vals, method)
    }
}

/// Flattened post-order node metadata for Pinheiro & Chao (2006) tree-Cholesky AGHQ.
struct TreeNodeInfo {
    eq_idx: usize,
    q: usize,
    offset: usize,
    w: f64,
    parent: Option<usize>,
    children: Vec<usize>,
    obs: Vec<usize>,
    /// Indices of all strict ancestors in post-order (each `p > my_idx`).
    ancestors: Vec<usize>,
}

fn flatten_postorder(
    node: &GlmmNode,
    parent_chain: &[usize],
    out: &mut Vec<TreeNodeInfo>,
    next_off: &mut usize,
) -> usize {
    let mut child_indices = Vec::with_capacity(node.children.len());
    // Reserve dummy ancestor slot? We don't know `my_idx` until children are pushed,
    // so we fill `parent` and `ancestors` in a fast top-down pass after pushing all nodes.
    let _ = parent_chain;
    for ch in &node.children {
        let ci = flatten_postorder(ch, &[], out, next_off);
        child_indices.push(ci);
    }
    let my_idx = out.len();
    let off = *next_off;
    *next_off += node.q;
    for &ci in &child_indices {
        out[ci].parent = Some(my_idx);
    }
    out.push(TreeNodeInfo {
        eq_idx: node.lvl_idx,
        q: node.q,
        offset: off,
        w: node.w,
        parent: None,
        children: child_indices,
        obs: node.obs.clone(),
        ancestors: Vec::new(),
    });
    my_idx
}

fn populate_tree_ancestors(nodes: &mut [TreeNodeInfo], idx: usize, chain: &mut Vec<usize>) {
    nodes[idx].ancestors = chain.clone();
    chain.push(idx);
    let children = nodes[idx].children.clone();
    for ch in children {
        populate_tree_ancestors(nodes, ch, chain);
    }
    chain.pop();
}

struct TreeCholeskyState {
    nodes: Vec<TreeNodeInfo>,
    root_idx: usize,
    alpha_hat: Vec<f64>,
    c_mats: Vec<Vec<Vec<f64>>>,
    ld_c: Vec<f64>,
    /// For node `v`, list of `(ancestor_idx, M_{v,p})` where `M_{v,p} = -C_v L_{p,v}^T`.
    m_couplings: Vec<Vec<(usize, Vec<Vec<f64>>)>>,
    /// Per-obs precomputed `(global_obs_idx, Vec<(node_idx, zt_lg)>)`
    obs_data: Vec<(usize, Vec<(usize, Vec<f64>)>)>,
    /// Map node_idx -> local indices into `obs_data` (for leaf nodes)
    node_obs_local: Vec<Vec<usize>>,
}

/// Build joint posterior mode & Pinheiro & Chao (2006) post-order conditional Cholesky for a nested tree.
fn solve_nested_tree_cholesky(
    cache: &GlmmCache,
    top_node: &GlmmNode,
    eta_outer: &[f64],
    lg_mats: &[Vec<Vec<f64>>],
    aux_vals: &[f64],
) -> Option<(TreeCholeskyState, f64, f64)> {
    let mut nodes = Vec::new();
    let mut q_tot = 0usize;
    let root_idx = flatten_postorder(top_node, &[], &mut nodes, &mut q_tot);
    let mut chain = Vec::new();
    populate_tree_ancestors(&mut nodes, root_idx, &mut chain);

    // Build precomputed observation -> ancestor zt_lg lists
    let mut obs_data: Vec<(usize, Vec<(usize, Vec<f64>)>)> = Vec::new();
    let mut node_obs_local: Vec<Vec<usize>> = vec![Vec::new(); nodes.len()];
    for (ni, info) in nodes.iter().enumerate() {
        if info.obs.is_empty() {
            continue;
        }
        for &oi in &info.obs {
            let mut entries = Vec::with_capacity(info.ancestors.len() + 1);
            for &anc_i in info.ancestors.iter().chain(std::iter::once(&ni)) {
                let eq = nodes[anc_i].eq_idx;
                let q = nodes[anc_i].q;
                let lg = &lg_mats[eq];
                let zi = &cache.obs[oi].z_by_lvl[eq];
                let mut v = vec![0.0; q];
                for j in 0..q {
                    let mut s = 0.0;
                    for r in 0..q {
                        s += lg[r][j] * zi[r];
                    }
                    v[j] = s;
                }
                entries.push((anc_i, v));
            }
            let loc = obs_data.len();
            obs_data.push((oi, entries));
            node_obs_local[ni].push(loc);
        }
    }

    let eval_g = |a: &[f64]| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let mut g_val = -0.5 * dot(a, a);
        let mut grad: Vec<f64> = a.iter().map(|&v| -v).collect();
        let mut hess = vec![vec![0.0; q_tot]; q_tot];
        for i in 0..q_tot {
            hess[i][i] = 1.0;
        }
        for (oi, entries) in &obs_data {
            let o = &cache.obs[*oi];
            let mut eta = eta_outer[*oi];
            for (ni, zt) in entries {
                let off = nodes[*ni].offset;
                eta += dot(zt, &a[off..off + zt.len()]);
            }
            let (ll, d1, nd2) = obs_ll_d1_nd2(cache.family, cache.link, o, eta, aux_vals);
            let w = o.w1;
            g_val += w * ll;
            for p1 in 0..entries.len() {
                let (ni1, ref zt1) = entries[p1];
                let off1 = nodes[ni1].offset;
                for j1 in 0..zt1.len() {
                    let idx1 = off1 + j1;
                    let z1 = zt1[j1];
                    grad[idx1] += w * d1 * z1;
                    let wnd2_1 = w * nd2 * z1;
                    if wnd2_1 == 0.0 {
                        continue;
                    }
                    for j2 in j1..zt1.len() {
                        let idx2 = off1 + j2;
                        let inc = wnd2_1 * zt1[j2];
                        hess[idx1][idx2] += inc;
                        if idx1 != idx2 {
                            hess[idx2][idx1] += inc;
                        }
                    }
                    for (ni2, zt2) in &entries[(p1 + 1)..] {
                        let off2 = nodes[*ni2].offset;
                        for (j2, &z2) in zt2.iter().enumerate() {
                            let idx2 = off2 + j2;
                            let inc = wnd2_1 * z2;
                            hess[idx1][idx2] += inc;
                            hess[idx2][idx1] += inc;
                        }
                    }
                }
            }
        }
        (g_val, grad, hess)
    };

    let mut alpha = vec![0.0; q_tot];
    let (mut g_val, mut grad, mut hess) = eval_g(&alpha);
    for _ in 0..35 {
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-11 {
            break;
        }
        let step = solve_linear_system(&hess, &grad).unwrap_or_else(|_| grad.clone());
        let dir_d = dot(&grad, &step);
        let mut lam = 1.0;
        let mut improved = false;
        while lam > 1e-6 {
            let cand: Vec<f64> = alpha
                .iter()
                .zip(step.iter())
                .map(|(ai, si)| (ai + lam * si).clamp(-30.0, 30.0))
                .collect();
            let (gc, grc, hc) = eval_g(&cand);
            if gc.is_finite() && gc >= g_val - 1e-12 {
                alpha = cand;
                g_val = gc;
                grad = grc;
                hess = hc;
                improved = true;
                break;
            }
            if dir_d <= 0.0 {
                break;
            }
            lam *= 0.5;
        }
        if !improved {
            break;
        }
    }

    let (lh, ld_h) = chol_logdet(&hess)?;
    let n_nodes = nodes.len();
    let mut c_mats = Vec::with_capacity(n_nodes);
    let mut ld_c = Vec::with_capacity(n_nodes);
    let mut m_couplings = Vec::with_capacity(n_nodes);
    for ni in 0..n_nodes {
        let off = nodes[ni].offset;
        let q = nodes[ni].q;
        let mut l_vv = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..=i {
                l_vv[i][j] = lh[off + i][off + j];
            }
        }
        let linv = invert_lower(&l_vv);
        let mut c = vec![vec![0.0; q]; q];
        let mut ld = 0.0;
        for i in 0..q {
            ld += linv[i][i].ln();
            for j in i..q {
                c[i][j] = linv[j][i];
            }
        }
        let mut coups = Vec::with_capacity(nodes[ni].ancestors.len());
        for &pi in &nodes[ni].ancestors {
            let p_off = nodes[pi].offset;
            let p_q = nodes[pi].q;
            // M_{v,p} = -C_v * L_{p,v}^T
            let mut m = vec![vec![0.0; p_q]; q];
            for i in 0..q {
                for j in 0..p_q {
                    let mut s = 0.0;
                    for r in 0..q {
                        s += c[i][r] * lh[p_off + j][off + r];
                    }
                    m[i][j] = -s;
                }
            }
            coups.push((pi, m));
        }
        c_mats.push(c);
        ld_c.push(ld);
        m_couplings.push(coups);
    }

    Some((
        TreeCholeskyState {
            nodes,
            root_idx,
            alpha_hat: alpha,
            c_mats,
            ld_c,
            m_couplings,
            obs_data,
            node_obs_local,
        },
        g_val,
        ld_h,
    ))
}

#[allow(clippy::too_many_arguments)]
fn eval_tree_rec(
    cache: &GlmmCache,
    st: &TreeCholeskyState,
    ni: usize,
    eta_outer: &[f64],
    aux_vals: &[f64],
    method: IntMethod,
    cur_alpha: &mut [f64],
) -> Option<f64> {
    let info = &st.nodes[ni];
    let q = info.q;
    let off = info.offset;
    let use_gh = method == IntMethod::Ghermite;

    let mut center = vec![0.0; q];
    if !use_gh {
        center[..q].copy_from_slice(&st.alpha_hat[off..off + q]);
        for (pi, m_vp) in &st.m_couplings[ni] {
            let p_off = st.nodes[*pi].offset;
            let p_q = st.nodes[*pi].q;
            for i in 0..q {
                let mut s = 0.0;
                for j in 0..p_q {
                    s += m_vp[i][j] * (cur_alpha[p_off + j] - st.alpha_hat[p_off + j]);
                }
                center[i] += s;
            }
        }
    }
    let c_mat = &st.c_mats[ni];
    let ld_c = if use_gh { 0.0 } else { st.ld_c[ni] };
    let grid = &cache.lvl_grids[info.eq_idx];
    let n_pts = grid.n_pts;
    let mut terms = Vec::with_capacity(n_pts);

    if info.children.is_empty() {
        // Hoist ancestor `eta` dot products out of the quadrature-point loop.
        let loc_list = &st.node_obs_local[ni];
        let mut eta_base = Vec::with_capacity(loc_list.len());
        let mut zt_self = vec![0.0; loc_list.len() * q];
        for (p_idx, &loc) in loc_list.iter().enumerate() {
            let (oi, ref entries) = st.obs_data[loc];
            let mut eb = eta_outer[oi];
            for (ai, zt) in entries {
                if *ai == ni {
                    zt_self[p_idx * q..(p_idx + 1) * q].copy_from_slice(&zt[..q]);
                } else {
                    let a_off = st.nodes[*ai].offset;
                    eb += dot_slice(zt, &cur_alpha[a_off..a_off + zt.len()]);
                }
            }
            eta_base.push((oi, eb));
        }
        let fam = cache.family;
        let lnk = cache.link;
        let mut a_buf = vec![0.0; q];
        for k in 0..n_pts {
            let zk = &grid.nodes[k * q..(k + 1) * q];
            let mut norm2 = 0.0;
            for i in 0..q {
                let mut v = center[i];
                if use_gh {
                    v += zk[i];
                } else {
                    let ci = &c_mat[i];
                    for j in i..q {
                        v += ci[j] * zk[j];
                    }
                }
                a_buf[i] = v;
                cur_alpha[off + i] = v;
                norm2 += v * v;
            }
            let mut lp = if use_gh {
                grid.log_w[k]
            } else {
                grid.log_w_adj[k] + ld_c - 0.5 * norm2
            };
            for (p_idx, &(oi, eb)) in eta_base.iter().enumerate() {
                let o = &cache.obs[oi];
                let eta = eb + dot_slice(&zt_self[p_idx * q..(p_idx + 1) * q], &a_buf);
                lp += o.w1 * obs_ll_only(fam, lnk, o, eta, aux_vals);
            }
            terms.push(lp);
        }
        return Some(info.w * logsumexp(&terms));
    }

    for k in 0..n_pts {
        let zk = &grid.nodes[k * q..(k + 1) * q];
        let mut norm2 = 0.0;
        for i in 0..q {
            let mut v = center[i];
            if use_gh {
                v += zk[i];
            } else {
                let ci = &c_mat[i];
                for j in i..q {
                    v += ci[j] * zk[j];
                }
            }
            cur_alpha[off + i] = v;
            norm2 += v * v;
        }
        let mut lp = if use_gh {
            grid.log_w[k]
        } else {
            grid.log_w_adj[k] + ld_c - 0.5 * norm2
        };
        for &ch in &info.children {
            lp += eval_tree_rec(cache, st, ch, eta_outer, aux_vals, method, cur_alpha)?;
        }
        terms.push(lp);
    }
    Some(info.w * logsumexp(&terms))
}

fn eval_nested_tree_loglik(
    cache: &GlmmCache,
    top_node: &GlmmNode,
    eta_outer: &[f64],
    lg_mats: &[Vec<Vec<f64>>],
    aux_vals: &[f64],
    method: IntMethod,
) -> Option<f64> {
    let (st, g_hat, ld_h) = solve_nested_tree_cholesky(cache, top_node, eta_outer, lg_mats, aux_vals)?;
    if method.is_laplace() {
        return Some(top_node.w * (g_hat - 0.5 * ld_h));
    }
    let mut cur_alpha = st.alpha_hat.clone();
    eval_tree_rec(cache, &st, st.root_idx, eta_outer, aux_vals, method, &mut cur_alpha)
}

fn collect_obs_indices(node: &GlmmNode, out: &mut Vec<usize>) {
    if node.children.is_empty() {
        out.extend_from_slice(&node.obs);
    } else {
        for ch in &node.children {
            collect_obs_indices(ch, out);
        }
    }
}

/// Exact joint Laplace approximation for crossed-effects models (`R.var`).
/// Exact joint Laplace approximation for crossed-effects models (`R.var`) with arbitrary `q >= 1`
/// block Cholesky factors `L_G`.
fn eval_crossed_laplace(
    cache: &GlmmCache,
    beta: &[f64],
    aux_vals: &[f64],
    lg_mats: &[Vec<Vec<f64>>],
) -> Option<(f64, Vec<f64>, Vec<f64>)> {
    let total_q = cache.crossed_total_q;
    // Map each global crossed column `cj` -> `(eq_idx, block_start, block_len, local_idx)`
    let mut col_meta = vec![(0usize, 0usize, 1usize, 0usize); total_q];
    for lay in &cache.re_layouts {
        for &(start, len) in &lay.crossed_ranges {
            for j in 0..len {
                col_meta[start + j] = (lay.eq_idx, start, len, j);
            }
        }
    }

    // Pre-transform observation design rows by `s_block = L_G^T z_block` so `z^T (L_G a) = s^T a`.
    let mut obs_s: Vec<Vec<(usize, f64)>> = Vec::with_capacity(cache.obs.len());
    for o in &cache.obs {
        let mut s_map: Vec<(usize, f64)> = Vec::new();
        for &(cj, zv) in &o.crossed_z {
            let (eq_idx, start, len, loc_k) = col_meta[cj];
            let lg = &lg_mats[eq_idx];
            for m in 0..=loc_k.min(len.saturating_sub(1)) {
                let inc = zv * lg[loc_k][m];
                if inc != 0.0 {
                    let g_col = start + m;
                    if let Some(pos) = s_map.iter().position(|&(c, _)| c == g_col) {
                        s_map[pos].1 += inc;
                    } else {
                        s_map.push((g_col, inc));
                    }
                }
            }
        }
        obs_s.push(s_map);
    }

    let mut alpha = vec![0.0; total_q];
    let eta_fe: Vec<f64> = cache
        .obs
        .iter()
        .map(|o| o.offset + dot(&o.x, beta))
        .collect();

    let eval_g = |a: &[f64]| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let mut g_val = -0.5 * dot(a, a);
        let mut grad: Vec<f64> = a.iter().map(|&v| -v).collect();
        let mut hess = vec![vec![0.0; total_q]; total_q];
        for i in 0..total_q {
            hess[i][i] = 1.0;
        }
        for (oi, o) in cache.obs.iter().enumerate() {
            let mut eta = eta_fe[oi];
            let s_row = &obs_s[oi];
            for &(cj, sc) in s_row {
                eta += sc * a[cj];
            }
            let (ll, d1, nd2) = obs_ll_d1_nd2(cache.family, cache.link, o, eta, aux_vals);
            let w = o.w1;
            g_val += w * ll;
            for p_a in 0..s_row.len() {
                let (ci, si) = s_row[p_a];
                grad[ci] += w * d1 * si;
                let wnd2_si = w * nd2 * si;
                for p_b in p_a..s_row.len() {
                    let (cj, sj) = s_row[p_b];
                    let inc = wnd2_si * sj;
                    hess[ci][cj] += inc;
                    if ci != cj {
                        hess[cj][ci] += inc;
                    }
                }
            }
        }
        (g_val, grad, hess)
    };

    let (mut g_val, mut grad, mut hess) = eval_g(&alpha);
    for _ in 0..35 {
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-11 {
            break;
        }
        let step = solve_linear_system(&hess, &grad).unwrap_or_else(|_| grad.clone());
        let mut lam = 1.0;
        let mut improved = false;
        while lam > 1e-6 {
            let cand: Vec<f64> = alpha
                .iter()
                .zip(step.iter())
                .map(|(ai, si)| (ai + lam * si).clamp(-25.0, 25.0))
                .collect();
            let (gc, grc, hc) = eval_g(&cand);
            if gc.is_finite() && gc >= g_val - 1e-12 {
                alpha = cand;
                g_val = gc;
                grad = grc;
                hess = hc;
                improved = true;
                break;
            }
            lam *= 0.5;
        }
        if !improved {
            break;
        }
    }

    let (lh, ld_h) = chol_logdet(&hess)?;
    let ll = g_val - 0.5 * ld_h;
    let linv = invert_lower(&lh);
    let mut u_hat = vec![0.0; total_q];
    let mut u_se = vec![0.0; total_q];
    for lay in &cache.re_layouts {
        let lg = &lg_mats[lay.eq_idx];
        for &(start, len) in &lay.crossed_ranges {
            for r in 0..len {
                let mut ur = 0.0;
                for c in 0..=r {
                    ur += lg[r][c] * alpha[start + c];
                }
                u_hat[start + r] = ur;
                // Var(u_r) = \sum_{k >= start} (\sum_{c=0}^r L_{r,c} (L_H^{-1})_{k, start+c})^2
                let mut v_ur = 0.0;
                for k in start..total_q {
                    let mut proj = 0.0;
                    for c in 0..=r {
                        let col_c = start + c;
                        if k >= col_c {
                            proj += lg[r][c] * linv[k][col_c];
                        }
                    }
                    v_ur += proj * proj;
                }
                u_se[start + r] = v_ur.max(0.0).sqrt();
            }
        }
    }
    Some((ll, u_hat, u_se))
}

fn unpack_aux(cache: &GlmmCache, aux_opt: &[f64]) -> Vec<f64> {
    if cache.family == MeFamily::Ordinal {
        unpack_cuts(aux_opt)
    } else {
        aux_opt.to_vec()
    }
}

/// Evaluate full GLMM marginal log-likelihood at optimization parameter vector `params`.
fn eval_glmm_ll(cache: &GlmmCache, params: &[f64]) -> Option<f64> {
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let beta = &params[..kf];
    let aux_vals = unpack_aux(cache, &params[kf..kf + ka]);
    let theta_re = &params[kf + ka..];

    let lg_mats_eq: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, theta_re)))
        .collect();

    if cache.is_crossed {
        let (ll, _, _) = eval_crossed_laplace(cache, beta, &aux_vals, &lg_mats_eq)?;
        return if ll.is_finite() { Some(ll) } else { None };
    }

    let lg_mats = build_lvl_lgs(cache, &lg_mats_eq);
    let eta_fe: Vec<f64> = cache
        .obs
        .iter()
        .map(|o| o.offset + dot(&o.x, beta))
        .collect();

    let mut total = 0.0;
    if cache.re_layouts.is_empty() && cache.top_nodes.is_empty() {
        for (oi, o) in cache.obs.iter().enumerate() {
            total += o.w1 * obs_ll_only(cache.family, cache.link, o, eta_fe[oi], &aux_vals);
        }
    } else {
        let n_threads = glmm_n_threads(cache);
        if n_threads > 1 {
            let chunk_sz = cache.top_nodes.len().div_ceil(n_threads);
            let partial: Vec<Option<f64>> = std::thread::scope(|s| {
                let handles: Vec<_> = cache
                    .top_nodes
                    .chunks(chunk_sz)
                    .map(|chunk| {
                        let eta_ref = &eta_fe;
                        let lg_ref = &lg_mats;
                        let aux_ref = &aux_vals;
                        s.spawn(move || -> Option<f64> {
                            let mut acc = 0.0;
                            for node in chunk {
                                if node.children.is_empty() {
                                    acc += eval_node_loglik(
                                        cache,
                                        node,
                                        eta_ref,
                                        lg_ref,
                                        aux_ref,
                                        cache.int_method,
                                        false,
                                    )?;
                                } else {
                                    acc += eval_nested_tree_loglik(
                                        cache,
                                        node,
                                        eta_ref,
                                        lg_ref,
                                        aux_ref,
                                        cache.int_method,
                                    )?;
                                }
                            }
                            Some(acc)
                        })
                    })
                    .collect();
                handles.into_iter().map(|h| h.join().ok().flatten()).collect()
            });
            for p in partial {
                total += p?;
            }
        } else {
            for node in &cache.top_nodes {
                if node.children.is_empty() {
                    total += eval_node_loglik(
                        cache,
                        node,
                        &eta_fe,
                        &lg_mats,
                        &aux_vals,
                        cache.int_method,
                        false,
                    )?;
                } else {
                    total += eval_nested_tree_loglik(
                        cache,
                        node,
                        &eta_fe,
                        &lg_mats,
                        &aux_vals,
                        cache.int_method,
                    )?;
                }
            }
        }
    }
    if total.is_finite() {
        Some(total)
    } else {
        None
    }
}

fn eval_glmm_ll_laplace(cache: &GlmmCache, params: &[f64]) -> Option<f64> {
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let beta = &params[..kf];
    let aux_vals = unpack_aux(cache, &params[kf..kf + ka]);
    let theta_re = &params[kf + ka..];
    let lg_mats_eq: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, theta_re)))
        .collect();
    if cache.is_crossed {
        let (ll, _, _) = eval_crossed_laplace(cache, beta, &aux_vals, &lg_mats_eq)?;
        return ll.is_finite().then_some(ll);
    }
    let lg_mats = build_lvl_lgs(cache, &lg_mats_eq);
    let eta_fe: Vec<f64> = cache
        .obs
        .iter()
        .map(|o| o.offset + dot_slice(&o.x, beta))
        .collect();
    let mut total = 0.0;
    for node in &cache.top_nodes {
        if node.children.is_empty() {
            total += eval_node_loglik(cache, node, &eta_fe, &lg_mats, &aux_vals, IntMethod::Laplace, true)?;
        } else {
            total += eval_nested_tree_loglik(cache, node, &eta_fe, &lg_mats, &aux_vals, IntMethod::Laplace)?;
        }
    }
    total.is_finite().then_some(total)
}

#[derive(Clone)]
struct FrozenLeafNode {
    mu: Vec<f64>,
    #[allow(dead_code)]
    c_mat: Vec<Vec<f64>>,
    #[allow(dead_code)]
    ld_c: f64,
    /// Flat `n_pts * q` transformed quadrature points `a_{jk} = mu_j + C_j z_k` (or `z_k` for `Ghermite`).
    a_pts: Vec<f64>,
    /// Length `n_pts`: `log_w_adj[k] + ld_c - 0.5 * ||a_{jk}||^2` (or `log_w[k]` for `Ghermite`).
    lp_const: Vec<f64>,
}

fn freeze_single_leaf(
    cache: &GlmmCache,
    node: &GlmmNode,
    eta_fe: &[f64],
    lg: &[Vec<f64>],
    aux_vals: &[f64],
    init_alpha: Option<&[f64]>,
) -> Option<FrozenLeafNode> {
    let eq = node.lvl_idx;
    let q = node.q;
    let grid = &cache.lvl_grids[eq];
    let n_pts = grid.n_pts;
    let method = cache.int_method;

    if method == IntMethod::Ghermite {
        let mut id = vec![vec![0.0; q]; q];
        for i in 0..q {
            id[i][i] = 1.0;
        }
        return Some(FrozenLeafNode {
            mu: vec![0.0; q],
            c_mat: id,
            ld_c: 0.0,
            a_pts: grid.nodes.clone(),
            lp_const: grid.log_w.clone(),
        });
    }

    let mut zt_lg = Vec::with_capacity(node.obs.len() * q);
    fill_zt_lg(&cache.obs, &node.obs, eq, lg, &mut zt_lg);
    let (alpha_hat, hess, _) = solve_leaf_mode(
        &cache.obs,
        &node.obs,
        eta_fe,
        &zt_lg,
        q,
        cache.family,
        cache.link,
        aux_vals,
        init_alpha,
    );

    let (mut mu, mut c_mat, mut ld_c) = {
        let (lh, _) = chol_logdet(&hess)?;
        let linv = invert_lower(&lh);
        let mut c = vec![vec![0.0; q]; q];
        let mut ld = 0.0;
        for i in 0..q {
            ld += linv[i][i].ln();
            for j in i..q {
                c[i][j] = linv[j][i];
            }
        }
        (alpha_hat, c, ld)
    };

    let mut a_pts = vec![0.0; n_pts * q];
    let mut lp_const = vec![0.0; n_pts];

    if method == IntMethod::Mvaghermite {
        let mut terms = vec![0.0; n_pts];
        let mut ws = vec![0.0; n_pts];
        let fz_iters = if q >= 4 { 6 } else { 25 };
        let mv_tol = if q >= 4 { 1e-7 } else { 1e-10 };
        let fam = cache.family;
        let lnk = cache.link;
        let n_obs = node.obs.len();
        for _ in 0..fz_iters {
            for k in 0..n_pts {
                let zk = &grid.nodes[k * q..(k + 1) * q];
                let ak = &mut a_pts[k * q..(k + 1) * q];
                let mut norm2 = 0.0;
                for i in 0..q {
                    let mut v = mu[i];
                    let ci = &c_mat[i];
                    for j in 0..q {
                        v += ci[j] * zk[j];
                    }
                    ak[i] = v;
                    norm2 += v * v;
                }
                let lpc = grid.log_w_adj[k] + ld_c - 0.5 * norm2;
                lp_const[k] = lpc;
                let mut lp = lpc;
                for pos in 0..n_obs {
                    let oi = node.obs[pos];
                    let o = &cache.obs[oi];
                    let eta = eta_fe[oi] + dot_slice(&zt_lg[pos * q..(pos + 1) * q], ak);
                    lp += o.w1 * obs_ll_only(fam, lnk, o, eta, aux_vals);
                }
                terms[k] = lp;
            }
            let lse = logsumexp(&terms);
            let mut mu_new = vec![0.0; q];
            for k in 0..n_pts {
                let wk = (terms[k] - lse).exp();
                ws[k] = wk;
                let ak = &a_pts[k * q..(k + 1) * q];
                for j in 0..q {
                    mu_new[j] += wk * ak[j];
                }
            }
            let mut cov_new = vec![vec![0.0; q]; q];
            for k in 0..n_pts {
                let wk = ws[k];
                if wk < 1e-18 {
                    continue;
                }
                let ak = &a_pts[k * q..(k + 1) * q];
                for a in 0..q {
                    let da = ak[a] - mu_new[a];
                    for b in a..q {
                        let inc = wk * da * (ak[b] - mu_new[b]);
                        cov_new[a][b] += inc;
                        if a != b {
                            cov_new[b][a] += inc;
                        }
                    }
                }
            }
            for i in 0..q {
                if cov_new[i][i] < 1e-10 {
                    cov_new[i][i] = 1e-10;
                }
            }
            let Some((c_new, ld_cov)) = chol_logdet(&cov_new) else {
                break;
            };
            let ld_c_new = 0.5 * ld_cov;
            let mut max_d = 0.0_f64;
            for i in 0..q {
                max_d = max_d.max((mu_new[i] - mu[i]).abs());
                for j in 0..q {
                    max_d = max_d.max((c_new[i][j] - c_mat[i][j]).abs());
                }
            }
            mu = mu_new;
            c_mat = c_new;
            ld_c = ld_c_new;
            if max_d < mv_tol {
                break;
            }
        }
    }

    // Finalize flat `a_pts` and `lp_const` from converged `(mu, c_mat, ld_c)`.
    for k in 0..n_pts {
        let zk = &grid.nodes[k * q..(k + 1) * q];
        let ak = &mut a_pts[k * q..(k + 1) * q];
        let mut norm2 = 0.0;
        for i in 0..q {
            let mut v = mu[i];
            let ci = &c_mat[i];
            for j in 0..q {
                v += ci[j] * zk[j];
            }
            ak[i] = v;
            norm2 += v * v;
        }
        lp_const[k] = grid.log_w_adj[k] + ld_c - 0.5 * norm2;
    }

    Some(FrozenLeafNode {
        mu,
        c_mat,
        ld_c,
        a_pts,
        lp_const,
    })
}

/// Converge quadrature centers/scales `(mu_j, C_j)` at `params` for a 2-level model
/// so outer optimization & OIM Hessian hold quadrature nodes fixed (matching Stata).
fn freeze_leaf_nodes(
    cache: &GlmmCache,
    params: &[f64],
    prev_mus: Option<&[Vec<f64>]>,
) -> Option<Vec<FrozenLeafNode>> {
    if cache.is_crossed || cache.top_nodes.iter().any(|n| !n.children.is_empty()) {
        return None;
    }
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let beta = &params[..kf];
    let aux_vals = unpack_aux(cache, &params[kf..kf + ka]);
    let theta_re = &params[kf + ka..];
    let lg_mats_eq: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, theta_re)))
        .collect();
    let lg_mats = build_lvl_lgs(cache, &lg_mats_eq);
    let eta_fe: Vec<f64> = cache
        .obs
        .iter()
        .map(|o| o.offset + dot_slice(&o.x, beta))
        .collect();

    let n_threads = glmm_n_threads(cache);
    if n_threads > 1 {
        let chunk_sz = cache.top_nodes.len().div_ceil(n_threads);
        let chunks: Vec<Option<Vec<FrozenLeafNode>>> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..n_threads)
                .filter_map(|t| {
                    let start = t * chunk_sz;
                    if start >= cache.top_nodes.len() {
                        return None;
                    }
                    let end = (start + chunk_sz).min(cache.top_nodes.len());
                    let node_slice = &cache.top_nodes[start..end];
                    let mu_slice = prev_mus.map(|pm| &pm[start..end]);
                    let eta_ref = &eta_fe;
                    let lg_ref = &lg_mats;
                    let aux_ref = &aux_vals;
                    Some(s.spawn(move || -> Option<Vec<FrozenLeafNode>> {
                        let mut local = Vec::with_capacity(node_slice.len());
                        for (i, node) in node_slice.iter().enumerate() {
                            let ia = mu_slice.map(|m| m[i].as_slice());
                            local.push(freeze_single_leaf(
                                cache,
                                node,
                                eta_ref,
                                &lg_ref[node.lvl_idx],
                                aux_ref,
                                ia,
                            )?);
                        }
                        Some(local)
                    }))
                })
                .collect();
            handles.into_iter().map(|h| h.join().ok().flatten()).collect()
        });
        let mut out = Vec::with_capacity(cache.top_nodes.len());
        for ch in chunks {
            out.extend(ch?);
        }
        Some(out)
    } else {
        let mut out = Vec::with_capacity(cache.top_nodes.len());
        for (i, node) in cache.top_nodes.iter().enumerate() {
            let ia = prev_mus.map(|m| m[i].as_slice());
            out.push(freeze_single_leaf(
                cache,
                node,
                &eta_fe,
                &lg_mats[node.lvl_idx],
                &aux_vals,
                ia,
            )?);
        }
        Some(out)
    }
}

#[allow(clippy::too_many_arguments)]
fn eval_leaf_frozen_ll(
    cache: &GlmmCache,
    node: &GlmmNode,
    fn_st: &FrozenLeafNode,
    eta_fe: &[f64],
    lg: &[Vec<f64>],
    aux_vals: &[f64],
    zt_lg_buf: &mut Vec<f64>,
    terms_buf: &mut Vec<f64>,
) -> f64 {
    let eq = node.lvl_idx;
    let q = node.q;
    let n_pts = fn_st.lp_const.len();
    let n_obs = node.obs.len();
    fill_zt_lg(&cache.obs, &node.obs, eq, lg, zt_lg_buf);
    terms_buf.clear();
    terms_buf.reserve(n_pts);
    let fam = cache.family;
    let lnk = cache.link;
    for k in 0..n_pts {
        let a_slice = &fn_st.a_pts[k * q..(k + 1) * q];
        let mut lp = fn_st.lp_const[k];
        for pos in 0..n_obs {
            let oi = node.obs[pos];
            let o = &cache.obs[oi];
            let eta = eta_fe[oi] + dot_slice(&zt_lg_buf[pos * q..(pos + 1) * q], a_slice);
            lp += o.w1 * obs_ll_only(fam, lnk, o, eta, aux_vals);
        }
        terms_buf.push(lp);
    }
    node.w * logsumexp(terms_buf)
}

#[allow(clippy::too_many_arguments)]
fn eval_leaf_frozen_ll_and_grad(
    cache: &GlmmCache,
    node: &GlmmNode,
    fn_st: &FrozenLeafNode,
    eta_fe: &[f64],
    lg: &[Vec<f64>],
    aux_vals: &[f64],
    zt_lg_buf: &mut Vec<f64>,
    terms_buf: &mut Vec<f64>,
    d1_buf: &mut Vec<f64>,
    s_buf: &mut Vec<f64>,
    sa_buf: &mut Vec<f64>,
    grad_beta: &mut [f64],
    grad_lg: &mut [Vec<f64>],
) -> f64 {
    let eq = node.lvl_idx;
    let q = node.q;
    let n_pts = fn_st.lp_const.len();
    let n_obs = node.obs.len();
    let kf = grad_beta.len();
    fill_zt_lg(&cache.obs, &node.obs, eq, lg, zt_lg_buf);
    terms_buf.clear();
    terms_buf.reserve(n_pts);
    d1_buf.clear();
    d1_buf.resize(n_pts * n_obs, 0.0);
    let fam = cache.family;
    let lnk = cache.link;

    for k in 0..n_pts {
        let a_slice = &fn_st.a_pts[k * q..(k + 1) * q];
        let mut lp = fn_st.lp_const[k];
        let d1_row = &mut d1_buf[k * n_obs..(k + 1) * n_obs];
        for pos in 0..n_obs {
            let oi = node.obs[pos];
            let o = &cache.obs[oi];
            let eta = eta_fe[oi] + dot_slice(&zt_lg_buf[pos * q..(pos + 1) * q], a_slice);
            let (ll, d1) = obs_ll_d1(fam, lnk, o, eta, aux_vals);
            lp += o.w1 * ll;
            d1_row[pos] = o.w1 * d1;
        }
        terms_buf.push(lp);
    }

    let lse = logsumexp(terms_buf);
    s_buf.clear();
    s_buf.resize(n_obs, 0.0);
    sa_buf.clear();
    sa_buf.resize(n_obs * q, 0.0);
    for k in 0..n_pts {
        let wk = (terms_buf[k] - lse).exp();
        if wk < 1e-18 {
            continue;
        }
        let a_slice = &fn_st.a_pts[k * q..(k + 1) * q];
        let d1_row = &d1_buf[k * n_obs..(k + 1) * n_obs];
        for pos in 0..n_obs {
            let wd = wk * d1_row[pos];
            s_buf[pos] += wd;
            let sa_row = &mut sa_buf[pos * q..(pos + 1) * q];
            for m in 0..q {
                sa_row[m] += wd * a_slice[m];
            }
        }
    }

    let nw = node.w;
    for pos in 0..n_obs {
        let oi = node.obs[pos];
        let o = &cache.obs[oi];
        let ws = nw * s_buf[pos];
        for p in 0..kf {
            grad_beta[p] += ws * o.x[p];
        }
        let z_row = &o.z_by_lvl[eq];
        let sa_row = &sa_buf[pos * q..(pos + 1) * q];
        for r in 0..q {
            let wzr = nw * z_row[r];
            if wzr != 0.0 {
                let glg_r = &mut grad_lg[r];
                for m in 0..q {
                    glg_r[m] += wzr * sa_row[m];
                }
            }
        }
    }
    nw * lse
}

fn eval_glmm_ll_frozen(cache: &GlmmCache, params: &[f64], frozen: &[FrozenLeafNode]) -> Option<f64> {
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let beta = &params[..kf];
    let aux_vals = unpack_aux(cache, &params[kf..kf + ka]);
    let theta_re = &params[kf + ka..];
    let lg_mats_eq: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, theta_re)))
        .collect();
    let lg_mats = build_lvl_lgs(cache, &lg_mats_eq);
    let eta_fe: Vec<f64> = cache
        .obs
        .iter()
        .map(|o| o.offset + dot_slice(&o.x, beta))
        .collect();

    let n_threads = glmm_n_threads(cache);
    let total: f64 = if n_threads > 1 {
        let chunk_sz = cache.top_nodes.len().div_ceil(n_threads);
        let parts: Vec<f64> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..n_threads)
                .filter_map(|t| {
                    let start = t * chunk_sz;
                    if start >= cache.top_nodes.len() {
                        return None;
                    }
                    let end = (start + chunk_sz).min(cache.top_nodes.len());
                    let node_slice = &cache.top_nodes[start..end];
                    let fn_slice = &frozen[start..end];
                    let eta_ref = &eta_fe;
                    let lg_ref = &lg_mats;
                    let aux_ref = &aux_vals;
                    Some(s.spawn(move || {
                        let mut zt_buf = Vec::new();
                        let mut t_buf = Vec::new();
                        let mut acc = 0.0;
                        for (node, fn_st) in node_slice.iter().zip(fn_slice.iter()) {
                            acc += eval_leaf_frozen_ll(
                                cache,
                                node,
                                fn_st,
                                eta_ref,
                                &lg_ref[node.lvl_idx],
                                aux_ref,
                                &mut zt_buf,
                                &mut t_buf,
                            );
                        }
                        acc
                    }))
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap_or(f64::NAN)).collect()
        });
        parts.into_iter().sum()
    } else {
        let mut zt_buf = Vec::new();
        let mut t_buf = Vec::new();
        let mut acc = 0.0;
        for (node, fn_st) in cache.top_nodes.iter().zip(frozen.iter()) {
            acc += eval_leaf_frozen_ll(
                cache,
                node,
                fn_st,
                &eta_fe,
                &lg_mats[node.lvl_idx],
                &aux_vals,
                &mut zt_buf,
                &mut t_buf,
            );
        }
        acc
    };
    total.is_finite().then_some(total)
}

fn eval_glmm_ll_and_grad_frozen(
    cache: &GlmmCache,
    params: &[f64],
    frozen: &[FrozenLeafNode],
) -> Option<(f64, Vec<f64>)> {
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let beta = &params[..kf];
    let aux_vals = unpack_aux(cache, &params[kf..kf + ka]);
    let theta_re = &params[kf + ka..];
    let lg_mats_eq: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, theta_re)))
        .collect();
    let lg_mats = build_lvl_lgs(cache, &lg_mats_eq);
    let eta_fe: Vec<f64> = cache
        .obs
        .iter()
        .map(|o| o.offset + dot_slice(&o.x, beta))
        .collect();

    let n_lvls = lg_mats.len();
    let make_glg = || -> Vec<Vec<Vec<f64>>> {
        lg_mats
            .iter()
            .map(|m| vec![vec![0.0; m.len()]; m.len()])
            .collect()
    };

    let n_threads = glmm_n_threads(cache);
    let (total, grad_beta, grad_lg) = if n_threads > 1 {
        let chunk_sz = cache.top_nodes.len().div_ceil(n_threads);
        let parts: Vec<(f64, Vec<f64>, Vec<Vec<Vec<f64>>>)> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..n_threads)
                .filter_map(|t| {
                    let start = t * chunk_sz;
                    if start >= cache.top_nodes.len() {
                        return None;
                    }
                    let end = (start + chunk_sz).min(cache.top_nodes.len());
                    let node_slice = &cache.top_nodes[start..end];
                    let fn_slice = &frozen[start..end];
                    let eta_ref = &eta_fe;
                    let lg_ref = &lg_mats;
                    let aux_ref = &aux_vals;
                    Some(s.spawn(move || {
                        let mut zt_buf = Vec::new();
                        let mut t_buf = Vec::new();
                        let mut d1_buf = Vec::new();
                        let mut s_buf = Vec::new();
                        let mut sa_buf = Vec::new();
                        let mut gb = vec![0.0; kf];
                        let mut glg: Vec<Vec<Vec<f64>>> = lg_ref
                            .iter()
                            .map(|m| vec![vec![0.0; m.len()]; m.len()])
                            .collect();
                        let mut acc = 0.0;
                        for (node, fn_st) in node_slice.iter().zip(fn_slice.iter()) {
                            acc += eval_leaf_frozen_ll_and_grad(
                                cache,
                                node,
                                fn_st,
                                eta_ref,
                                &lg_ref[node.lvl_idx],
                                aux_ref,
                                &mut zt_buf,
                                &mut t_buf,
                                &mut d1_buf,
                                &mut s_buf,
                                &mut sa_buf,
                                &mut gb,
                                &mut glg[node.lvl_idx],
                            );
                        }
                        (acc, gb, glg)
                    }))
                })
                .collect();
            handles.into_iter().filter_map(|h| h.join().ok()).collect()
        });
        let mut tot = 0.0;
        let mut gb = vec![0.0; kf];
        let mut glg = make_glg();
        for (acc, gb_c, glg_c) in parts {
            tot += acc;
            for p in 0..kf {
                gb[p] += gb_c[p];
            }
            for lv in 0..n_lvls {
                for r in 0..glg[lv].len() {
                    for c in 0..glg[lv][r].len() {
                        glg[lv][r][c] += glg_c[lv][r][c];
                    }
                }
            }
        }
        (tot, gb, glg)
    } else {
        let mut zt_buf = Vec::new();
        let mut t_buf = Vec::new();
        let mut d1_buf = Vec::new();
        let mut s_buf = Vec::new();
        let mut sa_buf = Vec::new();
        let mut gb = vec![0.0; kf];
        let mut glg = make_glg();
        let mut tot = 0.0;
        for (node, fn_st) in cache.top_nodes.iter().zip(frozen.iter()) {
            tot += eval_leaf_frozen_ll_and_grad(
                cache,
                node,
                fn_st,
                &eta_fe,
                &lg_mats[node.lvl_idx],
                &aux_vals,
                &mut zt_buf,
                &mut t_buf,
                &mut d1_buf,
                &mut s_buf,
                &mut sa_buf,
                &mut gb,
                &mut glg[node.lvl_idx],
            );
        }
        (tot, gb, glg)
    };
    if !total.is_finite() {
        return None;
    }

    let mut grad = vec![0.0; params.len()];
    grad[..kf].copy_from_slice(&grad_beta);

    // Aux gradient via central differences (skipped completely when n_aux == 0).
    for a in 0..ka {
        let h = 1e-5 * (1.0 + params[kf + a].abs());
        let mut pp = params.to_vec();
        let mut pm = params.to_vec();
        pp[kf + a] += h;
        pm[kf + a] -= h;
        let fp = eval_glmm_ll_frozen(cache, &pp, frozen)?;
        let fm = eval_glmm_ll_frozen(cache, &pm, frozen)?;
        grad[kf + a] = (fp - fm) / (2.0 * h);
    }

    // Map `d(ll)/d(L_G)` to `d(ll)/d(theta_re)` via central differences on `cov_sqrt(unpack_glmm_re_cov)`.
    let mut lvl_of_eq = vec![0usize; cache.re_layouts.len()];
    let mut blk_off_of_eq = vec![0usize; cache.re_layouts.len()];
    for (lvl_idx, eqs) in cache.lvl_eqs.iter().enumerate() {
        let mut off = 0usize;
        for &eq_i in eqs {
            lvl_of_eq[eq_i] = lvl_idx;
            blk_off_of_eq[eq_i] = off;
            off += cache.re_layouts[eq_i].q;
        }
    }
    for lay in &cache.re_layouts {
        let lvl_idx = lvl_of_eq[lay.eq_idx];
        let blk_off = blk_off_of_eq[lay.eq_idx];
        let glg = &grad_lg[lvl_idx];
        let q = lay.q;
        for pi in 0..lay.n_params {
            let idx = lay.offset + pi;
            let h = 1e-6 * (1.0 + theta_re[idx].abs());
            let mut th_p = theta_re.to_vec();
            let mut th_m = theta_re.to_vec();
            th_p[idx] += h;
            th_m[idx] -= h;
            let lg_p = cov_sqrt(&unpack_glmm_re_cov(lay, &th_p));
            let lg_m = cov_sqrt(&unpack_glmm_re_cov(lay, &th_m));
            let mut d = 0.0;
            for r in 0..q {
                for c in 0..q {
                    d += glg[blk_off + r][blk_off + c] * (lg_p[r][c] - lg_m[r][c]);
                }
            }
            grad[kf + ka + idx] = d / (2.0 * h);
        }
    }
    if grad.iter().any(|v| !v.is_finite()) {
        return None;
    }
    Some((total, grad))
}

// ---------------------------------------------------------------------------
// EB predictions (`ebmeans`, `ebmodes`, `reses`, `mu`/`pr`/`eta`/`anscombe`)
// ---------------------------------------------------------------------------

pub fn compute_glmm_eb(
    cache: &GlmmCache,
    use_modes: bool,
) -> (Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>) {
    let n_eq = cache.re_layouts.len();
    let mut u_out: Vec<Vec<Vec<f64>>> = (0..n_eq)
        .map(|i| vec![vec![0.0; cache.re_layouts[i].q]; cache.total_sg_per_eq[i]])
        .collect();
    let mut se_out: Vec<Vec<Vec<f64>>> = (0..n_eq)
        .map(|i| vec![vec![0.0; cache.re_layouts[i].q]; cache.total_sg_per_eq[i]])
        .collect();

    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let beta = &cache.opt_params[..kf];
    let aux_vals = unpack_aux(cache, &cache.opt_params[kf..kf + ka]);
    let theta_re = &cache.opt_params[kf + ka..];
    let lg_mats_eq: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, theta_re)))
        .collect();

    if cache.is_crossed {
        if let Some((_, u_hat, u_se)) = eval_crossed_laplace(cache, beta, &aux_vals, &lg_mats_eq) {
            for lay in &cache.re_layouts {
                for (sg_id, &(start, len)) in lay.crossed_ranges.iter().enumerate() {
                    if sg_id < u_out[lay.eq_idx].len() {
                        u_out[lay.eq_idx][sg_id] = u_hat[start..start + len].to_vec();
                        se_out[lay.eq_idx][sg_id] = u_se[start..start + len].to_vec();
                    }
                }
            }
        }
        return (u_out, se_out);
    }

    let lg_mats = build_lvl_lgs(cache, &lg_mats_eq);
    let eta_fe: Vec<f64> = cache
        .obs
        .iter()
        .map(|o| o.offset + dot(&o.x, beta))
        .collect();

    // Compute EB modes / means recursively for every cluster
    for top in &cache.top_nodes {
        fill_eb_node(
            cache,
            top,
            &eta_fe,
            &lg_mats,
            &aux_vals,
            use_modes,
            &mut u_out,
            &mut se_out,
        );
    }
    (u_out, se_out)
}

#[allow(clippy::too_many_arguments)]
fn fill_eb_node(
    cache: &GlmmCache,
    node: &GlmmNode,
    eta_outer: &[f64],
    lg_mats: &[Vec<Vec<f64>>],
    aux_vals: &[f64],
    use_modes: bool,
    u_out: &mut [Vec<Vec<f64>>],
    se_out: &mut [Vec<Vec<f64>>],
) {
    let eq = node.lvl_idx;
    let q = node.q;
    let lg = &lg_mats[eq];

    if node.children.is_empty() {
        let mut zt_lg = Vec::with_capacity(node.obs.len() * q);
        fill_zt_lg(&cache.obs, &node.obs, eq, lg, &mut zt_lg);
        let (alpha_hat, hess, _) = solve_leaf_mode(
            &cache.obs,
            &node.obs,
            eta_outer,
            &zt_lg,
            q,
            cache.family,
            cache.link,
            aux_vals,
            None,
        );
        let Some((lh, _)) = chol_logdet(&hess) else {
            return;
        };
        let linv = invert_lower(&lh);
        let mut c_mat = vec![vec![0.0; q]; q];
        let mut ld_c = 0.0;
        for i in 0..q {
            ld_c += linv[i][i].ln();
            for j in i..q {
                c_mat[i][j] = linv[j][i];
            }
        }
        if use_modes || cache.lvl_grids.get(eq).is_none() {
            let u_vec = mat_vec(lg, &alpha_hat);
            let lg_c = mat_mul(lg, &c_mat);
            let cov = mat_mul_t_right(&lg_c, &lg_c);
            let se_vec: Vec<f64> = (0..q).map(|j| cov[j][j].max(0.0).sqrt()).collect();
            let mut off = 0usize;
            for &eq_i in &cache.lvl_eqs[eq] {
                let qe = cache.re_layouts[eq_i].q;
                u_out[eq_i][node.sg_global_id] = u_vec[off..off + qe].to_vec();
                se_out[eq_i][node.sg_global_id] = se_vec[off..off + qe].to_vec();
                off += qe;
            }
            return;
        }
        // Exact EB mean & posterior SD via adaptive GHQ
        let grid = &cache.lvl_grids[eq];
        let n_pts = grid.n_pts;
        let n_obs = node.obs.len();
        let mut lps = Vec::with_capacity(n_pts);
        let mut u_pts = vec![0.0; n_pts * q];
        let mut ak = vec![0.0; q];
        let fam = cache.family;
        let lnk = cache.link;
        for k in 0..n_pts {
            let zk = &grid.nodes[k * q..(k + 1) * q];
            let mut norm2 = 0.0;
            for i in 0..q {
                let mut v = alpha_hat[i];
                let ci = &c_mat[i];
                for j in 0..q {
                    v += ci[j] * zk[j];
                }
                ak[i] = v;
                norm2 += v * v;
            }
            let mut lp = grid.log_w_adj[k] + ld_c - 0.5 * norm2;
            for pos in 0..n_obs {
                let oi = node.obs[pos];
                let o = &cache.obs[oi];
                let eta = eta_outer[oi] + dot_slice(&zt_lg[pos * q..(pos + 1) * q], &ak);
                lp += o.w1 * obs_ll_only(fam, lnk, o, eta, aux_vals);
            }
            lps.push(lp);
            let u_row = &mut u_pts[k * q..(k + 1) * q];
            for r in 0..q {
                u_row[r] = dot_slice(&lg[r], &ak);
            }
        }
        let lse = logsumexp(&lps);
        let mut mean_u = vec![0.0; q];
        let mut m2_u = vec![0.0; q];
        for k in 0..n_pts {
            let w = (lps[k] - lse).exp();
            let u_row = &u_pts[k * q..(k + 1) * q];
            for j in 0..q {
                let uv = u_row[j];
                mean_u[j] += w * uv;
                m2_u[j] += w * uv * uv;
            }
        }
        let se_u: Vec<f64> = (0..q)
            .map(|j| (m2_u[j] - mean_u[j] * mean_u[j]).max(0.0).sqrt())
            .collect();
        let mut off = 0usize;
        for &eq_i in &cache.lvl_eqs[eq] {
            let qe = cache.re_layouts[eq_i].q;
            u_out[eq_i][node.sg_global_id] = mean_u[off..off + qe].to_vec();
            se_out[eq_i][node.sg_global_id] = se_u[off..off + qe].to_vec();
            off += qe;
        }
    } else {
        // Internal node: exact joint-tree mode + law-of-total-expectation EB means/SDs.
        let mut all_obs = Vec::new();
        collect_obs_indices(node, &mut all_obs);

        if use_modes || cache.lvl_grids.get(eq).is_none() {
            if let Some((st, _, _)) =
                solve_nested_tree_cholesky(cache, node, eta_outer, lg_mats, aux_vals)
            {
                let root_off = st.nodes[st.root_idx].offset;
                let root_a = &st.alpha_hat[root_off..root_off + q];
                let root_u = mat_vec(lg, root_a);
                let lg_c = mat_mul(lg, &st.c_mats[st.root_idx]);
                let cov_r = mat_mul_t_right(&lg_c, &lg_c);
                let root_se: Vec<f64> = (0..q).map(|j| cov_r[j][j].max(0.0).sqrt()).collect();
                let mut off = 0usize;
                for &eq_i in &cache.lvl_eqs[eq] {
                    let qe = cache.re_layouts[eq_i].q;
                    u_out[eq_i][node.sg_global_id] = root_u[off..off + qe].to_vec();
                    se_out[eq_i][node.sg_global_id] = root_se[off..off + qe].to_vec();
                    off += qe;
                }
                let mut eta_next = eta_outer.to_vec();
                for &oi in &all_obs {
                    eta_next[oi] += dot(&cache.obs[oi].z_by_lvl[eq], &root_u);
                }
                for ch in &node.children {
                    fill_eb_node(cache, ch, &eta_next, lg_mats, aux_vals, true, u_out, se_out);
                }
                return;
            }
        }

        // Exact law-of-total-expectation EB means:
        // E[u_child | y] = sum_k w_k E[u_child | a_root,k, y]
        let Some((st, _, _)) =
            solve_nested_tree_cholesky(cache, node, eta_outer, lg_mats, aux_vals)
        else {
            return;
        };
        let root_off = st.nodes[st.root_idx].offset;
        let a_hat = &st.alpha_hat[root_off..root_off + q];
        let c_root = &st.c_mats[st.root_idx];
        let ld_c = st.ld_c[st.root_idx];
        let grid = &cache.lvl_grids[eq];
        let n_pts = grid.n_pts;
        let mut lps = Vec::with_capacity(n_pts);
        let mut u_pts = Vec::with_capacity(n_pts);
        // Track per-quadrature-point child (mean, m2) for every descendant
        let n_eq = cache.re_layouts.len();
        let mut ch_mean_acc: Vec<Vec<Vec<f64>>> = (0..n_eq)
            .map(|i| vec![vec![0.0; cache.re_layouts[i].q]; cache.total_sg_per_eq[i]])
            .collect();
        let mut ch_m2_acc: Vec<Vec<Vec<f64>>> = (0..n_eq)
            .map(|i| vec![vec![0.0; cache.re_layouts[i].q]; cache.total_sg_per_eq[i]])
            .collect();
        let mut desc_ids: Vec<(usize, usize)> = Vec::new();
        for ch in &node.children {
            collect_desc_sg_ids(cache, ch, &mut desc_ids);
        }

        let mut per_pt_means: Vec<Vec<((usize, usize), Vec<f64>, Vec<f64>)>> =
            Vec::with_capacity(n_pts);
        for k in 0..n_pts {
            let zk = &grid.nodes[k * q..(k + 1) * q];
            let mut ak = a_hat.to_vec();
            for i in 0..q {
                for j in i..q {
                    ak[i] += c_root[i][j] * zk[j];
                }
            }
            let u_k = mat_vec(lg, &ak);
            let mut eta_loc = eta_outer.to_vec();
            for &oi in &all_obs {
                eta_loc[oi] += dot(&cache.obs[oi].z_by_lvl[eq], &u_k);
            }
            let mut inner_ll = 0.0;
            let mut ok = true;
            let mut tmp_u: Vec<Vec<Vec<f64>>> = (0..n_eq)
                .map(|i| vec![vec![0.0; cache.re_layouts[i].q]; cache.total_sg_per_eq[i]])
                .collect();
            let mut tmp_se: Vec<Vec<Vec<f64>>> = (0..n_eq)
                .map(|i| vec![vec![0.0; cache.re_layouts[i].q]; cache.total_sg_per_eq[i]])
                .collect();
            for ch in &node.children {
                let Some(ll_c) = eval_node_loglik(
                    cache,
                    ch,
                    &eta_loc,
                    lg_mats,
                    aux_vals,
                    cache.int_method,
                    false,
                ) else {
                    ok = false;
                    break;
                };
                inner_ll += ll_c;
                fill_eb_node(
                    cache,
                    ch,
                    &eta_loc,
                    lg_mats,
                    aux_vals,
                    false,
                    &mut tmp_u,
                    &mut tmp_se,
                );
            }
            if !ok {
                continue;
            }
            lps.push(grid.log_w_adj[k] + ld_c - 0.5 * dot(&ak, &ak) + inner_ll);
            u_pts.push(u_k);
            let mut rec = Vec::with_capacity(desc_ids.len());
            for &(de, dg) in &desc_ids {
                let mv = &tmp_u[de][dg];
                let sv = &tmp_se[de][dg];
                let m2v: Vec<f64> = mv
                    .iter()
                    .zip(sv.iter())
                    .map(|(&m, &s)| m * m + s * s)
                    .collect();
                rec.push(((de, dg), mv.clone(), m2v));
            }
            per_pt_means.push(rec);
        }
        if !lps.is_empty() {
            let lse = logsumexp(&lps);
            let mut mu = vec![0.0; q];
            let mut m2 = vec![0.0; q];
            for ((lp, uv), rec) in lps.iter().zip(u_pts.iter()).zip(per_pt_means.iter()) {
                let w = (lp - lse).exp();
                for j in 0..q {
                    mu[j] += w * uv[j];
                    m2[j] += w * uv[j] * uv[j];
                }
                for &((de, dg), ref mv, ref m2v) in rec {
                    for j in 0..mv.len() {
                        ch_mean_acc[de][dg][j] += w * mv[j];
                        ch_m2_acc[de][dg][j] += w * m2v[j];
                    }
                }
            }
            let se_v: Vec<f64> = (0..q)
                .map(|j| (m2[j] - mu[j] * mu[j]).max(0.0).sqrt())
                .collect();
            let mut off = 0usize;
            for &eq_i in &cache.lvl_eqs[eq] {
                let qe = cache.re_layouts[eq_i].q;
                u_out[eq_i][node.sg_global_id] = mu[off..off + qe].to_vec();
                se_out[eq_i][node.sg_global_id] = se_v[off..off + qe].to_vec();
                off += qe;
            }
            for &(de, dg) in &desc_ids {
                let mv = &ch_mean_acc[de][dg];
                let m2v = &ch_m2_acc[de][dg];
                let sv: Vec<f64> = mv
                    .iter()
                    .zip(m2v.iter())
                    .map(|(&m, &s2)| (s2 - m * m).max(0.0).sqrt())
                    .collect();
                u_out[de][dg] = mv.clone();
                se_out[de][dg] = sv;
            }
        }
    }
}

fn collect_desc_sg_ids(cache: &GlmmCache, node: &GlmmNode, out: &mut Vec<(usize, usize)>) {
    for &eq_i in &cache.lvl_eqs[node.lvl_idx] {
        out.push((eq_i, node.sg_global_id));
    }
    for ch in &node.children {
        collect_desc_sg_ids(cache, ch, out);
    }
}

pub enum GlmmPredictMode {
    Mu { cond: GlmmCondMode, outcome_idx: Option<usize> },
    Eta { cond: GlmmCondMode },
    Xb,
    Stdp,
    Reffects { use_modes: bool, relevel: Option<String> },
    Reses { use_modes: bool, relevel: Option<String> },
    Anscombe { cond: GlmmCondMode },
    Pearson { cond: GlmmCondMode },
    Deviance { cond: GlmmCondMode },
    Residuals { cond: GlmmCondMode },
    Pr { cond: GlmmCondMode, lo: Option<f64>, hi: Option<f64> },
    Expected { cond: GlmmCondMode, lo: Option<f64>, hi: Option<f64> },
    Ystar { cond: GlmmCondMode, lo: Option<f64>, hi: Option<f64> },
    Surv { cond: GlmmCondMode },
    Hazard { cond: GlmmCondMode },
    Mean { cond: GlmmCondMode },
    Median { cond: GlmmCondMode },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GlmmCondMode {
    EbMeans,
    EbModes,
    FixedOnly,
    Marginal,
}

pub fn predict_glmm(
    m: &MeFittedModel,
    dataset: &Dataset,
    mode: &GlmmPredictMode,
    nooffset: bool,
) -> Result<Vec<(String, Vec<Option<f64>>)>, String> {
    let cache = m
        .glmm_cache
        .as_ref()
        .ok_or_else(|| rc_err(301, "GLMM state unavailable"))?;
    let n_total = dataset.row_count();
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let beta = &cache.opt_params[..kf];
    let aux_vals = unpack_aux(cache, &cache.opt_params[kf..kf + ka]);

    let eval_xb = |row_idx: usize| -> Option<f64> {
        let row = &dataset.rows[row_idx];
        let mut s = 0.0;
        let mut k = 0usize;
        for (j, t) in m.x_terms.iter().enumerate() {
            if !cache.non_omitted_fe_idx.contains(&j) {
                continue;
            }
            s += t.eval(row)? * beta[k];
            k += 1;
        }
        if m.has_intercept && cache.non_omitted_fe_idx.contains(&m.x_terms.len()) {
            s += beta[k];
        }
        if !nooffset {
            if let Some(oc) = cache.offset_col {
                let ov = row[oc].as_number()?;
                if cache.offset_is_log && ov <= 0.0 {
                    return None;
                }
                s += if cache.offset_is_log { ov.ln() } else { ov };
            }
        }
        Some(s)
    };

    let eval_n_trials = |row: &[Cell]| -> Option<f64> {
        if let Some(bc) = cache.binomial_col {
            let v = row[bc].as_number()?;
            (v.is_finite() && v > 0.0).then_some(v)
        } else {
            cache.binomial_const.filter(|&v| v.is_finite() && v > 0.0).or(Some(1.0))
        }
    };

    // Resolve current column indices for `m.ivars` in case dataset changed
    let lvl_cols: Vec<Option<usize>> = m
        .ivars
        .iter()
        .zip(m.ivar_cols.iter())
        .map(|(nm, opt_c)| {
            if nm.eq_ignore_ascii_case("_all") {
                None
            } else {
                dataset.column_index(nm).ok().or(*opt_c)
            }
        })
        .collect();

    let live_eq_key = |row: &[Cell], eq_idx: usize, li: usize| -> String {
        let sp = &m.re_specs[eq_idx];
        let lay = &cache.re_layouts[eq_idx];
        if let Some(ref rvar) = sp.r_var {
            if lay.crossed_r_keys.is_empty() {
                if let Ok(c) = dataset.column_index(rvar) {
                    return cell_key(&row[c]);
                }
                return String::new();
            }
        }
        if lvl_cols[li].is_none() {
            return "_all".to_string();
        }
        let mut key = String::new();
        for prev in 0..=li {
            if prev > 0 {
                key.push('\x1f');
            }
            if let Some(c) = lvl_cols[prev] {
                key.push_str(&cell_key(&row[c]));
            } else {
                key.push_str("_all");
            }
        }
        key
    };

    let mut eq_key_maps: Vec<HashMap<String, usize>> = Vec::with_capacity(cache.re_layouts.len());
    let mut eq_lvl_idx: Vec<usize> = Vec::with_capacity(cache.re_layouts.len());
    for lay in &cache.re_layouts {
        let sp = &m.re_specs[lay.eq_idx];
        let li = m
            .ivars
            .iter()
            .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
            .unwrap_or(0);
        eq_lvl_idx.push(li);
        let mut mp = HashMap::new();
        if cache.is_crossed {
            for (gid, k) in lay.crossed_keys.iter().enumerate() {
                mp.insert(k.clone(), gid);
            }
        } else if let Some(keys) = m.group_keys.get(li) {
            for (gid, k) in keys.iter().enumerate() {
                mp.insert(k.clone(), gid);
            }
        }
        eq_key_maps.push(mp);
    }

    // Helper: compute `z*u` for ANY dataset row `r` (robust to `sort` and `drop` after estimation!)
    let build_zu_for_rows = |use_modes: bool| -> Vec<Option<f64>> {
        let (u_by_eq, _) = compute_glmm_eb(cache, use_modes);
        let mut out = vec![Some(0.0); n_total];
        for r in 0..n_total {
            let row = &dataset.rows[r];
            let mut z_tot = 0.0;
            let mut row_ok = true;
            for (ei, lay) in cache.re_layouts.iter().enumerate() {
                let sp = &m.re_specs[lay.eq_idx];
                let mut zv = Vec::new();
                if sp.r_var.is_none() {
                    for t in &m.re_terms[lay.eq_idx] {
                        let Some(val) = t.eval(row) else {
                            row_ok = false;
                            break;
                        };
                        zv.push(val);
                    }
                    if !row_ok {
                        break;
                    }
                    if m.re_term_names[lay.eq_idx].last().map(|s| s.as_str()) == Some("_cons") {
                        zv.push(1.0);
                    }
                }
                let li = eq_lvl_idx[ei];
                let key = live_eq_key(row, lay.eq_idx, li);
                if let Some(&gid) = eq_key_maps[ei].get(&key) {
                    if let Some(uv) = u_by_eq.get(lay.eq_idx).and_then(|v| v.get(gid)) {
                        if let Some(ref rvar) = sp.r_var {
                            if lay.crossed_r_keys.is_empty() {
                                if let Some(&u0) = uv.first() {
                                    z_tot += u0;
                                }
                            } else if let Ok(rc) = dataset.column_index(rvar) {
                                let rk = cell_key(&row[rc]);
                                if let Some(rj) = lay.crossed_r_keys.iter().position(|k| k == &rk) {
                                    if let Some(&u_j) = uv.get(rj) {
                                        z_tot += u_j;
                                    }
                                }
                            }
                        } else {
                            z_tot += dot(&zv, uv);
                        }
                    }
                }
            }
            out[r] = if row_ok { Some(z_tot) } else { None };
        }
        out
    };

    match mode {
        GlmmPredictMode::Xb => {
            Ok(vec![(
                "Linear prediction, fixed portion".to_string(),
                (0..n_total).map(eval_xb).collect(),
            )])
        }
        GlmmPredictMode::Stdp => {
            let vals: Vec<Option<f64>> = (0..n_total)
                .map(|r| {
                    let row = &dataset.rows[r];
                    let mut xv = Vec::with_capacity(kf);
                    for (j, t) in m.x_terms.iter().enumerate() {
                        if !cache.non_omitted_fe_idx.contains(&j) { continue; }
                        xv.push(t.eval(row)?);
                    }
                    if m.has_intercept && cache.non_omitted_fe_idx.contains(&m.x_terms.len()) {
                        xv.push(1.0);
                    }
                    let mut var = 0.0;
                    for a in 0..kf {
                        for b in 0..kf {
                            var += xv[a] * m.vcov[a][b] * xv[b];
                        }
                    }
                    Some(var.max(0.0).sqrt())
                })
                .collect();
            Ok(vec![("S.E. of linear prediction".to_string(), vals)])
        }
        GlmmPredictMode::Eta { cond } => {
            let zu_rows = if *cond == GlmmCondMode::FixedOnly || *cond == GlmmCondMode::Marginal {
                vec![Some(0.0); n_total]
            } else {
                build_zu_for_rows(*cond == GlmmCondMode::EbModes)
            };
            let vals: Vec<Option<f64>> = (0..n_total)
                .map(|r| Some(eval_xb(r)? + zu_rows[r]?))
                .collect();
            Ok(vec![("Linear prediction".to_string(), vals)])
        }
        GlmmPredictMode::Mu { cond, outcome_idx } => {
            let is_marg = *cond == GlmmCondMode::Marginal;
            let zu_rows = match cond {
                GlmmCondMode::FixedOnly | GlmmCondMode::Marginal => vec![Some(0.0); n_total],
                GlmmCondMode::EbModes => build_zu_for_rows(true),
                GlmmCondMode::EbMeans => build_zu_for_rows(false),
            };
            let theta_re = &cache.opt_params[kf + ka..];
            let g_mats: Vec<Vec<Vec<f64>>> = if is_marg {
                cache.re_layouts.iter().map(|lay| unpack_glmm_re_cov(lay, theta_re)).collect()
            } else {
                Vec::new()
            };
            let (gh_z, gh_w) = if is_marg {
                gauss_hermite_prob(15)
            } else {
                (Vec::new(), Vec::new())
            };
            if cache.family == MeFamily::Ordinal {
                let k_cat = cache.categories.len();
                let targets: Vec<usize> = if let Some(oi) = outcome_idx {
                    vec![*oi]
                } else {
                    (0..k_cat).collect()
                };
                let mut out = Vec::with_capacity(targets.len());
                for c_idx in targets {
                    let vals: Vec<Option<f64>> = (0..n_total)
                        .map(|r| {
                            let xb = eval_xb(r)?;
                            if is_marg {
                                let v_re = row_re_var_from_gmats(m, &dataset.rows[r], &g_mats)?;
                                Some(eval_glmm_marginal_mu(
                                    cache.family,
                                    cache.link,
                                    xb,
                                    v_re,
                                    1.0,
                                    &aux_vals,
                                    Some(c_idx),
                                    &gh_z,
                                    &gh_w,
                                ))
                            } else {
                                let eta = xb + zu_rows[r]?;
                                let fh = if c_idx >= aux_vals.len() {
                                    1.0
                                } else {
                                    cum_cdf(cache.link, aux_vals[c_idx] - eta)
                                };
                                let fl = if c_idx == 0 {
                                    0.0
                                } else {
                                    cum_cdf(cache.link, aux_vals[c_idx - 1] - eta)
                                };
                                Some((fh - fl).clamp(0.0, 1.0))
                            }
                        })
                        .collect();
                    out.push((format!("Pr({}=={})", m.depvars[0], cache.categories[c_idx]), vals));
                }
                return Ok(out);
            }
            let vals: Vec<Option<f64>> = (0..n_total)
                .map(|r| {
                    let xb = eval_xb(r)?;
                    let nt = if cache.family == MeFamily::Binomial {
                        eval_n_trials(&dataset.rows[r])?
                    } else {
                        1.0
                    };
                    if is_marg {
                        let v_re = row_re_var_from_gmats(m, &dataset.rows[r], &g_mats)?;
                        Some(eval_glmm_marginal_mu(
                            cache.family,
                            cache.link,
                            xb,
                            v_re,
                            nt,
                            &aux_vals,
                            None,
                            &gh_z,
                            &gh_w,
                        ))
                    } else {
                        let eta = xb + zu_rows[r]?;
                        let mu = inv_link(cache.link, eta);
                        Some(if cache.family == MeFamily::Binomial {
                            mu * nt
                        } else {
                            mu
                        })
                    }
                })
                .collect();
            Ok(vec![("Predicted mean".to_string(), vals)])
        }
        GlmmPredictMode::Reffects { use_modes, relevel }
        | GlmmPredictMode::Reses { use_modes, relevel } => {
            let is_se = matches!(mode, GlmmPredictMode::Reses { .. });
            let (u_by_eq, se_by_eq) = compute_glmm_eb(cache, *use_modes);
            let target_eqs: Vec<usize> = if let Some(rl) = relevel {
                let tl = rl.to_ascii_lowercase();
                let hits: Vec<usize> = m
                    .re_specs
                    .iter()
                    .enumerate()
                    .filter(|(_, sp)| sp.level_var.to_ascii_lowercase() == tl)
                    .map(|(i, _)| i)
                    .collect();
                if hits.is_empty() {
                    return Err(rc_err(198, format!("relevel({rl}) not found in model")));
                }
                hits
            } else {
                (0..m.re_specs.len()).collect()
            };
            let mut out = Vec::new();
            for eq_idx in target_eqs {
                let lay = &cache.re_layouts[eq_idx];
                let sp = &m.re_specs[eq_idx];
                let n_terms = m.re_term_names[eq_idx].len();
                let lvl = &sp.level_var;
                let mut cols: Vec<Vec<Option<f64>>> = vec![vec![None; n_total]; n_terms];
                let src = if is_se { &se_by_eq[eq_idx] } else { &u_by_eq[eq_idx] };
                let li = eq_lvl_idx[eq_idx];
                let kmap = &eq_key_maps[eq_idx];
                let r_col = if !lay.crossed_r_keys.is_empty() {
                    sp.r_var.as_deref().and_then(|rv| dataset.column_index(rv).ok())
                } else {
                    None
                };
                for r in 0..n_total {
                    let key = live_eq_key(&dataset.rows[r], eq_idx, li);
                    if let Some(&sg_id) = kmap.get(&key) {
                        if let Some(uv) = src.get(sg_id) {
                            if let Some(rc) = r_col {
                                let rk = cell_key(&dataset.rows[r][rc]);
                                if let Some(rj) = lay.crossed_r_keys.iter().position(|k| k == &rk) {
                                    if let Some(&val) = uv.get(rj) {
                                        cols[0][r] = Some(val);
                                    }
                                }
                            } else {
                                for (j, &val) in uv.iter().take(n_terms).enumerate() {
                                    cols[j][r] = Some(val);
                                }
                            }
                        }
                    }
                }
                for (j, tn) in m.re_term_names[eq_idx].iter().enumerate() {
                    let lbl = if is_se {
                        format!("E.B. std. err. for {lvl}: {tn}")
                    } else {
                        format!("E.B. r.e. for {lvl}: {tn}")
                    };
                    out.push((lbl, cols[j].clone()));
                }
            }
            Ok(out)
        }
        GlmmPredictMode::Pearson { cond }
        | GlmmPredictMode::Deviance { cond }
        | GlmmPredictMode::Anscombe { cond }
        | GlmmPredictMode::Residuals { cond } => {
            if matches!(cond, GlmmCondMode::Marginal | GlmmCondMode::FixedOnly) {
                return Err(rc_err(198, "conditional(ebmeans|ebmodes) required for residual statistics"));
            }
            let zu_rows = build_zu_for_rows(*cond == GlmmCondMode::EbModes);
            let mut vals = vec![None; n_total];
            for r in 0..n_total {
                let (Some(xb), Some(zu)) = (eval_xb(r), zu_rows[r]) else {
                    continue;
                };
                let Some(raw_y) = dataset.rows[r][cache.depvar_col].as_number() else {
                    continue;
                };
                let y = if cache.family == MeFamily::Bernoulli {
                    if raw_y != 0.0 { 1.0 } else { 0.0 }
                } else {
                    raw_y
                };
                let n_trials = if cache.family == MeFamily::Binomial {
                    let Some(nt) = eval_n_trials(&dataset.rows[r]) else {
                        continue;
                    };
                    nt
                } else {
                    1.0
                };
                let eta = xb + zu;
                let mu = inv_link(cache.link, eta);
                let v = match mode {
                    GlmmPredictMode::Residuals { .. } => y - mu,
                    GlmmPredictMode::Pearson { .. } => match cache.family {
                        MeFamily::Gaussian => {
                            let sigma_e = aux_vals.first().copied().unwrap_or(0.0).clamp(-18.0, 18.0).exp();
                            (y - mu) / sigma_e.max(1e-12)
                        }
                        MeFamily::Bernoulli => (y - mu) / (mu * (1.0 - mu)).max(1e-12).sqrt(),
                        MeFamily::Binomial => {
                            let p = mu.clamp(1e-12, 1.0 - 1e-12);
                            (y - n_trials * p) / (n_trials * p * (1.0 - p)).sqrt()
                        }
                        MeFamily::Poisson => (y - mu) / mu.max(1e-12).sqrt(),
                        MeFamily::NbinomialMean => {
                            let alpha = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
                            let m_p = mu.max(1e-12);
                            (y - m_p) / (m_p * (1.0 + alpha * m_p)).sqrt()
                        }
                        MeFamily::NbinomialConstant => {
                            let delta = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
                            let m_p = mu.max(1e-12);
                            (y - m_p) / (m_p * (1.0 + delta)).sqrt()
                        }
                        MeFamily::Gamma => (y - mu) / mu.max(1e-12),
                        _ => y - mu,
                    },
                    GlmmPredictMode::Deviance { .. } => {
                        let d2 = match cache.family {
                            MeFamily::Bernoulli => {
                                let p = mu.clamp(1e-15, 1.0 - 1e-15);
                                if y > 0.5 { -2.0 * p.ln() } else { -2.0 * (1.0 - p).ln() }
                            }
                            MeFamily::Binomial => {
                                let p = mu.clamp(1e-15, 1.0 - 1e-15);
                                let m_exp = n_trials * p;
                                let t1 = if y > 0.0 { y * (y / m_exp.max(1e-15)).ln() } else { 0.0 };
                                let t2 = if y < n_trials {
                                    (n_trials - y) * ((n_trials - y) / (n_trials - m_exp).max(1e-15)).ln()
                                } else {
                                    0.0
                                };
                                2.0 * (t1 + t2)
                            }
                            MeFamily::Poisson => {
                                let m_exp = mu.max(1e-15);
                                if y > 0.0 { 2.0 * (y * (y / m_exp).ln() - (y - m_exp)) } else { 2.0 * m_exp }
                            }
                            MeFamily::NbinomialMean => {
                                let alpha = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
                                let inv_a = 1.0 / alpha.max(1e-12);
                                let m_exp = mu.max(1e-15);
                                let t1 = if y > 0.0 { y * (y / m_exp).ln() } else { 0.0 };
                                let t2 = (y + inv_a) * ((1.0 + alpha * y.max(0.0)) / (1.0 + alpha * m_exp)).ln();
                                2.0 * (t1 - t2)
                            }
                            MeFamily::NbinomialConstant => {
                                let delta = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp().max(1e-12);
                                let m_exp = mu.max(1e-15);
                                let ll_fit = {
                                    let rf = (m_exp / delta).max(1e-12);
                                    ln_gamma(y + rf) - ln_gamma(rf) - ln_gamma(y + 1.0)
                                        - rf * (1.0 + delta).ln()
                                        + y * (delta / (1.0 + delta)).ln()
                                };
                                let ll_sat = if y > 0.0 {
                                    let rs = (y / delta).max(1e-12);
                                    ln_gamma(y + rs) - ln_gamma(rs) - ln_gamma(y + 1.0)
                                        - rs * (1.0 + delta).ln()
                                        + y * (delta / (1.0 + delta)).ln()
                                } else {
                                    0.0
                                };
                                2.0 * (ll_sat - ll_fit)
                            }
                            MeFamily::Gamma => {
                                let m_exp = mu.max(1e-15);
                                2.0 * ((y - m_exp) / m_exp - (y.max(1e-15) / m_exp).ln())
                            }
                            _ => (y - mu).powi(2),
                        };
                        let m_cmp = if cache.family == MeFamily::Binomial { n_trials * mu } else { mu };
                        let sgn = if y >= m_cmp { 1.0 } else { -1.0 };
                        sgn * d2.max(0.0).sqrt()
                    }
                    GlmmPredictMode::Anscombe { .. } => match cache.family {
                        MeFamily::Bernoulli => {
                            let p = mu.clamp(1e-12, 1.0 - 1e-12);
                            (beta_2_3_inc(y) - beta_2_3_inc(p)) / (p * (1.0 - p)).powf(1.0 / 6.0)
                        }
                        MeFamily::Binomial => {
                            let p = mu.clamp(1e-12, 1.0 - 1e-12);
                            let y_prop = (y / n_trials).clamp(0.0, 1.0);
                            n_trials.sqrt() * (beta_2_3_inc(y_prop) - beta_2_3_inc(p))
                                / (p * (1.0 - p)).powf(1.0 / 6.0)
                        }
                        MeFamily::Poisson => {
                            1.5 * (y.powf(2.0 / 3.0) - mu.max(1e-12).powf(2.0 / 3.0))
                                / mu.max(1e-12).powf(1.0 / 6.0)
                        }
                        MeFamily::NbinomialMean => {
                            let alpha = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
                            let m_p = mu.max(1e-12);
                            (nb_anscombe_int(y.max(0.0), alpha) - nb_anscombe_int(m_p, alpha))
                                / (m_p * (1.0 + alpha * m_p)).powf(1.0 / 6.0)
                        }
                        MeFamily::NbinomialConstant => {
                            let delta = aux_vals.first().copied().unwrap_or(0.0).clamp(-15.0, 15.0).exp();
                            let m_p = mu.max(1e-12);
                            1.5 * (y.max(0.0).powf(2.0 / 3.0) - m_p.powf(2.0 / 3.0))
                                / (m_p.powf(1.0 / 6.0) * (1.0 + delta).sqrt())
                        }
                        MeFamily::Gamma => {
                            let m_c = mu.max(1e-12).cbrt();
                            3.0 * (y.max(0.0).cbrt() - m_c) / m_c
                        }
                        _ => y - mu,
                    },
                    _ => unreachable!(),
                };
                vals[r] = Some(v);
            }
            Ok(vec![("Residuals".to_string(), vals)])
        }
        GlmmPredictMode::Pr { cond, lo, hi }
        | GlmmPredictMode::Expected { cond, lo, hi }
        | GlmmPredictMode::Ystar { cond, lo, hi } => {
            let zu_rows = if *cond == GlmmCondMode::FixedOnly || *cond == GlmmCondMode::Marginal {
                vec![Some(0.0); n_total]
            } else {
                build_zu_for_rows(*cond == GlmmCondMode::EbModes)
            };
            let sigma_e = aux_vals.first().copied().unwrap_or(0.0).clamp(-18.0, 18.0).exp();
            let theta_re = &cache.opt_params[kf + ka..];
            let g_mats: Vec<Vec<Vec<f64>>> = cache
                .re_layouts
                .iter()
                .map(|lay| unpack_glmm_re_cov(lay, theta_re))
                .collect();
            let vals: Vec<Option<f64>> = (0..n_total)
                .map(|r| {
                    let xb = eval_xb(r)?;
                    let mu = if *cond == GlmmCondMode::Marginal {
                        xb
                    } else {
                        xb + zu_rows[r]?
                    };
                    let s = if *cond == GlmmCondMode::Marginal {
                        let v_re = row_re_var_from_gmats(m, &dataset.rows[r], &g_mats)?;
                        (sigma_e * sigma_e + v_re).max(1e-24).sqrt()
                    } else {
                        sigma_e.max(1e-12)
                    };
                    Some(match mode {
                        GlmmPredictMode::Pr { .. } => normal_pred_pr(mu, s, *lo, *hi),
                        GlmmPredictMode::Expected { .. } => normal_pred_e(mu, s, *lo, *hi),
                        GlmmPredictMode::Ystar { .. } => normal_pred_ystar(mu, s, *lo, *hi),
                        _ => unreachable!(),
                    })
                })
                .collect();
            let lbl = match mode {
                GlmmPredictMode::Pr { .. } => "Predicted probability",
                GlmmPredictMode::Expected { .. } => "E(y|a<y<b)",
                _ => "E(y*)",
            };
            Ok(vec![(lbl.to_string(), vals)])
        }
        GlmmPredictMode::Surv { cond }
        | GlmmPredictMode::Hazard { cond }
        | GlmmPredictMode::Mean { cond }
        | GlmmPredictMode::Median { cond } => {
            let dist = cache.surv_dist.unwrap_or(MeSurvDist::Weibull);
            let aft = cache.surv_aft;
            let zu_rows = if *cond == GlmmCondMode::FixedOnly || *cond == GlmmCondMode::Marginal {
                vec![Some(0.0); n_total]
            } else {
                build_zu_for_rows(*cond == GlmmCondMode::EbModes)
            };
            let theta_re = &cache.opt_params[kf + ka..];
            let g_mats: Vec<Vec<Vec<f64>>> = cache
                .re_layouts
                .iter()
                .map(|lay| unpack_glmm_re_cov(lay, theta_re))
                .collect();
            let (gh_z, gh_w) = gauss_hermite_prob(15);
            let vals: Vec<Option<f64>> = (0..n_total)
                .map(|r| {
                    let xb = eval_xb(r)?;
                    let v_re = if *cond == GlmmCondMode::Marginal {
                        row_re_var_from_gmats(m, &dataset.rows[r], &g_mats)?
                    } else {
                        0.0
                    };
                    let sd_re = v_re.max(0.0).sqrt();
                    let eta_c = xb + zu_rows[r]?;
                    let t_opt = cache.t_col.and_then(|c| dataset.rows[r][c].as_number());
                    match mode {
                        GlmmPredictMode::Mean { .. } => {
                            let m_base = if *cond == GlmmCondMode::Marginal {
                                surv_cond_mean(dist, aft, xb, &aux_vals) * (0.5 * v_re).exp()
                            } else {
                                surv_cond_mean(dist, aft, eta_c, &aux_vals)
                            };
                            m_base.is_finite().then_some(m_base)
                        }
                        GlmmPredictMode::Median { .. } => {
                            let med = if *cond == GlmmCondMode::Marginal {
                                surv_marg_median(dist, aft, xb, sd_re, &aux_vals, &gh_z, &gh_w)
                            } else {
                                surv_cond_median(dist, aft, eta_c, &aux_vals)
                            };
                            med.is_finite().then_some(med)
                        }
                        GlmmPredictMode::Surv { .. } => {
                            let t = t_opt?;
                            if t <= 0.0 {
                                return Some(1.0);
                            }
                            let sv = if *cond == GlmmCondMode::Marginal && sd_re > 1e-12 {
                                surv_marg_surv(dist, aft, t, xb, sd_re, &aux_vals, &gh_z, &gh_w)
                            } else {
                                surv_ln_g_ln_s(dist, aft, t, t.ln(), eta_c, &aux_vals).1.exp()
                            };
                            Some(sv)
                        }
                        GlmmPredictMode::Hazard { .. } => {
                            let t = t_opt?;
                            if t <= 0.0 {
                                return None;
                            }
                            let hv = if *cond == GlmmCondMode::Marginal && sd_re > 1e-12 {
                                surv_marg_hazard(dist, aft, t, xb, sd_re, &aux_vals, &gh_z, &gh_w)
                            } else {
                                let (lg, ls) = surv_ln_g_ln_s(dist, aft, t, t.ln(), eta_c, &aux_vals);
                                (lg - ls).exp()
                            };
                            hv.is_finite().then_some(hv)
                        }
                        _ => unreachable!(),
                    }
                })
                .collect();
            let lbl = match mode {
                GlmmPredictMode::Surv { .. } => "Predicted survivor function",
                GlmmPredictMode::Hazard { .. } => "Predicted hazard function",
                GlmmPredictMode::Mean { .. } => "Predicted mean survival time",
                _ => "Predicted median survival time",
            };
            Ok(vec![(lbl.to_string(), vals)])
        }
    }
}

pub fn normal_pred_pr(mu: f64, s: f64, lo: Option<f64>, hi: Option<f64>) -> f64 {
    let f_hi = match hi {
        None => 1.0,
        Some(b) => normal_cdf((b - mu) / s),
    };
    let f_lo = match lo {
        None => 0.0,
        Some(a) => normal_cdf((a - mu) / s),
    };
    (f_hi - f_lo).clamp(0.0, 1.0)
}

pub fn normal_pred_e(mu: f64, s: f64, lo: Option<f64>, hi: Option<f64>) -> f64 {
    let (za, fa, pa) = match lo {
        None => (f64::NEG_INFINITY, 0.0, 0.0),
        Some(a) => {
            let z = (a - mu) / s;
            (z, normal_pdf(z), normal_cdf(z))
        }
    };
    let (zb, fb, pb) = match hi {
        None => (f64::INFINITY, 0.0, 1.0),
        Some(b) => {
            let z = (b - mu) / s;
            (z, normal_pdf(z), normal_cdf(z))
        }
    };
    let denom = if za > 0.0 && zb > 0.0 {
        (normal_cdf(-za) - normal_cdf(-zb)).max(1e-300)
    } else {
        (pb - pa).max(1e-300)
    };
    mu + s * (fa - fb) / denom
}

pub fn normal_pred_ystar(mu: f64, s: f64, lo: Option<f64>, hi: Option<f64>) -> f64 {
    let pa = lo.map(|a| normal_cdf((a - mu) / s)).unwrap_or(0.0);
    let pb = hi.map(|b| normal_cdf((b - mu) / s)).unwrap_or(1.0);
    let fa = lo.map(|a| normal_pdf((a - mu) / s)).unwrap_or(0.0);
    let fb = hi.map(|b| normal_pdf((b - mu) / s)).unwrap_or(0.0);
    let t_lo = lo.map(|a| pa * a).unwrap_or(0.0);
    let t_hi = hi.map(|b| (1.0 - pb) * b).unwrap_or(0.0);
    t_lo + t_hi + (pb - pa) * mu + s * (fa - fb)
}

pub fn surv_cond_mean(dist: MeSurvDist, aft: bool, eta: f64, aux_vals: &[f64]) -> f64 {
    match dist {
        MeSurvDist::Exponential => {
            let e = if aft { eta } else { -eta };
            e.clamp(-40.0, 40.0).exp()
        }
        MeSurvDist::Weibull => {
            let p = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0).exp();
            let base = if aft { eta } else { -eta / p };
            base.clamp(-40.0, 40.0).exp() * ln_gamma(1.0 + 1.0 / p).exp()
        }
        MeSurvDist::Lognormal => {
            let s = aux_vals.first().copied().unwrap_or(0.0).clamp(-12.0, 12.0).exp();
            (eta + 0.5 * s * s).clamp(-40.0, 40.0).exp()
        }
        MeSurvDist::Loglogistic => {
            let g = aux_vals.first().copied().unwrap_or(0.0).clamp(-12.0, 12.0).exp();
            if g >= 1.0 {
                f64::NAN
            } else {
                let pg = std::f64::consts::PI * g;
                eta.clamp(-40.0, 40.0).exp() * pg / pg.sin().max(1e-12)
            }
        }
        MeSurvDist::Gamma => eta.clamp(-40.0, 40.0).exp(),
    }
}

pub fn surv_cond_median(dist: MeSurvDist, aft: bool, eta: f64, aux_vals: &[f64]) -> f64 {
    match dist {
        MeSurvDist::Exponential => {
            let e = if aft { eta } else { -eta };
            e.clamp(-40.0, 40.0).exp() * 2.0_f64.ln()
        }
        MeSurvDist::Weibull => {
            let p = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0).exp();
            let base = if aft { eta } else { -eta / p };
            base.clamp(-40.0, 40.0).exp() * 2.0_f64.ln().powf(1.0 / p)
        }
        MeSurvDist::Lognormal | MeSurvDist::Loglogistic => eta.clamp(-40.0, 40.0).exp(),
        MeSurvDist::Gamma => {
            let logs = aux_vals.first().copied().unwrap_or(0.0).clamp(-10.0, 10.0);
            let k = (-2.0 * logs).exp();
            let mut lo = 0.0;
            let mut hi = k.max(1.0) * 2.0;
            while gamma_q(k, hi) > 0.5 && hi < 1e8 {
                hi *= 2.0;
            }
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if gamma_q(k, mid) > 0.5 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi) * eta.clamp(-40.0, 40.0).exp() / k
        }
    }
}

pub fn surv_marg_surv(
    dist: MeSurvDist,
    aft: bool,
    t: f64,
    xb: f64,
    sd_re: f64,
    aux_vals: &[f64],
    gh_z: &[f64],
    gh_w: &[f64],
) -> f64 {
    if t <= 0.0 {
        return 1.0;
    }
    let ln_t = t.ln();
    gh_z.iter()
        .zip(gh_w.iter())
        .map(|(&zk, &wk)| wk * surv_ln_g_ln_s(dist, aft, t, ln_t, xb + sd_re * zk, aux_vals).1.exp())
        .sum::<f64>()
        .clamp(0.0, 1.0)
}

/// Marginal median survival time solving `S_marg(t) = 0.5`.
/// For symmetric AFT error distributions (`Lognormal`, `Loglogistic`), equals the conditional median at `u = 0`.
#[allow(clippy::too_many_arguments)]
pub fn surv_marg_median(
    dist: MeSurvDist,
    aft: bool,
    xb: f64,
    sd_re: f64,
    aux_vals: &[f64],
    gh_z: &[f64],
    gh_w: &[f64],
) -> f64 {
    let base = surv_cond_median(dist, aft, xb, aux_vals);
    if sd_re <= 1e-12
        || matches!(dist, MeSurvDist::Lognormal | MeSurvDist::Loglogistic)
        || !base.is_finite()
        || base <= 0.0
    {
        return base;
    }
    let mut lo = base;
    let mut hi = base;
    while surv_marg_surv(dist, aft, lo, xb, sd_re, aux_vals, gh_z, gh_w) < 0.5 && lo > 1e-12 {
        lo *= 0.5;
    }
    while surv_marg_surv(dist, aft, hi, xb, sd_re, aux_vals, gh_z, gh_w) > 0.5 && hi < 1e12 {
        hi *= 2.0;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if surv_marg_surv(dist, aft, mid, xb, sd_re, aux_vals, gh_z, gh_w) > 0.5 {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-10 * (1.0 + mid) {
            break;
        }
    }
    0.5 * (lo + hi)
}

pub fn surv_marg_hazard(
    dist: MeSurvDist,
    aft: bool,
    t: f64,
    xb: f64,
    sd_re: f64,
    aux_vals: &[f64],
    gh_z: &[f64],
    gh_w: &[f64],
) -> f64 {
    if t <= 0.0 {
        return f64::NAN;
    }
    let ln_t = t.ln();
    let mut num = 0.0;
    let mut den = 0.0;
    for (&zk, &wk) in gh_z.iter().zip(gh_w.iter()) {
        let (lg, ls) = surv_ln_g_ln_s(dist, aft, t, ln_t, xb + sd_re * zk, aux_vals);
        num += wk * lg.exp();
        den += wk * ls.exp();
    }
    if den > 1e-300 {
        num / den
    } else {
        f64::NAN
    }
}

fn row_re_var_from_gmats(m: &MeFittedModel, row: &[Cell], g_mats: &[Vec<Vec<f64>>]) -> Option<f64> {
    let mut v_tot = 0.0;
    for (eq_idx, g) in g_mats.iter().enumerate() {
        let sp = &m.re_specs[eq_idx];
        if sp.r_var.is_some() {
            v_tot += g[0][0];
        } else {
            let mut zv = Vec::new();
            for t in &m.re_terms[eq_idx] {
                zv.push(t.eval(row)?);
            }
            if m.re_term_names[eq_idx].last().map(|s| s.as_str()) == Some("_cons") {
                zv.push(1.0);
            }
            for i in 0..zv.len().min(g.len()) {
                for j in 0..zv.len().min(g[i].len()) {
                    v_tot += zv[i] * g[i][j] * zv[j];
                }
            }
        }
    }
    Some(v_tot.max(0.0))
}

// ---------------------------------------------------------------------------
// Optimizer (BFGS with central-diff gradient & backtracking line search)
// ---------------------------------------------------------------------------

fn bfgs_max<F>(x0: &[f64], max_iter: usize, tol: f64, f: &F) -> (Vec<f64>, f64, usize)
where
    F: Fn(&[f64]) -> Option<f64>,
{
    let k = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x).unwrap_or(-1e300);
    if k == 0 {
        return (x, fx, 0);
    }

    let grad = |pt: &[f64]| -> Option<Vec<f64>> {
        let mut g = vec![0.0; k];
        for i in 0..k {
            let h = 1e-5 * (1.0 + pt[i].abs());
            let mut xp = pt.to_vec();
            let mut xm = pt.to_vec();
            xp[i] += h;
            xm[i] -= h;
            let fp = f(&xp)?;
            let fm = f(&xm)?;
            g[i] = (fp - fm) / (2.0 * h);
        }
        Some(g)
    };

    let mut g = match grad(&x) {
        Some(gv) => gv,
        None => return (x, fx, 0),
    };
    let mut h_inv = vec![vec![0.0; k]; k];
    for i in 0..k {
        h_inv[i][i] = 1.0;
    }

    let mut iters = 0usize;
    for iter in 0..max_iter {
        iters = iter + 1;
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < tol {
            break;
        }
        let mut d = mat_vec(&h_inv, &g);
        let mut gd = dot(&g, &d);
        if gd <= 0.0 || !gd.is_finite() {
            d = g.clone();
            h_inv = vec![vec![0.0; k]; k];
            for i in 0..k {
                h_inv[i][i] = 1.0;
            }
            gd = dot(&g, &d);
        }
        let dnorm = d.iter().map(|v| v * v).sum::<f64>().sqrt();
        if dnorm > 5.0 {
            let sc = 5.0 / dnorm;
            for v in &mut d {
                *v *= sc;
            }
            gd *= sc;
        }

        let mut alpha = 1.0;
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..30 {
            let cand: Vec<f64> = x
                .iter()
                .zip(d.iter())
                .map(|(xi, di)| xi + alpha * di)
                .collect();
            if let Some(fc) = f(&cand) {
                if fc >= fx + 1e-4 * alpha * gd {
                    x_new = cand;
                    f_new = fc;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
        let s: Vec<f64> = x_new.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let f_diff = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        if f_diff < 1e-11 && s.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-8 {
            break;
        }
        let g_new = match grad(&x) {
            Some(gv) => gv,
            None => break,
        };
        let y: Vec<f64> = g.iter().zip(g_new.iter()).map(|(a, b)| a - b).collect();
        let sy = dot(&s, &y);
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            let hy = mat_vec(&h_inv, &y);
            let yhy = dot(&y, &hy);
            let fac = (1.0 + rho * yhy) * rho;
            for i in 0..k {
                for j in 0..k {
                    h_inv[i][j] += fac * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
            symmetrize(&mut h_inv);
        }
        g = g_new;
    }
    (x, fx, iters)
}

fn bfgs_max_grad<F, G>(
    x0: &[f64],
    max_iter: usize,
    tol: f64,
    f_and_g: &F,
    f_only: &G,
) -> (Vec<f64>, f64, usize)
where
    F: Fn(&[f64]) -> Option<(f64, Vec<f64>)>,
    G: Fn(&[f64]) -> Option<f64>,
{
    let k = x0.len();
    let mut x = x0.to_vec();
    if k == 0 {
        return (x, f_only(x0).unwrap_or(-1e300), 0);
    }
    let (mut fx, mut g) = match f_and_g(&x) {
        Some(v) => v,
        None => return (x, -1e300, 0),
    };
    let mut h_inv = vec![vec![0.0; k]; k];
    for i in 0..k {
        h_inv[i][i] = 1.0;
    }

    let mut iters = 0usize;
    for iter in 0..max_iter {
        iters = iter + 1;
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < tol {
            break;
        }
        let mut d = mat_vec(&h_inv, &g);
        let mut gd = dot_slice(&g, &d);
        if gd <= 0.0 || !gd.is_finite() {
            d = g.clone();
            h_inv = vec![vec![0.0; k]; k];
            for i in 0..k {
                h_inv[i][i] = 1.0;
            }
            gd = dot_slice(&g, &d);
        }
        let dnorm = d.iter().map(|v| v * v).sum::<f64>().sqrt();
        if dnorm > 5.0 {
            let sc = 5.0 / dnorm;
            for v in &mut d {
                *v *= sc;
            }
            gd *= sc;
        }

        let mut alpha = 1.0;
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..30 {
            let cand: Vec<f64> = x
                .iter()
                .zip(d.iter())
                .map(|(xi, di)| xi + alpha * di)
                .collect();
            if let Some(fc) = f_only(&cand) {
                if fc >= fx + 1e-4 * alpha * gd {
                    x_new = cand;
                    f_new = fc;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
        let s: Vec<f64> = x_new.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let f_diff = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        if f_diff < 1e-11 && s.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-8 {
            break;
        }
        let (fg_val, g_new) = match f_and_g(&x) {
            Some(v) => v,
            None => break,
        };
        fx = fg_val;
        let y: Vec<f64> = g.iter().zip(g_new.iter()).map(|(a, b)| a - b).collect();
        let sy = dot_slice(&s, &y);
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            let hy = mat_vec(&h_inv, &y);
            let yhy = dot_slice(&y, &hy);
            let fac = (1.0 + rho * yhy) * rho;
            for i in 0..k {
                for j in 0..k {
                    h_inv[i][j] += fac * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
            symmetrize(&mut h_inv);
        }
        g = g_new;
    }
    (x, fx, iters)
}

// ---------------------------------------------------------------------------
// Conversion between log-Cholesky opt params and Stata estimation metric
// ---------------------------------------------------------------------------

fn opt_to_stata_est(
    cache: &GlmmCache,
    opt_p: &[f64],
) -> (Vec<f64>, Vec<String>, Vec<String>, Vec<Vec<usize>>, Vec<usize>) {
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let mut b = opt_p[..kf].to_vec();
    let mut eqs = vec![String::new(); kf];
    let mut names = vec![String::new(); kf];

    let aux_vals = unpack_aux(cache, &opt_p[kf..kf + ka]);
    let mut aux_idxs = Vec::new();
    match cache.family {
        MeFamily::Ordinal => {
            for (k, &cv) in aux_vals.iter().enumerate() {
                aux_idxs.push(b.len());
                b.push(cv);
                eqs.push("/".to_string());
                names.push(format!("cut{}", k + 1));
            }
        }
        MeFamily::NbinomialMean | MeFamily::NbinomialConstant => {
            aux_idxs.push(b.len());
            b.push(aux_vals[0]);
            eqs.push("/".to_string());
            names.push(if cache.family == MeFamily::NbinomialConstant {
                "lndelta".to_string()
            } else {
                "lnalpha".to_string()
            });
        }
        MeFamily::Gaussian | MeFamily::Tobit | MeFamily::Intreg => {
            aux_idxs.push(b.len());
            b.push(aux_vals[0]);
            eqs.push("/".to_string());
            names.push("lnsig_e".to_string());
        }
        MeFamily::Gamma => {
            aux_idxs.push(b.len());
            b.push(aux_vals[0]);
            eqs.push("/".to_string());
            names.push("logs".to_string());
        }
        MeFamily::Survival if ka > 0 => {
            aux_idxs.push(b.len());
            b.push(aux_vals[0]);
            eqs.push("/".to_string());
            names.push(match cache.surv_dist.unwrap_or(MeSurvDist::Weibull) {
                MeSurvDist::Weibull => "ln_p".to_string(),
                MeSurvDist::Lognormal => "lnsigma".to_string(),
                MeSurvDist::Loglogistic => "lngamma".to_string(),
                MeSurvDist::Gamma => "logs".to_string(),
                MeSurvDist::Exponential => "ln_p".to_string(),
            });
        }
        _ => {}
    }

    let theta_re = &opt_p[kf + ka..];
    let mut re_idxs = Vec::with_capacity(cache.re_layouts.len());
    for lay in &cache.re_layouts {
        let g = unpack_glmm_re_cov(lay, theta_re);
        let lvl = lay.eq_idx + 1;
        let mut idxs = Vec::new();
        match &lay.cov_type {
            ReCovType::Identity | ReCovType::Independent if lay.is_r_factor || matches!(lay.cov_type, ReCovType::Identity) => {
                idxs.push(b.len());
                b.push(g[0][0].max(1e-16).sqrt().ln());
                eqs.push(format!("lns{lvl}_1_1"));
                names.push("_cons".to_string());
            }
            ReCovType::Independent => {
                for j in 0..lay.q {
                    idxs.push(b.len());
                    b.push(g[j][j].max(1e-16).sqrt().ln());
                    eqs.push(format!("lns{lvl}_1_{}", j + 1));
                    names.push("_cons".to_string());
                }
            }
            ReCovType::Exchangeable => {
                idxs.push(b.len());
                b.push(g[0][0].max(1e-16).sqrt().ln());
                eqs.push(format!("lns{lvl}_1_1"));
                names.push("_cons".to_string());
                let rho = if lay.q > 1 && g[0][0] > 1e-16 {
                    (g[0][1] / g[0][0]).clamp(-0.99999, 0.99999)
                } else {
                    0.0
                };
                idxs.push(b.len());
                b.push(rho.atanh());
                eqs.push(format!("atr{lvl}_1_1_2"));
                names.push("_cons".to_string());
            }
            ReCovType::Unstructured => {
                for j in 0..lay.q {
                    idxs.push(b.len());
                    b.push(g[j][j].max(1e-16).sqrt().ln());
                    eqs.push(format!("lns{lvl}_1_{}", j + 1));
                    names.push("_cons".to_string());
                }
                for i in 0..lay.q {
                    for j in (i + 1)..lay.q {
                        let d = (g[i][i] * g[j][j]).max(1e-24).sqrt();
                        let rho = (g[i][j] / d).clamp(-0.99999, 0.99999);
                        idxs.push(b.len());
                        b.push(rho.atanh());
                        eqs.push(format!("atr{lvl}_1_{}_{}", i + 1, j + 1));
                        names.push("_cons".to_string());
                    }
                }
            }
            _ => {}
        }
        re_idxs.push(idxs);
    }

    (b, eqs, names, re_idxs, aux_idxs)
}

fn stata_est_to_opt(cache: &GlmmCache, est_p: &[f64], re_idxs: &[Vec<usize>], aux_idxs: &[usize]) -> Option<Vec<f64>> {
    let kf = cache.p_fe;
    let ka = cache.n_aux;
    let mut out = cache.opt_params.clone();
    out[..kf].copy_from_slice(&est_p[..kf]);
    if cache.family == MeFamily::Ordinal {
        for (i, &ai) in aux_idxs.iter().enumerate() {
            out[kf + i] = if i == 0 {
                est_p[ai]
            } else {
                (est_p[ai] - est_p[aux_idxs[i - 1]]).max(1e-8).ln()
            };
        }
    } else if !aux_idxs.is_empty() {
        out[kf] = est_p[aux_idxs[0]];
    }
    let re_off = kf + ka;
    for lay in &cache.re_layouts {
        let idxs = &re_idxs[lay.eq_idx];
        match &lay.cov_type {
            ReCovType::Identity | ReCovType::Independent if lay.is_r_factor || matches!(lay.cov_type, ReCovType::Identity) => {
                out[re_off + lay.offset] = est_p[idxs[0]];
            }
            ReCovType::Independent => {
                for j in 0..lay.q {
                    out[re_off + lay.offset + j] = est_p[idxs[j]];
                }
            }
            ReCovType::Exchangeable => {
                out[re_off + lay.offset] = est_p[idxs[0]];
                let rho = est_p[idxs[1]].tanh();
                let lo = if lay.q > 1 { -1.0 / (lay.q as f64 - 1.0) + 1e-4 } else { -0.9999 };
                let p = ((rho - lo) / (1.0 - 1e-4 - lo)).clamp(1e-6, 1.0 - 1e-6);
                out[re_off + lay.offset + 1] = logit_clamped(p);
            }
            ReCovType::Unstructured => {
                let q = lay.q;
                let sds: Vec<f64> = (0..q).map(|j| est_p[idxs[j]].clamp(-14.0, 14.0).exp()).collect();
                let mut g = vec![vec![0.0; q]; q];
                for j in 0..q {
                    g[j][j] = sds[j] * sds[j];
                }
                let mut k = q;
                for i in 0..q {
                    for j in (i + 1)..q {
                        let rho = est_p[idxs[k]].tanh().clamp(-0.9999, 0.9999);
                        let c = rho * sds[i] * sds[j];
                        g[i][j] = c;
                        g[j][i] = c;
                        k += 1;
                    }
                }
                let l = cholesky_lower_mat(&g)?;
                let mut pi = 0usize;
                for i in 0..q {
                    out[re_off + lay.offset + pi] = l[i][i].max(1e-16).ln();
                    pi += 1;
                }
                for i in 0..q {
                    for j in 0..i {
                        out[re_off + lay.offset + pi] = l[i][j];
                        pi += 1;
                    }
                }
            }
            _ => {}
        }
    }
    Some(out)
}

fn cell_key(c: &Cell) -> String {
    match c {
        Cell::Number(v) => {
            if (*v - v.round()).abs() < 1e-9 {
                format!("{}", v.round() as i64)
            } else {
                format!("{v}")
            }
        }
        Cell::String(s) => s.clone(),
        Cell::Missing | Cell::ExtendedMissing(_) => ".".to_string(),
    }
}

// ---------------------------------------------------------------------------
// Build recursive tree `GlmmNode` for nested models
// ---------------------------------------------------------------------------

fn build_nested_tree(
    lvl_idx: usize,
    obs_indices: &[usize],
    obs_lvl_sg_ids: &[Vec<usize>],
    lvl_dims: &[usize],
    sg_weights: &[HashMap<usize, f64>],
) -> Vec<GlmmNode> {
    let mut grouped: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &oi in obs_indices {
        let sg = obs_lvl_sg_ids[lvl_idx][oi];
        grouped.entry(sg).or_default().push(oi);
    }
    let is_leaf = lvl_idx + 1 == lvl_dims.len();
    let mut nodes = Vec::with_capacity(grouped.len());
    for (sg_id, list) in grouped {
        let w = sg_weights
            .get(lvl_idx)
            .and_then(|m| m.get(&sg_id).copied())
            .unwrap_or(1.0);
        if is_leaf {
            nodes.push(GlmmNode {
                lvl_idx,
                q: lvl_dims[lvl_idx],
                sg_global_id: sg_id,
                w,
                children: Vec::new(),
                obs: list,
            });
        } else {
            let children =
                build_nested_tree(lvl_idx + 1, &list, obs_lvl_sg_ids, lvl_dims, sg_weights);
            nodes.push(GlmmNode {
                lvl_idx,
                q: lvl_dims[lvl_idx],
                sg_global_id: sg_id,
                w,
                children,
                obs: Vec::new(),
            });
        }
    }
    nodes
}

// ---------------------------------------------------------------------------
// Main `meglm` / `melogit` / `meprobit` / `mecloglog` / `meologit` / `meoprobit`
//      / `mepoisson` / `menbreg` fit entrypoint
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
pub fn fit_glmm_model(
    dataset: &Dataset,
    parsed: &ParsedMeCommand,
    sample_mask: &[bool],
    matrices: &HashMap<String, crate::matrix::StataMatrix>,
    constraints: &HashMap<usize, String>,
    cmdline: &str,
    fe_weights_opt: Option<&[Option<f64>]>,
    re_weights_by_eq: &[Option<Vec<Option<f64>>>],
    svy_info: Option<&SvyGlmmInfo>,
) -> Result<MeFittedModel, String> {
    let is_svy = svy_info.is_some();
    let family = parsed.family;
    let link = parsed.link;
    let fe_tokens: Vec<String> = parsed.fe_varlist.split_whitespace().map(|s| s.to_string()).collect();
    let surv_dist = parsed.surv_dist;
    let surv_aft = parsed.surv_aft
        || matches!(
            surv_dist,
            Some(MeSurvDist::Lognormal | MeSurvDist::Loglogistic | MeSurvDist::Gamma)
        );
    let (depvar_name, depvar_col, depvar2_col, t_col, t0_col, d_col, st_col, fe_rhs_tokens): (
        String,
        usize,
        Option<usize>,
        Option<usize>,
        Option<usize>,
        Option<usize>,
        Option<usize>,
        &[String],
    ) = match family {
        MeFamily::Intreg => {
            if fe_tokens.len() < 2 {
                return Err(rc_err(100, "meintreg requires depvar1 depvar2"));
            }
            let c1 = dataset.column_index(&fe_tokens[0])?;
            let c2 = dataset.column_index(&fe_tokens[1])?;
            (fe_tokens[0].clone(), c1, Some(c2), None, None, None, None, &fe_tokens[2..])
        }
        MeFamily::Survival => {
            let tc = dataset
                .column_index("_t")
                .map_err(|_| rc_err(119, "data not st; use stset"))?;
            let dc = dataset
                .column_index("_d")
                .map_err(|_| rc_err(119, "data not st; use stset"))?;
            let t0c = dataset.column_index("_t0").ok();
            let stc = dataset.column_index("_st").ok();
            ("_t".to_string(), tc, None, Some(tc), t0c, Some(dc), stc, &fe_tokens[..])
        }
        _ => {
            if fe_tokens.is_empty() {
                return Err(rc_err(100, "varlist required"));
            }
            let c1 = dataset.column_index(&fe_tokens[0])?;
            (fe_tokens[0].clone(), c1, None, None, None, None, None, &fe_tokens[1..])
        }
    };
    let depvar_names_vec = if let Some(c2) = depvar2_col {
        vec![depvar_name.clone(), dataset.variables[c2].name.clone()]
    } else {
        vec![depvar_name.clone()]
    };
    let depvar_cols_vec = if let Some(c2) = depvar2_col {
        vec![depvar_col, c2]
    } else {
        vec![depvar_col]
    };

    let (offset_col, offset_is_log) = if let Some(ref ev) = parsed.exposure_var {
        (Some(dataset.column_index(ev)?), true)
    } else if let Some(ref ov) = parsed.offset_var {
        (Some(dataset.column_index(ov)?), false)
    } else {
        (None, false)
    };
    let (binomial_col, binomial_const) = if let Some(ref bs) = parsed.binomial {
        if let Ok(n) = bs.trim().parse::<f64>() {
            (None, Some(n))
        } else {
            (Some(dataset.column_index(bs)?), None)
        }
    } else {
        (None, None)
    };

    // Resolve `metobit` censoring limits
    let (ll_const_raw, ll_col, ll_is_min) = if family == MeFamily::Tobit {
        match parsed.ll_opt.as_deref() {
            None => (None, None, false),
            Some("") => (None, None, true),
            Some(s) => {
                if let Ok(v) = s.trim().parse::<f64>() {
                    (Some(v), None, false)
                } else {
                    (None, Some(dataset.column_index(s.trim())?), false)
                }
            }
        }
    } else {
        (None, None, false)
    };
    let (ul_const_raw, ul_col, ul_is_max) = if family == MeFamily::Tobit {
        match parsed.ul_opt.as_deref() {
            None => (None, None, false),
            Some("") => (None, None, true),
            Some(s) => {
                if let Ok(v) = s.trim().parse::<f64>() {
                    (Some(v), None, false)
                } else {
                    (None, Some(dataset.column_index(s.trim())?), false)
                }
            }
        }
    } else {
        (None, None, false)
    };

    let mut req_cols = Vec::new();
    if family != MeFamily::Intreg && family != MeFamily::Survival {
        req_cols.push(depvar_col);
    }
    if let Some(oc) = offset_col {
        req_cols.push(oc);
    }
    if let Some(bc) = binomial_col {
        req_cols.push(bc);
    }
    for sp in &parsed.re_levels {
        if !sp.is_all {
            req_cols.push(dataset.column_index(&sp.level_var)?);
        }
        if let Some(ref rv) = sp.r_var {
            req_cols.push(dataset.column_index(rv)?);
        }
    }
    if let Some(ref cv) = parsed.clustvar {
        req_cols.push(dataset.column_index(cv)?);
    }
    if let Some(svy) = svy_info {
        if let Some(pc) = svy.psu_col {
            req_cols.push(pc);
        }
        if let Some(sc) = svy.strata_col {
            req_cols.push(sc);
        }
    }

    let fe_is_fw = matches!(parsed.fe_weight.as_ref().map(|(wt, _)| wt.as_str()), Some("fweight"));
    let any_re_fw = parsed.re_levels.iter().any(|sp| sp.fweight.is_some());
    let is_fweight = fe_is_fw || any_re_fw;
    let validate_weight = |v: f64, is_fw: bool| -> Result<bool, String> {
        if v < 0.0 {
            return Err(rc_err(402, "negative weights encountered"));
        }
        if v == 0.0 {
            return Ok(false);
        }
        if is_fw && (v - v.round()).abs() > 1e-6 {
            return Err(rc_err(401, "may not use noninteger frequency weights"));
        }
        Ok(true)
    };

    let mut prelim_rows: Vec<usize> = Vec::new();
    for r in 0..dataset.row_count() {
        if !sample_mask.get(r).copied().unwrap_or(false) {
            continue;
        }
        if !req_cols
            .iter()
            .all(|&c| !matches!(dataset.rows[r][c], Cell::Missing | Cell::ExtendedMissing(_)))
        {
            continue;
        }
        match family {
            MeFamily::Intreg => {
                let y1 = dataset.rows[r][depvar_col].as_number();
                let y2 = depvar2_col.and_then(|c| dataset.rows[r][c].as_number());
                if y1.is_none() && y2.is_none() {
                    continue;
                }
                if let (Some(a), Some(b)) = (y1, y2) {
                    if a > b {
                        return Err(rc_err(
                            459,
                            "invalid interval observation: lower bound greater than upper bound",
                        ));
                    }
                }
            }
            MeFamily::Survival => {
                if let Some(sc) = st_col {
                    if dataset.rows[r][sc].as_number().unwrap_or(0.0) != 1.0 {
                        continue;
                    }
                }
                let Some(t1) = dataset.rows[r][depvar_col].as_number() else {
                    continue;
                };
                let t0 = t0_col
                    .and_then(|c| dataset.rows[r][c].as_number())
                    .unwrap_or(0.0);
                if !t1.is_finite() || t1 <= 0.0 || t1 <= t0 {
                    continue;
                }
                if d_col.and_then(|c| dataset.rows[r][c].as_number()).is_none() {
                    continue;
                }
            }
            _ => {
                if dataset.rows[r][depvar_col].as_number().is_none() {
                    continue;
                }
            }
        }
        if let Some(ws) = fe_weights_opt {
            let Some(wv) = ws.get(r).and_then(|v| *v) else {
                continue;
            };
            if !validate_weight(wv, fe_is_fw)? {
                continue;
            }
        }
        let mut re_w_ok = true;
        for (eq_idx, ws_opt) in re_weights_by_eq.iter().enumerate() {
            if let Some(ref ws) = ws_opt {
                let Some(wv) = ws.get(r).and_then(|v| *v) else {
                    re_w_ok = false;
                    break;
                };
                let eq_is_fw = parsed
                    .re_levels
                    .get(eq_idx)
                    .is_some_and(|sp| sp.fweight.is_some());
                if !validate_weight(wv, eq_is_fw)? {
                    re_w_ok = false;
                    break;
                }
            }
        }
        if !re_w_ok {
            continue;
        }
        prelim_rows.push(r);
    }
    if prelim_rows.is_empty() {
        return Err(rc_err(2000, "no observations"));
    }

    // Ordinal models have no intercept
    let has_intercept = !parsed.fe_noconstant && family != MeFamily::Ordinal;
    let (x_term_names, x_terms) =
        expand_rhs_design_with_cons(dataset, fe_rhs_tokens, &prelim_rows, has_intercept)?;

    // Detect when multiple RE equations share the same `level_var` (block-diagonal specs):
    // drop implicit `_cons` from non-empty equations if an intercept-only equation shares
    // the level (regardless of order), or if an earlier non-empty equation already keeps `_cons`.
    let re_drop_implicit_cons: Vec<bool> = (0..parsed.re_levels.len())
        .map(|idx| {
            let sp = &parsed.re_levels[idx];
            if sp.r_var.is_some() || sp.re_vars.is_empty() || sp.noconstant {
                return false;
            }
            let has_int_only_same_lvl = parsed.re_levels.iter().enumerate().any(|(j, other)| {
                j != idx
                    && other.r_var.is_none()
                    && other.re_vars.is_empty()
                    && !other.noconstant
                    && other.level_var.eq_ignore_ascii_case(&sp.level_var)
            });
            if has_int_only_same_lvl {
                return true;
            }
            parsed.re_levels[..idx].iter().any(|prev| {
                prev.r_var.is_none()
                    && !prev.re_vars.is_empty()
                    && !prev.noconstant
                    && prev.level_var.eq_ignore_ascii_case(&sp.level_var)
            })
        })
        .collect();

    let mut re_term_names: Vec<Vec<String>> = Vec::new();
    let mut re_terms: Vec<Vec<DesignTerm>> = Vec::new();
    for (idx, sp) in parsed.re_levels.iter().enumerate() {
        if let Some(ref rvar) = sp.r_var {
            re_term_names.push(vec![format!("R.{rvar}")]);
            re_terms.push(Vec::new());
        } else {
            let add_cons = !sp.noconstant && !re_drop_implicit_cons[idx];
            let (mut tnames, tlist) =
                expand_rhs_design_with_cons(dataset, &sp.re_vars, &prelim_rows, !sp.noconstant)?;
            if add_cons {
                tnames.push("_cons".to_string());
            }
            if tnames.is_empty() {
                return Err(rc_err(
                    198,
                    "random-effects equation has no variables and noconstant was specified",
                ));
            }
            re_term_names.push(tnames);
            re_terms.push(tlist);
        }
    }

    let full_svy_rows: Vec<usize> = prelim_rows
        .into_iter()
        .filter(|&r| {
            let row = &dataset.rows[r];
            x_terms.iter().all(|t| t.eval(row).is_some())
                && re_terms.iter().all(|tl| tl.iter().all(|t| t.eval(row).is_some()))
        })
        .collect();
    let sample_rows: Vec<usize> = if let Some(sm) = svy_info.and_then(|s| s.subpop_mask.as_deref()) {
        let sr: Vec<usize> = full_svy_rows
            .iter()
            .copied()
            .filter(|&r| sm.get(r).copied().unwrap_or(false))
            .collect();
        if sr.is_empty() {
            return Err(rc_err(2000, "no observations in subpopulation"));
        }
        sr
    } else {
        full_svy_rows.clone()
    };
    let n_obs = sample_rows.len();
    if n_obs == 0 {
        return Err(rc_err(2000, "no observations"));
    }
    let ll_const = if ll_is_min {
        sample_rows
            .iter()
            .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
            .reduce(f64::min)
    } else {
        ll_const_raw
    };
    let ul_const = if ul_is_max {
        sample_rows
            .iter()
            .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
            .reduce(f64::max)
    } else {
        ul_const_raw
    };
    if family == MeFamily::Tobit {
        for &r in &sample_rows {
            let lo = ll_col.and_then(|c| dataset.rows[r][c].as_number()).or(ll_const);
            let hi = ul_col.and_then(|c| dataset.rows[r][c].as_number()).or(ul_const);
            if let (Some(l), Some(u)) = (lo, hi) {
                if l > u {
                    return Err(rc_err(198, "lower limit greater than upper limit"));
                }
            }
        }
    }
    let mut final_mask = vec![false; dataset.row_count()];
    for &r in &sample_rows {
        final_mask[r] = true;
    }

    // Ordinal categories
    let mut categories = Vec::new();
    if family == MeFamily::Ordinal {
        for &r in &sample_rows {
            if let Some(v) = dataset.rows[r][depvar_col].as_number() {
                if !categories.iter().any(|&x: &f64| (x - v).abs() < 1e-12) {
                    categories.push(v);
                }
            }
        }
        categories.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        if categories.len() < 2 {
            return Err(rc_err(148, "outcome does not vary"));
        }
    }
    let n_cuts = if family == MeFamily::Ordinal {
        categories.len().saturating_sub(1)
    } else {
        0
    };

    // Build FE matrix + drop empty/collinear
    let p_raw = x_term_names.len() + if has_intercept { 1 } else { 0 };
    let mut fe_names = x_term_names.clone();
    if has_intercept {
        fe_names.push("_cons".to_string());
    }
    let mut x_raw = vec![vec![0.0; p_raw]; n_obs];
    for (i, &r) in sample_rows.iter().enumerate() {
        let row = &dataset.rows[r];
        for (j, t) in x_terms.iter().enumerate() {
            x_raw[i][j] = t.eval(row).unwrap_or(0.0);
        }
        if has_intercept {
            x_raw[i][x_terms.len()] = 1.0;
        }
    }
    let mut x_omitted = vec![false; p_raw];
    let mut x_omitted_reasons: Vec<Option<String>> = vec![None; p_raw];
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut non_omitted_fe_idx = Vec::new();
    for j in 0..p_raw {
        let col: Vec<f64> = x_raw.iter().map(|r| r[j]).collect();
        let orig_norm: f64 = col.iter().map(|v| v * v).sum::<f64>().sqrt();
        if orig_norm < 1e-12 {
            x_omitted[j] = true;
            x_omitted_reasons[j] = Some("empty".to_string());
            continue;
        }
        let mut proj = col;
        for b in &basis {
            let d = dot(&proj, b);
            for (v, bv) in proj.iter_mut().zip(b.iter()) {
                *v -= d * bv;
            }
        }
        let rn: f64 = proj.iter().map(|v| v * v).sum::<f64>().sqrt();
        if rn < 1e-7 * orig_norm {
            x_omitted[j] = true;
            x_omitted_reasons[j] = Some("omitted".to_string());
        } else {
            for v in &mut proj {
                *v /= rn;
            }
            basis.push(proj);
            non_omitted_fe_idx.push(j);
        }
    }
    let p_fe = non_omitted_fe_idx.len();

    // Hierarchy & groups
    let mut ivars = Vec::new();
    let mut ivar_cols = Vec::new();
    for sp in &parsed.re_levels {
        if !ivars.iter().any(|x: &String| x.eq_ignore_ascii_case(&sp.level_var)) {
            ivars.push(sp.level_var.clone());
            ivar_cols.push(if sp.is_all {
                None
            } else {
                Some(dataset.column_index(&sp.level_var)?)
            });
        }
    }
    let mut groups = Vec::new();
    let mut row_group_ids = vec![vec![0; n_obs]; ivars.len()];
    let mut group_keys = vec![Vec::new(); ivars.len()];
    for lvl_idx in 0..ivars.len() {
        let mut map: BTreeMap<String, usize> = BTreeMap::new();
        let mut counts = Vec::new();
        for (i, &r) in sample_rows.iter().enumerate() {
            let key = if ivars[lvl_idx].eq_ignore_ascii_case("_all") {
                "_all".to_string()
            } else {
                let mut k = String::new();
                for prev in 0..=lvl_idx {
                    if prev > 0 { k.push('\x1f'); }
                    if let Some(c) = ivar_cols[prev] {
                        k.push_str(&cell_key(&dataset.rows[r][c]));
                    } else {
                        k.push_str("_all");
                    }
                }
                k
            };
            let gid = if let Some(&id) = map.get(&key) {
                counts[id] += 1;
                id
            } else {
                let id = counts.len();
                map.insert(key.clone(), id);
                group_keys[lvl_idx].push(key);
                counts.push(1);
                id
            };
            row_group_ids[lvl_idx][i] = gid;
        }
        let n_g = counts.len();
        groups.push(MeGroupSummary {
            name: ivars[lvl_idx].clone(),
            n_groups: n_g,
            min: counts.iter().copied().min().unwrap_or(0),
            avg: n_obs as f64 / n_g.max(1) as f64,
            max: counts.iter().copied().max().unwrap_or(0),
        });
    }

    let is_crossed = parsed.re_levels.iter().any(|sp| sp.r_var.is_some());
    let int_method = parsed.int_method.unwrap_or(if is_crossed {
        IntMethod::Laplace
    } else {
        IntMethod::Mvaghermite
    });
    let int_points = parsed.int_points.max(1);
    let (gh_nodes, gh_weights) = gauss_hermite_prob(int_points);

    // Weights & consistency validation
    let mut wtype_set: Option<&str> = None;
    if let Some((ref wt, _)) = parsed.fe_weight {
        wtype_set = Some(wt.as_str());
    }
    if is_svy {
        if let Some(wt) = wtype_set {
            if wt != "pweight" {
                return Err(rc_err(198, "may not mix different weight types across levels"));
            }
        }
        wtype_set = Some("pweight");
    }
    let mut any_re_w = false;
    for sp in &parsed.re_levels {
        let cnt = sp.fweight.is_some() as u8 + sp.pweight.is_some() as u8 + sp.iweight.is_some() as u8;
        if cnt > 1 {
            return Err(rc_err(198, "only one weight option allowed per random-effects level"));
        }
        let eq_wt = if sp.fweight.is_some() {
            Some("fweight")
        } else if sp.pweight.is_some() {
            Some("pweight")
        } else if sp.iweight.is_some() {
            Some("iweight")
        } else {
            None
        };
        if let Some(wt) = eq_wt {
            any_re_w = true;
            if let Some(prev) = wtype_set {
                if prev != wt {
                    return Err(rc_err(198, "may not mix different weight types across levels"));
                }
            } else {
                wtype_set = Some(wt);
            }
        }
    }
    if is_crossed && (fe_weights_opt.is_some() || any_re_w) {
        return Err(rc_err(198, "weights not allowed with crossed-effects models"));
    }
    if int_method.is_laplace() && any_re_w {
        return Err(rc_err(198, "higher-level weights not allowed with intmethod(laplace)"));
    }
    let (wtype, wexp) = match parsed.fe_weight {
        Some((ref wt, ref wv)) => (Some(wt.clone()), Some(format!("= {wv}"))),
        None => (None, None),
    };
    let is_pweight = is_svy
        || matches!(wtype.as_deref(), Some("pweight"))
        || parsed.re_levels.iter().any(|sp| sp.pweight.is_some());
    let has_weights = fe_weights_opt.is_some() || re_weights_by_eq.iter().any(|o| o.is_some());
    let mut higher_weights: Vec<(String, String)> = Vec::new();
    for sp in &parsed.re_levels {
        if let Some(ref w) = sp.pweight {
            higher_weights.push(("pweight".to_string(), w.clone()));
        } else if let Some(ref w) = sp.fweight {
            higher_weights.push(("fweight".to_string(), w.clone()));
        } else if let Some(ref w) = sp.iweight {
            higher_weights.push(("iweight".to_string(), w.clone()));
        }
    }

    let parse_fixed_glmm = |mname: &str, q: usize| -> Result<(usize, Option<Vec<Vec<f64>>>, Option<Vec<Vec<i32>>>, Vec<i32>), String> {
        let mat = matrices
            .get(mname)
            .or_else(|| matrices.get(&mname.to_ascii_lowercase()))
            .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
        if mat.rows != q || mat.cols != q {
            return Err(rc_err(503, format!("matrix {mname} must be {q}x{q}")));
        }
        let mut fm = vec![vec![0.0; q]; q];
        let mut pm = vec![vec![0i32; q]; q];
        let mut codes = Vec::new();
        let mut next_free = -1i32;
        for r in 0..q {
            for c in r..q {
                let vij = mat.get(r, c);
                let vji = mat.get(c, r);
                let val = if r == c {
                    vij
                } else if !vij.is_finite() || !vji.is_finite() {
                    if vij.is_finite() && vij != 0.0 {
                        vij
                    } else if vji.is_finite() && vji != 0.0 {
                        vji
                    } else {
                        f64::NAN
                    }
                } else if vji != 0.0 {
                    vji
                } else {
                    vij
                };
                if val.is_finite() {
                    fm[r][c] = val;
                    fm[c][r] = val;
                } else {
                    let code = next_free;
                    next_free -= 1;
                    pm[r][c] = code;
                    pm[c][r] = code;
                    codes.push(code);
                }
            }
        }
        if codes.is_empty() {
            let mut sym = fm.clone();
            symmetrize(&mut sym);
            let (evals, _) = jacobi_eigen_symmetric(&sym);
            if evals.iter().any(|&e| e < -1e-10) {
                return Err(rc_err(506, format!("matrix {mname} is not positive semidefinite")));
            }
            Ok((0, Some(fm), None, Vec::new()))
        } else {
            Ok((codes.len(), Some(fm), Some(pm), codes))
        }
    };
    let n_eq = parsed.re_levels.len();
    let mut obs_eq_sg_ids: Vec<Vec<usize>> = vec![vec![0; n_obs]; n_eq];
    let mut total_sg_per_eq: Vec<usize> = vec![0; n_eq];
    let mut sg_weights: Vec<HashMap<usize, f64>> = vec![HashMap::new(); ivars.len()];
    let mut re_layouts: Vec<GlmmReLayout> = Vec::with_capacity(n_eq);
    let mut crossed_total_q = 0usize;
    let mut re_off = 0usize;

    let surv_code: usize = if family == MeFamily::Survival {
        match (surv_dist.unwrap_or(MeSurvDist::Weibull), surv_aft) {
            (MeSurvDist::Exponential, false) => 1,
            (MeSurvDist::Exponential, true) => 2,
            (MeSurvDist::Weibull, false) => 3,
            (MeSurvDist::Weibull, true) => 4,
            (MeSurvDist::Lognormal, _) => 5,
            (MeSurvDist::Loglogistic, _) => 6,
            (MeSurvDist::Gamma, _) => 7,
        }
    } else {
        0
    };
    let mut obs: Vec<GlmmObs> = Vec::with_capacity(n_obs);
    for (i, &r) in sample_rows.iter().enumerate() {
        let row = &dataset.rows[r];
        let (y, y2, censor_kind, t0, t1, ln_t1, fail) = match family {
            MeFamily::Tobit => {
                let yv = row[depvar_col].as_number().unwrap();
                let lo = ll_col.and_then(|c| row[c].as_number()).or(ll_const);
                let hi = ul_col.and_then(|c| row[c].as_number()).or(ul_const);
                if let Some(l) = lo {
                    if yv <= l {
                        (l, l, 1, 0.0, 0.0, 0.0, false)
                    } else if let Some(u) = hi {
                        if yv >= u {
                            (u, u, 2, 0.0, 0.0, 0.0, false)
                        } else {
                            (yv, yv, 0, 0.0, 0.0, 0.0, false)
                        }
                    } else {
                        (yv, yv, 0, 0.0, 0.0, 0.0, false)
                    }
                } else if let Some(u) = hi {
                    if yv >= u {
                        (u, u, 2, 0.0, 0.0, 0.0, false)
                    } else {
                        (yv, yv, 0, 0.0, 0.0, 0.0, false)
                    }
                } else {
                    (yv, yv, 0, 0.0, 0.0, 0.0, false)
                }
            }
            MeFamily::Intreg => {
                let a = row[depvar_col].as_number();
                let b = depvar2_col.and_then(|c| row[c].as_number());
                match (a, b) {
                    (None, Some(bv)) => (bv, bv, 1, 0.0, 0.0, 0.0, false),
                    (Some(av), None) => (av, av, 2, 0.0, 0.0, 0.0, false),
                    (Some(av), Some(bv)) => {
                        if (av - bv).abs() < 1e-12 {
                            (av, bv, 0, 0.0, 0.0, 0.0, false)
                        } else {
                            (av, bv, 3, 0.0, 0.0, 0.0, false)
                        }
                    }
                    (None, None) => (0.0, 0.0, 0, 0.0, 0.0, 0.0, false),
                }
            }
            MeFamily::Survival => {
                let tv1 = row[depvar_col].as_number().unwrap();
                let tv0 = t0_col.and_then(|c| row[c].as_number()).unwrap_or(0.0).max(0.0);
                let dv = d_col.and_then(|c| row[c].as_number()).unwrap_or(0.0) != 0.0;
                (tv1, tv1, 0, tv0, tv1, tv1.ln(), dv)
            }
            _ => {
                let yv = row[depvar_col].as_number().unwrap();
                let y_norm = match family {
                    MeFamily::Bernoulli => {
                        if !yv.is_finite() {
                            return Err(rc_err(459, "invalid response value"));
                        }
                        if yv != 0.0 { 1.0 } else { 0.0 }
                    }
                    MeFamily::Poisson | MeFamily::NbinomialMean | MeFamily::NbinomialConstant => {
                        if !yv.is_finite() || yv < 0.0 {
                            return Err(rc_err(459, "negative responses not allowed"));
                        }
                        yv
                    }
                    MeFamily::Gamma => {
                        if !yv.is_finite() || yv <= 0.0 {
                            return Err(rc_err(459, "nonpositive responses not allowed for gamma family"));
                        }
                        yv
                    }
                    _ => yv,
                };
                (y_norm, y_norm, 0, 0.0, 0.0, 0.0, false)
            }
        };
        let cat_idx = if family == MeFamily::Ordinal {
            categories.iter().position(|&c| (c - y).abs() < 1e-12).unwrap_or(0)
        } else if family == MeFamily::Survival {
            surv_code
        } else {
            0
        };
        let n_trials = if let Some(bc) = binomial_col {
            row[bc].as_number().unwrap_or(1.0)
        } else {
            binomial_const.unwrap_or(1.0)
        };
        if family == MeFamily::Binomial
            && (!n_trials.is_finite() || n_trials <= 0.0 || !y.is_finite() || y < 0.0 || y > n_trials)
        {
            return Err(rc_err(459, "binomial response or trial count out of range"));
        }
        let offset = if let Some(oc) = offset_col {
            let ov = row[oc].as_number().unwrap_or(0.0);
            if offset_is_log {
                if !ov.is_finite() || ov <= 0.0 {
                    return Err(rc_err(459, "exposure variable has nonpositive values"));
                }
                ov.ln()
            } else {
                ov
            }
        } else {
            0.0
        };
        let x: Vec<f64> = non_omitted_fe_idx.iter().map(|&j| x_raw[i][j]).collect();
        let w1 = fe_weights_opt
            .and_then(|ws| ws.get(r).and_then(|v| *v))
            .unwrap_or(1.0)
            .max(1e-12);
        let mut z_by_eq = Vec::with_capacity(n_eq);
        for (eq_idx, sp) in parsed.re_levels.iter().enumerate() {
            if sp.r_var.is_some() {
                z_by_eq.push(vec![1.0]);
            } else {
                let mut zv: Vec<f64> = re_terms[eq_idx]
                    .iter()
                    .map(|t| t.eval(row).unwrap_or(0.0))
                    .collect();
                if !sp.noconstant && !re_drop_implicit_cons[eq_idx] {
                    zv.push(1.0);
                }
                z_by_eq.push(zv);
            }
        }
        let log_const = match family {
            MeFamily::Binomial if n_trials > 1.0 => {
                ln_gamma(n_trials + 1.0) - ln_gamma(y + 1.0) - ln_gamma(n_trials - y + 1.0)
            }
            MeFamily::Poisson | MeFamily::NbinomialMean | MeFamily::NbinomialConstant => {
                -ln_gamma(y + 1.0)
            }
            MeFamily::Gamma => -y.max(1e-12).ln(),
            _ => 0.0,
        };
        obs.push(GlmmObs {
            row: r,
            y,
            y2,
            censor_kind,
            t0,
            t1,
            ln_t1,
            fail,
            cat_idx,
            n_trials,
            offset,
            log_const,
            x,
            w1,
            z_by_eq,
            z_by_lvl: Vec::new(),
            crossed_z: Vec::new(),
        });
    }

    // Assign subgroup IDs & level weights
    for (eq_idx, sp) in parsed.re_levels.iter().enumerate() {
        let lvl_idx = ivars
            .iter()
            .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
            .unwrap_or(0);
        if let Some(ref rvar) = sp.r_var {
            let rv_col = dataset.column_index(rvar)?;
            let mut r_cats: Vec<String> = Vec::new();
            for &r in &sample_rows {
                let rk = cell_key(&dataset.rows[r][rv_col]);
                if !r_cats.contains(&rk) {
                    r_cats.push(rk);
                }
            }
            r_cats.sort();
            let q_r = r_cats.len();
            if sp.cov_type == ReCovType::Exchangeable && q_r > 1 {
                let mut key_map: BTreeMap<String, usize> = BTreeMap::new();
                let mut ranges = Vec::new();
                let mut ckeys = Vec::new();
                for (i, &r) in sample_rows.iter().enumerate() {
                    let ck = group_keys[lvl_idx][row_group_ids[lvl_idx][i]].clone();
                    let sg_id = if let Some(&id) = key_map.get(&ck) {
                        id
                    } else {
                        let id = ranges.len();
                        key_map.insert(ck.clone(), id);
                        ckeys.push(ck);
                        ranges.push((crossed_total_q, q_r));
                        crossed_total_q += q_r;
                        id
                    };
                    obs_eq_sg_ids[eq_idx][i] = sg_id;
                    let rk = cell_key(&dataset.rows[r][rv_col]);
                    if let Some(rj) = r_cats.iter().position(|x| x == &rk) {
                        obs[i].crossed_z.push((ranges[sg_id].0 + rj, 1.0));
                    }
                }
                total_sg_per_eq[eq_idx] = ranges.len();
                re_layouts.push(GlmmReLayout {
                    eq_idx,
                    q: q_r,
                    cov_type: ReCovType::Exchangeable,
                    is_r_factor: true,
                    offset: re_off,
                    n_params: 2,
                    fixed_cov: None,
                    pattern_mat: None,
                    pattern_map: Vec::new(),
                    crossed_ranges: ranges,
                    crossed_keys: ckeys,
                    crossed_r_keys: r_cats,
                });
                re_off += 2;
            } else {
                let mut key_map: BTreeMap<String, usize> = BTreeMap::new();
                let mut ranges = Vec::new();
                let mut ckeys = Vec::new();
                for (i, &r) in sample_rows.iter().enumerate() {
                    let k = cell_key(&dataset.rows[r][rv_col]);
                    let sg_id = if let Some(&id) = key_map.get(&k) {
                        id
                    } else {
                        let id = ranges.len();
                        key_map.insert(k.clone(), id);
                        ckeys.push(k);
                        ranges.push((crossed_total_q, 1));
                        crossed_total_q += 1;
                        id
                    };
                    obs_eq_sg_ids[eq_idx][i] = sg_id;
                    let gcol = ranges[sg_id].0;
                    obs[i].crossed_z.push((gcol, 1.0));
                }
                total_sg_per_eq[eq_idx] = ranges.len();
                re_layouts.push(GlmmReLayout {
                    eq_idx,
                    q: 1,
                    cov_type: ReCovType::Identity,
                    is_r_factor: true,
                    offset: re_off,
                    n_params: 1,
                    fixed_cov: None,
                    pattern_mat: None,
                    pattern_map: Vec::new(),
                    crossed_ranges: ranges,
                    crossed_keys: ckeys,
                    crossed_r_keys: Vec::new(),
                });
                re_off += 1;
            }
        } else if is_crossed {
            let q = re_term_names[eq_idx].len();
            let mut key_map: BTreeMap<String, usize> = BTreeMap::new();
            let mut ranges = Vec::new();
            let mut ckeys = Vec::new();
            for (i, _) in sample_rows.iter().enumerate() {
                let k = group_keys[lvl_idx][row_group_ids[lvl_idx][i]].clone();
                let sg_id = if let Some(&id) = key_map.get(&k) {
                    id
                } else {
                    let id = ranges.len();
                    key_map.insert(k.clone(), id);
                    ckeys.push(k);
                    ranges.push((crossed_total_q, q));
                    crossed_total_q += q;
                    id
                };
                obs_eq_sg_ids[eq_idx][i] = sg_id;
                let start = ranges[sg_id].0;
                for j in 0..q {
                    let v = obs[i].z_by_eq[eq_idx][j];
                    if v != 0.0 {
                        obs[i].crossed_z.push((start + j, v));
                    }
                }
            }
            total_sg_per_eq[eq_idx] = ranges.len();
            let eff_cov = if sp.cov_type == ReCovType::Exchangeable && q <= 1 {
                ReCovType::Independent
            } else {
                sp.cov_type.clone()
            };
            let (n_p, fixed_cov, pattern_mat, pattern_map) = match &eff_cov {
                ReCovType::Identity => (1, None, None, Vec::new()),
                ReCovType::Independent => (q, None, None, Vec::new()),
                ReCovType::Exchangeable => (2, None, None, Vec::new()),
                ReCovType::Unstructured => (q * (q + 1) / 2, None, None, Vec::new()),
                ReCovType::Fixed(mname) => parse_fixed_glmm(mname, q)?,
                ReCovType::Pattern(_) => {
                    return Err(rc_err(198, "covariance(pattern()) not supported for this command"));
                }
            };
            re_layouts.push(GlmmReLayout {
                eq_idx,
                q,
                cov_type: eff_cov,
                is_r_factor: false,
                offset: re_off,
                n_params: n_p,
                fixed_cov,
                pattern_mat,
                pattern_map,
                crossed_ranges: ranges,
                crossed_keys: ckeys,
                crossed_r_keys: Vec::new(),
            });
            re_off += n_p;
        } else {
            let q = re_term_names[eq_idx].len();
            let mut max_id = 0usize;
            for i in 0..n_obs {
                let gid = row_group_ids[lvl_idx][i];
                obs_eq_sg_ids[eq_idx][i] = gid;
                if gid + 1 > max_id {
                    max_id = gid + 1;
                }
                if let Some(ws) = re_weights_by_eq.get(eq_idx).and_then(|o| o.as_ref()) {
                    let w2 = ws
                        .get(sample_rows[i])
                        .and_then(|v| *v)
                        .unwrap_or(1.0)
                        .max(1e-12);
                    sg_weights[lvl_idx].entry(gid).or_insert(w2);
                }
            }
            total_sg_per_eq[eq_idx] = max_id;
            let eff_cov = if sp.cov_type == ReCovType::Exchangeable && q <= 1 {
                ReCovType::Independent
            } else {
                sp.cov_type.clone()
            };
            let (n_p, fixed_cov, pattern_mat, pattern_map) = match &eff_cov {
                ReCovType::Identity => (1, None, None, Vec::new()),
                ReCovType::Independent => (q, None, None, Vec::new()),
                ReCovType::Exchangeable => (2, None, None, Vec::new()),
                ReCovType::Unstructured => (q * (q + 1) / 2, None, None, Vec::new()),
                ReCovType::Fixed(mname) => parse_fixed_glmm(mname, q)?,
                ReCovType::Pattern(_) => {
                    return Err(rc_err(198, "covariance(pattern()) not supported for this command"));
                }
            };
            re_layouts.push(GlmmReLayout {
                eq_idx,
                q,
                cov_type: eff_cov,
                is_r_factor: false,
                offset: re_off,
                n_params: n_p,
                fixed_cov,
                pattern_mat,
                pattern_map,
                crossed_ranges: Vec::new(),
                crossed_keys: Vec::new(),
                crossed_r_keys: Vec::new(),
            });
            re_off += n_p;
        }
    }

    // Group RE equations by unique hierarchy level for block-diagonal same-level REs.
    let mut lvl_eqs: Vec<Vec<usize>> = vec![Vec::new(); ivars.len()];
    for (eq_idx, sp) in parsed.re_levels.iter().enumerate() {
        let lvl_idx = ivars
            .iter()
            .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
            .unwrap_or(0);
        lvl_eqs[lvl_idx].push(eq_idx);
    }
    let lvl_dims: Vec<usize> = lvl_eqs
        .iter()
        .map(|eqs| eqs.iter().map(|&e| re_layouts[e].q).sum())
        .collect();
    for i in 0..n_obs {
        let mut z_lvl = Vec::with_capacity(ivars.len());
        for eqs in &lvl_eqs {
            let mut v = Vec::new();
            for &e in eqs {
                v.extend_from_slice(&obs[i].z_by_eq[e]);
            }
            z_lvl.push(v);
        }
        obs[i].z_by_lvl = z_lvl;
    }

    // Apply `pwscale` if 2-level pweight requested (note: pisa2000 Ex 5 passes already-scaled pst1s1;
    // only rescale if explicit pwscale() was passed!)
    if let Some(pws) = parsed.pwscale {
        if is_crossed
            || ivars.len() != 1
            || !is_pweight
            || fe_weights_opt.is_none()
            || sg_weights.first().is_none_or(|m| m.is_empty())
        {
            return Err(rc_err(
                198,
                "pwscale() is only allowed for two-level models with pweights",
            ));
        }
        let mut by_g: HashMap<usize, Vec<usize>> = HashMap::new();
            for i in 0..n_obs {
                by_g.entry(obs_eq_sg_ids[0][i]).or_default().push(i);
            }
            for (gid, idxs) in by_g {
                let nj = idxs.len() as f64;
                let s1: f64 = idxs.iter().map(|&i| obs[i].w1).sum();
                let s2: f64 = idxs.iter().map(|&i| obs[i].w1 * obs[i].w1).sum();
                match pws {
                    PwScale::Size => {
                        let sc = nj / s1.max(1e-15);
                        for i in idxs { obs[i].w1 *= sc; }
                    }
                    PwScale::Effective => {
                        let sc = s1 / s2.max(1e-15);
                        for i in idxs { obs[i].w1 *= sc; }
                    }
                    PwScale::Gk => {
                        let w2 = sg_weights[0].get(&gid).copied().unwrap_or(1.0);
                        let m = (s1 / nj) * w2;
                        sg_weights[0].insert(gid, m);
                        for i in idxs { obs[i].w1 = 1.0; }
                    }
                }
            }
    }

    let mut n_unc = 0usize;
    let mut n_lc = 0usize;
    let mut n_rc = 0usize;
    let mut n_int = 0usize;
    let n_obs_eff: f64 = if has_weights && !is_crossed {
        obs.iter()
            .enumerate()
            .map(|(i, o)| {
                let mut w_hi = 1.0;
                for li in 0..ivars.len() {
                    w_hi *= sg_weights[li]
                        .get(&row_group_ids[li][i])
                        .copied()
                        .unwrap_or(1.0);
                }
                let w_tot = w_hi * o.w1;
                let w_cnt = if is_fweight { w_tot.round() as usize } else { 1 };
                match o.censor_kind {
                    1 => n_lc += w_cnt,
                    2 => n_rc += w_cnt,
                    3 => n_int += w_cnt,
                    _ => n_unc += w_cnt,
                }
                w_tot
            })
            .sum()
    } else if has_weights {
        obs.iter()
            .map(|o| {
                let w_cnt = if is_fweight { o.w1.round() as usize } else { 1 };
                match o.censor_kind {
                    1 => n_lc += w_cnt,
                    2 => n_rc += w_cnt,
                    3 => n_int += w_cnt,
                    _ => n_unc += w_cnt,
                }
                o.w1
            })
            .sum()
    } else {
        for o in &obs {
            match o.censor_kind {
                1 => n_lc += 1,
                2 => n_rc += 1,
                3 => n_int += 1,
                _ => n_unc += 1,
            }
        }
        n_obs as f64
    };

    let all_idx: Vec<usize> = (0..n_obs).collect();
    let top_nodes = if is_crossed || n_eq == 0 {
        Vec::new()
    } else {
        build_nested_tree(0, &all_idx, &row_group_ids, &lvl_dims, &sg_weights)
    };

    let n_aux = match family {
        MeFamily::Ordinal => n_cuts,
        MeFamily::NbinomialMean
        | MeFamily::NbinomialConstant
        | MeFamily::Gaussian
        | MeFamily::Gamma
        | MeFamily::Tobit
        | MeFamily::Intreg => 1,
        MeFamily::Survival => {
            if matches!(surv_dist, Some(MeSurvDist::Exponential)) {
                0
            } else {
                1
            }
        }
        _ => 0,
    };

    let lvl_grids = if is_crossed || n_eq == 0 || int_method.is_laplace() {
        Vec::new()
    } else {
        build_lvl_flat_grids(&re_layouts, &lvl_eqs, &gh_nodes, &gh_weights)?
    };
    let mut cache = GlmmCache {
        family,
        link,
        obs,
        top_nodes,
        re_layouts,
        lvl_eqs,
        p_fe,
        n_aux,
        n_cuts,
        categories: categories.clone(),
        non_omitted_fe_idx: non_omitted_fe_idx.clone(),
        int_method,
        int_points,
        is_crossed,
        crossed_total_q,
        total_sg_per_eq,
        opt_params: Vec::new(),
        n_obs_eff,
        gh_nodes,
        gh_weights,
        lvl_grids,
        has_weights,
        is_pweight,
        top_level_var: ivars.first().cloned().unwrap_or_else(|| "_all".to_string()),
        depvar_col,
        offset_col,
        offset_is_log,
        binomial_col,
        binomial_const,
        crossed_modes: Vec::new(),
        crossed_ses: Vec::new(),
        surv_dist,
        surv_aft,
        t_col,
        t0_col,
        d_col,
    };

    // Fit non-mixed baseline GLM for smart init & LR test footer
    let mut base_init = vec![0.0; p_fe + n_aux];
    if family == MeFamily::Ordinal {
        for c in 0..n_cuts {
            let cum_p = (0..n_obs)
                .filter(|&i| cache.obs[i].cat_idx <= c)
                .count() as f64
                / n_obs.max(1) as f64;
            let qv = match link {
                MeLink::Probit => normal_inv_cdf(cum_p.clamp(1e-4, 1.0 - 1e-4)),
                MeLink::Cloglog => (-(-(cum_p.clamp(1e-4, 1.0 - 1e-4))).ln_1p()).ln(),
                _ => logit_clamped(cum_p),
            };
            if c == 0 {
                base_init[p_fe] = qv;
            } else {
                let prev = unpack_cuts(&base_init[p_fe..p_fe + c])[c - 1];
                base_init[p_fe + c] = (qv - prev).max(0.05).ln();
            }
        }
    } else if matches!(family, MeFamily::Gaussian | MeFamily::Tobit | MeFamily::Intreg) {
        let ys: Vec<f64> = cache
            .obs
            .iter()
            .map(|o| if o.censor_kind == 3 { 0.5 * (o.y + o.y2) } else { o.y })
            .collect();
        let mean_y: f64 = ys.iter().sum::<f64>() / n_obs.max(1) as f64;
        let var_y: f64 = ys.iter().map(|&v| (v - mean_y).powi(2)).sum::<f64>() / n_obs.max(1) as f64;
        if has_intercept {
            base_init[p_fe - 1] = mean_y;
        }
        base_init[p_fe] = var_y.max(1e-4).sqrt().ln();
    } else if family == MeFamily::Survival {
        let n_fail: f64 = cache.obs.iter().filter(|o| o.fail).count() as f64;
        let tot_t: f64 = cache.obs.iter().map(|o| (o.t1 - o.t0).max(1e-6)).sum();
        let rate = (n_fail.max(1.0) / tot_t.max(1e-6)).max(1e-6);
        if has_intercept {
            base_init[p_fe - 1] = if surv_aft { -rate.ln() } else { rate.ln() };
        }
        if n_aux == 1 {
            base_init[p_fe] = 0.0;
        }
    } else if matches!(family, MeFamily::Poisson | MeFamily::NbinomialMean | MeFamily::NbinomialConstant) {
        let mean_y: f64 = cache.obs.iter().map(|o| o.y).sum::<f64>() / n_obs.max(1) as f64;
        if has_intercept {
            base_init[p_fe - 1] = mean_y.max(0.05).ln();
        }
        if n_aux == 1 {
            base_init[p_fe] = -1.0;
        }
    } else if family == MeFamily::Gamma {
        let mean_y: f64 = cache.obs.iter().map(|o| o.y).sum::<f64>() / n_obs.max(1) as f64;
        if has_intercept {
            base_init[p_fe - 1] = if link == MeLink::Log {
                mean_y.max(1e-6).ln()
            } else {
                mean_y.max(1e-6)
            };
        }
        if n_aux == 1 {
            base_init[p_fe] = 0.0;
        }
    } else if has_intercept && matches!(family, MeFamily::Bernoulli | MeFamily::Binomial) {
        let mean_p: f64 = cache.obs.iter().map(|o| o.y / o.n_trials.max(1.0)).sum::<f64>() / n_obs.max(1) as f64;
        base_init[p_fe - 1] = logit_clamped(mean_p);
    }

    let base_obj = |bp: &[f64]| -> Option<f64> {
        let beta = &bp[..p_fe];
        let aux_vals = unpack_aux(&cache, &bp[p_fe..]);
        let mut s = 0.0;
        for (i, o) in cache.obs.iter().enumerate() {
            let eta = o.offset + dot(&o.x, beta);
            let (ll, _, _) = obs_ll_d1_nd2(family, link, o, eta, &aux_vals);
            let w2 = if is_crossed || n_eq == 0 {
                1.0
            } else {
                let mut w_hi = 1.0;
                for li in 0..ivars.len() {
                    w_hi *= sg_weights[li]
                        .get(&row_group_ids[li][i])
                        .copied()
                        .unwrap_or(1.0);
                }
                w_hi
            };
            s += w2 * o.w1 * ll;
        }
        s.is_finite().then_some(s)
    };
    let (base_hat, ll_c_val, _) = bfgs_max(&base_init, 150, 1e-6, &base_obj);

    // Initialize full parameter vector `[beta, aux, re_opt]`
    let mut init_p = base_hat;
    for lay in &cache.re_layouts {
        match &lay.cov_type {
            ReCovType::Identity | ReCovType::Independent => {
                for _ in 0..lay.n_params { init_p.push(-0.7); }
            }
            ReCovType::Exchangeable => {
                init_p.push(-0.7);
                init_p.push(0.0);
            }
            ReCovType::Unstructured => {
                for _ in 0..lay.q { init_p.push(-0.7); }
                init_p.extend(std::iter::repeat_n(0.0, lay.q * (lay.q - 1) / 2));
            }
            _ => {
                init_p.extend(std::iter::repeat_n(0.0, lay.n_params));
            }
        }
    }

    // Parse `constraints(...)` fixing RE variance parameters (e.g. `_b[/var(std[trial])] = 1`)
    let mut fixed_opt_map: HashMap<usize, f64> = HashMap::new();
    if let Some(ref c_spec) = parsed.constraints {
        for tok in c_spec.split(|c: char| c.is_whitespace() || c == ',') {
            let t = tok.trim();
            if t.is_empty() {
                continue;
            }
            let cid = t
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid constraint '{t}'")))?;
            let Some(cstr) = constraints.get(&cid) else {
                return Err(rc_err(111, format!("constraint {cid} not found")));
            };
            let Some((lhs_raw, rhs_raw)) = cstr.split_once('=') else {
                return Err(rc_err(198, format!("constraint {cid} not supported")));
            };
            let lhs = lhs_raw.trim();
            let rhs = rhs_raw.trim();
            let val = rhs
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("constraint {cid} invalid rhs '{rhs}'")))?;
            if !val.is_finite() || val <= 0.0 {
                return Err(rc_err(198, format!("constraint {cid}: variance constraint must be positive")));
            }
            let Some(inner) = lhs
                .strip_prefix("_b[/var(")
                .and_then(|s| s.strip_suffix(")]"))
            else {
                return Err(rc_err(198, format!("constraint {cid} '{cstr}' not supported")));
            };
            let Some((term, lvl_rest)) = inner.split_once('[') else {
                return Err(rc_err(198, format!("constraint {cid} '{cstr}' not supported")));
            };
            let lvl_norm: String = lvl_rest
                .trim_end_matches(']')
                .split('>')
                .map(|s| s.trim())
                .collect::<Vec<_>>()
                .join(">");
            let term = term.trim();
            let mut matched = false;
            for lay in &cache.re_layouts {
                let sp = &parsed.re_levels[lay.eq_idx];
                let lvl_idx = ivars
                    .iter()
                    .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
                    .unwrap_or(0);
                let nested_path = ivars[..=lvl_idx].join(">");
                if sp.level_var.eq_ignore_ascii_case(&lvl_norm)
                    || nested_path.eq_ignore_ascii_case(&lvl_norm)
                {
                    if let Some(pos) = re_term_names[lay.eq_idx]
                        .iter()
                        .position(|tn| tn.eq_ignore_ascii_case(term))
                    {
                        let lns_val = 0.5 * val.ln();
                        let opt_idx = match &lay.cov_type {
                            ReCovType::Identity => Some(p_fe + n_aux + lay.offset),
                            ReCovType::Independent if pos < lay.n_params => {
                                Some(p_fe + n_aux + lay.offset + pos)
                            }
                            _ => None,
                        };
                        if let Some(oi) = opt_idx {
                            fixed_opt_map.insert(oi, lns_val);
                            matched = true;
                        }
                    }
                }
            }
            if !matched {
                return Err(rc_err(111, format!("constraint {cid}: parameter not found or cannot be constrained")));
            }
        }
    }
    for (&oi, &val) in &fixed_opt_map {
        if oi < init_p.len() {
            init_p[oi] = val;
        }
    }
    let free_opt_idxs: Vec<usize> = (0..init_p.len())
        .filter(|i| !fixed_opt_map.contains_key(i))
        .collect();
    let expand_opt = |fp: &[f64]| -> Vec<f64> {
        let mut full = init_p.clone();
        for (&oi, &val) in free_opt_idxs.iter().zip(fp.iter()) {
            full[oi] = val;
        }
        full
    };

    // Optimize full GLMM marginal log-likelihood!
    let max_iter = parsed.iterate.unwrap_or(200);
    let opt_tol = parsed
        .nrtolerance
        .or(parsed.tolerance)
        .or(parsed.ltolerance)
        .unwrap_or(1e-7);
    let free_init: Vec<f64> = free_opt_idxs.iter().map(|&i| init_p[i]).collect();
    let use_frozen = !is_crossed
        && !cache.top_nodes.is_empty()
        && !cache.int_method.is_laplace()
        && cache.lvl_grids.iter().all(|g| g.n_pts > 1)
        && cache.top_nodes.iter().all(|n| n.children.is_empty());

    let (mut opt_p, mut ll, iters, frozen_final) = if max_iter == 0 {
        let l0 = eval_glmm_ll(&cache, &init_p).unwrap_or(-1e300);
        let fz = if use_frozen {
            freeze_leaf_nodes(&cache, &init_p, None)
        } else {
            None
        };
        (init_p.clone(), l0, 0usize, fz)
    } else {
        // Stage 1: Laplace warm-start for non-Laplace nested models (0 quadrature work).
        let mut free_start = free_init.clone();
        if !is_crossed && !cache.top_nodes.is_empty() && !cache.int_method.is_laplace() {
            let lap_init = eval_glmm_ll_laplace(&cache, &expand_opt(&free_init));
            let (free_lap, ll_lap, _) = bfgs_max(&free_init, max_iter.min(40), 1e-4, &|fp: &[f64]| {
                eval_glmm_ll_laplace(&cache, &expand_opt(fp))
            });
            if ll_lap.is_finite() && lap_init.is_none_or(|l0| ll_lap >= l0) {
                free_start = free_lap;
            }
        }

        // Stage 2: Outer-adapted 2-level quadrature with exact analytical gradients.
        if use_frozen {
            let mut cur_p = expand_opt(&free_start);
            let mut cur_ll = -1e300;
            let mut total_it = 0usize;
            let mut prev_mus: Option<Vec<Vec<f64>>> = None;
            let max_outer = if cache.int_method == IntMethod::Ghermite {
                1
            } else {
                15
            };
            let mut fz_last: Option<Vec<FrozenLeafNode>> = None;
            let mut fell_back = false;
            for outer in 0..max_outer {
                let Some(frozen) = freeze_leaf_nodes(&cache, &cur_p, prev_mus.as_deref()) else {
                    fell_back = outer == 0;
                    break;
                };
                prev_mus = Some(frozen.iter().map(|n| n.mu.clone()).collect());
                let free_cur: Vec<f64> = free_opt_idxs.iter().map(|&i| cur_p[i]).collect();
                let inner_max = if outer == 0 {
                    max_iter.min(60)
                } else {
                    max_iter.min(30)
                };
                let (free_new, ll_new, it) = bfgs_max_grad(
                    &free_cur,
                    inner_max,
                    opt_tol,
                    &|fp: &[f64]| {
                        let full = expand_opt(fp);
                        let (val, g_full) = eval_glmm_ll_and_grad_frozen(&cache, &full, &frozen)?;
                        let g_free: Vec<f64> = free_opt_idxs.iter().map(|&i| g_full[i]).collect();
                        Some((val, g_free))
                    },
                    &|fp: &[f64]| {
                        let full = expand_opt(fp);
                        eval_glmm_ll_frozen(&cache, &full, &frozen)
                    },
                );
                let p_new = expand_opt(&free_new);
                let max_d = cur_p
                    .iter()
                    .zip(p_new.iter())
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0_f64, f64::max);
                let ll_diff = (ll_new - cur_ll).abs();
                cur_p = p_new;
                cur_ll = ll_new;
                total_it += it;
                fz_last = Some(frozen);
                if max_outer == 1
                    || (outer >= 1 && max_d < opt_tol.max(1e-7))
                    || (outer >= 2 && max_d < 1e-6 && ll_diff < 1e-9)
                {
                    break;
                }
            }
            if fell_back {
                let (fh, l_out, it) = bfgs_max(&free_start, max_iter, opt_tol, &|fp: &[f64]| {
                    let full = expand_opt(fp);
                    eval_glmm_ll(&cache, &full)
                });
                (expand_opt(&fh), l_out, it, None)
            } else {
                let fz_fin = freeze_leaf_nodes(&cache, &cur_p, prev_mus.as_deref()).or(fz_last);
                if let Some(ref fz) = fz_fin {
                    if let Some(l) = eval_glmm_ll_frozen(&cache, &cur_p, fz) {
                        cur_ll = l;
                    }
                } else if let Some(l) = eval_glmm_ll(&cache, &cur_p) {
                    cur_ll = l;
                }
                (cur_p, cur_ll, total_it, fz_fin)
            }
        } else {
            let (free_hat, l_out, it) = bfgs_max(&free_start, max_iter, opt_tol, &|fp: &[f64]| {
                let full = expand_opt(fp);
                eval_glmm_ll(&cache, &full)
            });
            (expand_opt(&free_hat), l_out, it, None)
        }
    };
    let _ = &mut opt_p;
    let _ = &mut ll;
    cache.opt_params = opt_p.clone();

    // Map to Stata estimation metric & compute OIM VCE
    let (b_est, b_eqs_raw, b_names_raw, re_b_idxs, aux_b_idxs) = opt_to_stata_est(&cache, &opt_p);
    let mut b_eqs = b_eqs_raw;
    let mut b_names = b_names_raw;
    let dep_eq_name = depvar_name.clone();
    for (k, &j) in non_omitted_fe_idx.iter().enumerate() {
        b_eqs[k] = dep_eq_name.clone();
        b_names[k] = fe_names[j].clone();
    }

    // Track constrained `b_est` indices (corresponding to `fixed_opt_map`)
    let mut fixed_est_set = std::collections::HashSet::new();
    for lay in &cache.re_layouts {
        let idxs = &re_b_idxs[lay.eq_idx];
        match &lay.cov_type {
            ReCovType::Identity => {
                if fixed_opt_map.contains_key(&(p_fe + n_aux + lay.offset)) {
                    fixed_est_set.insert(idxs[0]);
                }
            }
            ReCovType::Independent => {
                for j in 0..idxs.len() {
                    if fixed_opt_map.contains_key(&(p_fe + n_aux + lay.offset + j)) {
                        fixed_est_set.insert(idxs[j]);
                    }
                }
            }
            _ => {}
        }
    }

    let k_tot = b_est.len();
    let eval_est = |ep: &[f64]| -> Option<f64> {
        let op = stata_est_to_opt(&cache, ep, &re_b_idxs, &aux_b_idxs)?;
        if let Some(ref fz) = frozen_final {
            eval_glmm_ll_frozen(&cache, &op, fz)
        } else {
            eval_glmm_ll(&cache, &op)
        }
    };
    let f0 = eval_est(&b_est).unwrap_or(ll);
    let free_est_idxs: Vec<usize> = (0..k_tot).filter(|i| !fixed_est_set.contains(i)).collect();
    let kf_est = free_est_idxs.len();
    let mut info_sub = vec![vec![0.0; kf_est]; kf_est];
    let h_vec: Vec<f64> = if family == MeFamily::Survival {
        b_est
            .iter()
            .map(|&v| (1e-4 * (1.0 + v.abs())).min(2e-4))
            .collect()
    } else {
        b_est.iter().map(|&v| 2e-4 * (1.0 + v.abs())).collect()
    };
    // Stage 3: Fast OIM Hessian via central differences of analytical gradient when frozen.
    let mut used_grad_hess = false;
    if let Some(ref fz) = frozen_final {
        let grad_est = |ep: &[f64]| -> Option<Vec<f64>> {
            let op = stata_est_to_opt(&cache, ep, &re_b_idxs, &aux_b_idxs)?;
            let (_, g_opt) = eval_glmm_ll_and_grad_frozen(&cache, &op, fz)?;
            let mut g_est = vec![0.0; k_tot];
            for m in 0..k_tot {
                let hm = 1e-6 * (1.0 + ep[m].abs());
                let mut epp = ep.to_vec();
                let mut epm = ep.to_vec();
                epp[m] += hm;
                epm[m] -= hm;
                let opp = stata_est_to_opt(&cache, &epp, &re_b_idxs, &aux_b_idxs)?;
                let opm = stata_est_to_opt(&cache, &epm, &re_b_idxs, &aux_b_idxs)?;
                let mut d = 0.0;
                for r in 0..g_opt.len() {
                    d += g_opt[r] * (opp[r] - opm[r]);
                }
                g_est[m] = d / (2.0 * hm);
            }
            Some(g_est)
        };
        let mut ok_all = true;
        let mut info_grad = vec![vec![0.0; kf_est]; kf_est];
        for (si, &i) in free_est_idxs.iter().enumerate() {
            let hi = h_vec[i];
            let mut pp = b_est.clone();
            let mut pm = b_est.clone();
            pp[i] += hi;
            pm[i] -= hi;
            if let (Some(gp), Some(gm)) = (grad_est(&pp), grad_est(&pm)) {
                for (sj, &j) in free_est_idxs.iter().enumerate() {
                    info_grad[si][sj] = -(gp[j] - gm[j]) / (2.0 * hi);
                }
            } else {
                ok_all = false;
                break;
            }
        }
        if ok_all {
            info_sub = info_grad;
            used_grad_hess = true;
        }
    }
    if !used_grad_hess {
        for (si, &i) in free_est_idxs.iter().enumerate() {
            let hi = h_vec[i];
            let mut pp = b_est.clone();
            let mut pm = b_est.clone();
            pp[i] += hi;
            pm[i] -= hi;
            if let (Some(fp), Some(fm)) = (eval_est(&pp), eval_est(&pm)) {
                info_sub[si][si] = (-(fp - 2.0 * f0 + fm) / (hi * hi)).max(0.0);
            }
            for (sj, &j) in free_est_idxs.iter().enumerate().skip(si + 1) {
                let hj = h_vec[j];
                let mut ppp = b_est.clone();
                let mut ppm = b_est.clone();
                let mut pmp = b_est.clone();
                let mut pmm = b_est.clone();
                ppp[i] += hi; ppp[j] += hj;
                ppm[i] += hi; ppm[j] -= hj;
                pmp[i] -= hi; pmp[j] += hj;
                pmm[i] -= hi; pmm[j] -= hj;
                if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) =
                    (eval_est(&ppp), eval_est(&ppm), eval_est(&pmp), eval_est(&pmm))
                {
                    let d2 = (fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                    info_sub[si][sj] = -d2;
                    info_sub[sj][si] = -d2;
                }
            }
        }
    }
    symmetrize(&mut info_sub);
    let vcov_sub = invert_matrix(&info_sub).unwrap_or_else(|_| pinv_symmetric(&info_sub, 1e-10));
    let mut vcov_oim = vec![vec![0.0; k_tot]; k_tot];
    for (si, &i) in free_est_idxs.iter().enumerate() {
        for (sj, &j) in free_est_idxs.iter().enumerate() {
            vcov_oim[i][j] = vcov_sub[si][sj];
        }
    }

    // Robust / cluster / pweight / svy sandwich VCE
    let wants_sand = parsed.vce == MeVce::Robust || parsed.vce == MeVce::Cluster || is_pweight || is_svy;
    let (vcov, vce_eff, clustvar_eff, n_clust) = if wants_sand {
        if is_crossed {
            return Err(rc_err(
                498,
                "vce(robust)/vce(cluster) not supported for crossed-effects models",
            ));
        }
        if !cache.top_nodes.is_empty() || !is_crossed {
            let h1: Vec<f64> = b_est.iter().map(|&v| 1e-5 * (1.0 + v.abs())).collect();
            // Precompute perturbed `(eta_fe, lgs, aux_v)` once per parameter instead of per node
            type PerturbState = (Vec<f64>, Vec<Vec<Vec<f64>>>, Vec<f64>);
            let build_state = |ep: &[f64]| -> Option<PerturbState> {
                let op = stata_est_to_opt(&cache, ep, &re_b_idxs, &aux_b_idxs)?;
                let beta = &op[..p_fe];
                let aux_v = unpack_aux(&cache, &op[p_fe..p_fe + n_aux]);
                let th_re = &op[p_fe + n_aux..];
                let lgs_eq: Vec<Vec<Vec<f64>>> = cache
                    .re_layouts
                    .iter()
                    .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, th_re)))
                    .collect();
                let lgs = build_lvl_lgs(&cache, &lgs_eq);
                let eta_fe: Vec<f64> = cache.obs.iter().map(|o| o.offset + dot(&o.x, beta)).collect();
                Some((eta_fe, lgs, aux_v))
            };

            let is_single_level = cache.top_nodes.is_empty();
            let mut unit_scores: Vec<Vec<f64>> = Vec::with_capacity(if is_single_level {
                cache.obs.len()
            } else {
                cache.top_nodes.len()
            });
            let mut unit_rows: Vec<usize> = Vec::with_capacity(if is_single_level {
                cache.obs.len()
            } else {
                cache.top_nodes.len()
            });
            if is_single_level {
                let pert_pairs: Vec<Option<(PerturbState, PerturbState)>> = (0..k_tot)
                    .map(|i| {
                        let mut pp = b_est.clone();
                        let mut pm = b_est.clone();
                        pp[i] += h1[i];
                        pm[i] -= h1[i];
                        Some((build_state(&pp)?, build_state(&pm)?))
                    })
                    .collect();
                for (oi, o) in cache.obs.iter().enumerate() {
                    let mut sc = vec![0.0; k_tot];
                    for i in 0..k_tot {
                        if let Some((ref sp_p, ref sp_m)) = pert_pairs[i] {
                            let fp = obs_ll_only(cache.family, cache.link, o, sp_p.0[oi], &sp_p.2);
                            let fm = obs_ll_only(cache.family, cache.link, o, sp_m.0[oi], &sp_m.2);
                            sc[i] = o.w1 * (fp - fm) / (2.0 * h1[i]);
                        }
                    }
                    unit_scores.push(sc);
                    unit_rows.push(o.row);
                }
            } else if let Some(ref fz) = frozen_final {
                // Stage 4: Fast per-cluster scores via one frozen analytical-gradient pass per cluster.
                let op_len = opt_p.len();
                let beta_hat = &opt_p[..p_fe];
                let aux_hat = unpack_aux(&cache, &opt_p[p_fe..p_fe + n_aux]);
                let th_hat = &opt_p[p_fe + n_aux..];
                let lgs_eq_hat: Vec<Vec<Vec<f64>>> = cache
                    .re_layouts
                    .iter()
                    .map(|lay| cov_sqrt(&unpack_glmm_re_cov(lay, th_hat)))
                    .collect();
                let lgs_hat = build_lvl_lgs(&cache, &lgs_eq_hat);
                let eta_fe_hat: Vec<f64> = cache
                    .obs
                    .iter()
                    .map(|o| o.offset + dot_slice(&o.x, beta_hat))
                    .collect();

                // Precompute `d(op)/d(b_est)` Jacobian once at `b_est`.
                let mut j_est = vec![vec![0.0; op_len]; k_tot];
                let mut j_ok = true;
                for m in 0..k_tot {
                    let hm = 1e-6 * (1.0 + b_est[m].abs());
                    let mut epp = b_est.clone();
                    let mut epm = b_est.clone();
                    epp[m] += hm;
                    epm[m] -= hm;
                    if let (Some(opp), Some(opm)) = (
                        stata_est_to_opt(&cache, &epp, &re_b_idxs, &aux_b_idxs),
                        stata_est_to_opt(&cache, &epm, &re_b_idxs, &aux_b_idxs),
                    ) {
                        for r in 0..op_len {
                            j_est[m][r] = (opp[r] - opm[r]) / (2.0 * hm);
                        }
                    } else {
                        j_ok = false;
                        break;
                    }
                }

                // Precompute `d(L_G)/d(theta_re)` once.
                let mut lvl_of_eq = vec![0usize; cache.re_layouts.len()];
                let mut blk_off_of_eq = vec![0usize; cache.re_layouts.len()];
                for (lvl_idx, eqs) in cache.lvl_eqs.iter().enumerate() {
                    let mut off = 0usize;
                    for &eq_i in eqs {
                        lvl_of_eq[eq_i] = lvl_idx;
                        blk_off_of_eq[eq_i] = off;
                        off += cache.re_layouts[eq_i].q;
                    }
                }
                let mut lg_derivs: Vec<(usize, usize, usize, usize, Vec<Vec<f64>>)> = Vec::new();
                for lay in &cache.re_layouts {
                    let lvl_idx = lvl_of_eq[lay.eq_idx];
                    let blk_off = blk_off_of_eq[lay.eq_idx];
                    let q = lay.q;
                    for pi in 0..lay.n_params {
                        let idx = lay.offset + pi;
                        let h = 1e-6 * (1.0 + th_hat[idx].abs());
                        let mut th_p = th_hat.to_vec();
                        let mut th_m = th_hat.to_vec();
                        th_p[idx] += h;
                        th_m[idx] -= h;
                        let lg_p = cov_sqrt(&unpack_glmm_re_cov(lay, &th_p));
                        let lg_m = cov_sqrt(&unpack_glmm_re_cov(lay, &th_m));
                        let mut dmat = vec![vec![0.0; q]; q];
                        for r in 0..q {
                            for c in 0..q {
                                dmat[r][c] = (lg_p[r][c] - lg_m[r][c]) / (2.0 * h);
                            }
                        }
                        lg_derivs.push((idx, lvl_idx, blk_off, q, dmat));
                    }
                }
                let aux_pairs: Vec<(Vec<f64>, Vec<f64>, f64)> = (0..n_aux)
                    .map(|a| {
                        let h = 1e-5 * (1.0 + opt_p[p_fe + a].abs());
                        let mut ap = opt_p[p_fe..p_fe + n_aux].to_vec();
                        let mut am = opt_p[p_fe..p_fe + n_aux].to_vec();
                        ap[a] += h;
                        am[a] -= h;
                        (unpack_aux(&cache, &ap), unpack_aux(&cache, &am), h)
                    })
                    .collect();

                if j_ok {
                    let n_threads = glmm_n_threads(&cache);
                    let compute_chunk = |node_slice: &[GlmmNode], fn_slice: &[FrozenLeafNode]| -> Vec<(Vec<f64>, usize)> {
                        let mut zt_buf = Vec::new();
                        let mut t_buf = Vec::new();
                        let mut d1_buf = Vec::new();
                        let mut s_buf = Vec::new();
                        let mut sa_buf = Vec::new();
                        let mut first_obs_buf = Vec::new();
                        let mut out_chunk = Vec::with_capacity(node_slice.len());
                        for (node, fn_st) in node_slice.iter().zip(fn_slice.iter()) {
                            let lv = node.lvl_idx;
                            let q_lv = lgs_hat[lv].len();
                            let mut gb = vec![0.0; p_fe];
                            let mut glg = vec![vec![0.0; q_lv]; q_lv];
                            eval_leaf_frozen_ll_and_grad(
                                &cache,
                                node,
                                fn_st,
                                &eta_fe_hat,
                                &lgs_hat[lv],
                                &aux_hat,
                                &mut zt_buf,
                                &mut t_buf,
                                &mut d1_buf,
                                &mut s_buf,
                                &mut sa_buf,
                                &mut gb,
                                &mut glg,
                            );
                            let mut g_opt = vec![0.0; op_len];
                            g_opt[..p_fe].copy_from_slice(&gb);
                            for (a, (ap_v, am_v, ha)) in aux_pairs.iter().enumerate() {
                                let fp = eval_leaf_frozen_ll(&cache, node, fn_st, &eta_fe_hat, &lgs_hat[lv], ap_v, &mut zt_buf, &mut t_buf);
                                let fm = eval_leaf_frozen_ll(&cache, node, fn_st, &eta_fe_hat, &lgs_hat[lv], am_v, &mut zt_buf, &mut t_buf);
                                g_opt[p_fe + a] = (fp - fm) / (2.0 * ha);
                            }
                            for &(idx, lvl_i, blk_off, q_b, ref dmat) in &lg_derivs {
                                if lvl_i != lv {
                                    continue;
                                }
                                let mut d = 0.0;
                                for r in 0..q_b {
                                    for c in 0..q_b {
                                        d += glg[blk_off + r][blk_off + c] * dmat[r][c];
                                    }
                                }
                                g_opt[p_fe + n_aux + idx] = d;
                            }
                            let sc: Vec<f64> = (0..k_tot).map(|m| dot_slice(&j_est[m], &g_opt)).collect();
                            first_obs_buf.clear();
                            collect_obs_indices(node, &mut first_obs_buf);
                            let r0 = first_obs_buf.first().map(|&oi| cache.obs[oi].row).unwrap_or(0);
                            out_chunk.push((sc, r0));
                        }
                        out_chunk
                    };
                    let results = if n_threads > 1 {
                        let chunk_sz = cache.top_nodes.len().div_ceil(n_threads);
                        let chunks: Vec<Vec<(Vec<f64>, usize)>> = std::thread::scope(|s| {
                            let handles: Vec<_> = (0..n_threads)
                                .filter_map(|t| {
                                    let start = t * chunk_sz;
                                    if start >= cache.top_nodes.len() {
                                        return None;
                                    }
                                    let end = (start + chunk_sz).min(cache.top_nodes.len());
                                    let ns = &cache.top_nodes[start..end];
                                    let fs = &fz[start..end];
                                    Some(s.spawn(move || compute_chunk(ns, fs)))
                                })
                                .collect();
                            handles.into_iter().filter_map(|h| h.join().ok()).collect()
                        });
                        chunks.into_iter().flatten().collect::<Vec<_>>()
                    } else {
                        compute_chunk(&cache.top_nodes, fz)
                    };
                    for (sc, r0) in results {
                        unit_scores.push(sc);
                        unit_rows.push(r0);
                    }
                } else {
                    let pert_pairs: Vec<Option<(PerturbState, PerturbState)>> = (0..k_tot)
                        .map(|i| {
                            let mut pp = b_est.clone();
                            let mut pm = b_est.clone();
                            pp[i] += h1[i];
                            pm[i] -= h1[i];
                            Some((build_state(&pp)?, build_state(&pm)?))
                        })
                        .collect();
                    let mut first_obs_buf = Vec::new();
                    for node in &cache.top_nodes {
                        let mut sc = vec![0.0; k_tot];
                        for i in 0..k_tot {
                            if let Some((ref sp_p, ref sp_m)) = pert_pairs[i] {
                                if let (Some(fp), Some(fm)) = (
                                    eval_node_loglik(&cache, node, &sp_p.0, &sp_p.1, &sp_p.2, cache.int_method, false),
                                    eval_node_loglik(&cache, node, &sp_m.0, &sp_m.1, &sp_m.2, cache.int_method, false),
                                ) {
                                    sc[i] = (fp - fm) / (2.0 * h1[i]);
                                }
                            }
                        }
                        first_obs_buf.clear();
                        collect_obs_indices(node, &mut first_obs_buf);
                        let r0 = first_obs_buf.first().map(|&oi| cache.obs[oi].row).unwrap_or(0);
                        unit_scores.push(sc);
                        unit_rows.push(r0);
                    }
                }
            } else {
                let pert_pairs: Vec<Option<(PerturbState, PerturbState)>> = (0..k_tot)
                    .map(|i| {
                        let mut pp = b_est.clone();
                        let mut pm = b_est.clone();
                        pp[i] += h1[i];
                        pm[i] -= h1[i];
                        Some((build_state(&pp)?, build_state(&pm)?))
                    })
                    .collect();
                let mut first_obs_buf = Vec::new();
                for node in &cache.top_nodes {
                    let mut sc = vec![0.0; k_tot];
                    for i in 0..k_tot {
                        if let Some((ref sp_p, ref sp_m)) = pert_pairs[i] {
                            if let (Some(fp), Some(fm)) = (
                                eval_node_loglik(&cache, node, &sp_p.0, &sp_p.1, &sp_p.2, cache.int_method, false),
                                eval_node_loglik(&cache, node, &sp_m.0, &sp_m.1, &sp_m.2, cache.int_method, false),
                            ) {
                                sc[i] = (fp - fm) / (2.0 * h1[i]);
                            }
                        }
                    }
                    first_obs_buf.clear();
                    collect_obs_indices(node, &mut first_obs_buf);
                    let r0 = first_obs_buf.first().map(|&oi| cache.obs[oi].row).unwrap_or(0);
                    unit_scores.push(sc);
                    unit_rows.push(r0);
                }
            }

            let mut meat = vec![vec![0.0; k_tot]; k_tot];
            let (vce_kind, cv_nm, n_cl_out) = if let Some(svy) = svy_info {
                if !is_crossed
                    && !cache.top_nodes.is_empty()
                    && ivars.first().is_some_and(|v| !v.eq_ignore_ascii_case("_all"))
                {
                    let mut obs_buf = Vec::new();
                    for node in &cache.top_nodes {
                        obs_buf.clear();
                        collect_obs_indices(node, &mut obs_buf);
                        if let Some(&first_oi) = obs_buf.first() {
                            let r0 = cache.obs[first_oi].row;
                            let sk0 = svy.strata_keys.get(r0).map(|s| s.as_str()).unwrap_or("");
                            let pk0 = svy.psu_keys.get(r0).map(|s| s.as_str()).unwrap_or("");
                            for &oi in &obs_buf[1..] {
                                let rr = cache.obs[oi].row;
                                let skr = svy.strata_keys.get(rr).map(|s| s.as_str()).unwrap_or("");
                                let pkr = svy.psu_keys.get(rr).map(|s| s.as_str()).unwrap_or("");
                                if skr != sk0 || pkr != pk0 {
                                    return Err(rc_err(459, "RE groups are not nested within PSUs"));
                                }
                            }
                        }
                    }
                }
                // Stratified Taylor-linearized sandwich: include all design strata/PSUs
                // (PSUs with zero subpop observations contribute a zero score vector).
                let mut by_stratum: BTreeMap<String, BTreeMap<String, Vec<f64>>> = BTreeMap::new();
                for &r in &full_svy_rows {
                    let sk = svy.strata_keys.get(r).cloned().unwrap_or_default();
                    let pk = svy.psu_keys.get(r).cloned().unwrap_or_else(|| r.to_string());
                    by_stratum.entry(sk).or_default().entry(pk).or_insert_with(|| vec![0.0; k_tot]);
                }
                for (ni, &r) in unit_rows.iter().enumerate() {
                    let sk = svy.strata_keys.get(r).cloned().unwrap_or_default();
                    let pk = svy.psu_keys.get(r).cloned().unwrap_or_else(|| ni.to_string());
                    let entry = by_stratum
                        .entry(sk)
                        .or_default()
                        .entry(pk)
                        .or_insert_with(|| vec![0.0; k_tot]);
                    for j in 0..k_tot {
                        entry[j] += unit_scores[ni][j];
                    }
                }
                let mut total_psu = 0usize;
                for psu_map in by_stratum.values() {
                    let m_h = psu_map.len();
                    total_psu += m_h;
                    if m_h < 2 {
                        continue;
                    }
                    let mut mean_h = vec![0.0; k_tot];
                    for s in psu_map.values() {
                        for j in 0..k_tot {
                            mean_h[j] += s[j];
                        }
                    }
                    for j in 0..k_tot {
                        mean_h[j] /= m_h as f64;
                    }
                    let adj = m_h as f64 / (m_h - 1) as f64;
                    for s in psu_map.values() {
                        for a in 0..k_tot {
                            let da = s[a] - mean_h[a];
                            for b in 0..k_tot {
                                meat[a][b] += adj * da * (s[b] - mean_h[b]);
                            }
                        }
                    }
                }
                (MeVce::Robust, None, Some(total_psu))
            } else if parsed.vce == MeVce::Cluster {
                if let Some(ref cv) = parsed.clustvar {
                    let cv_col = dataset.column_index(cv)?;
                    if !is_crossed && !cache.top_nodes.is_empty() {
                        let mut obs_buf = Vec::new();
                        for node in &cache.top_nodes {
                            obs_buf.clear();
                            collect_obs_indices(node, &mut obs_buf);
                            if let Some(&first_oi) = obs_buf.first() {
                                let first_key = cell_key(&dataset.rows[cache.obs[first_oi].row][cv_col]);
                                for &oi in &obs_buf[1..] {
                                    if cell_key(&dataset.rows[cache.obs[oi].row][cv_col]) != first_key {
                                        return Err(rc_err(459, "panels are not nested within clusters"));
                                    }
                                }
                            }
                        }
                    }
                    let mut by_cl: BTreeMap<String, Vec<f64>> = BTreeMap::new();
                    for (ni, &r) in unit_rows.iter().enumerate() {
                        let key = cell_key(&dataset.rows[r][cv_col]);
                        let entry = by_cl.entry(key).or_insert_with(|| vec![0.0; k_tot]);
                        for j in 0..k_tot {
                            entry[j] += unit_scores[ni][j];
                        }
                    }
                    let m_cl = by_cl.len();
                    let m_adj = if m_cl > 1 { m_cl as f64 / (m_cl - 1) as f64 } else { 1.0 };
                    for sc in by_cl.values() {
                        for a in 0..k_tot {
                            for b in 0..k_tot {
                                meat[a][b] += m_adj * sc[a] * sc[b];
                            }
                        }
                    }
                    (MeVce::Cluster, Some(cv.clone()), Some(m_cl))
                } else {
                    let m_cl = unit_scores.len();
                    let m_adj = if m_cl > 1 { m_cl as f64 / (m_cl - 1) as f64 } else { 1.0 };
                    for sc in &unit_scores {
                        for a in 0..k_tot {
                            for b in 0..k_tot {
                                meat[a][b] += m_adj * sc[a] * sc[b];
                            }
                        }
                    }
                    let cv_nm = if cache.top_level_var == "_all" {
                        None
                    } else {
                        Some(cache.top_level_var.clone())
                    };
                    (MeVce::Cluster, cv_nm, Some(m_cl))
                }
            } else {
                let m_cl = unit_scores.len();
                let m_adj = if m_cl > 1 { m_cl as f64 / (m_cl - 1) as f64 } else { 1.0 };
                for sc in &unit_scores {
                    for a in 0..k_tot {
                        for b in 0..k_tot {
                            meat[a][b] += m_adj * sc[a] * sc[b];
                        }
                    }
                }
                let cv_nm = if is_single_level || cache.top_level_var == "_all" {
                    None
                } else {
                    Some(cache.top_level_var.clone())
                };
                (MeVce::Robust, cv_nm, Some(m_cl))
            };
            let tmp = mat_mul(&vcov_oim, &meat);
            let mut sand = mat_mul(&tmp, &vcov_oim);
            symmetrize(&mut sand);
            (sand, vce_kind, cv_nm, n_cl_out)
        } else {
            (vcov_oim.clone(), MeVce::Oim, None, None)
        }
    } else {
        (vcov_oim.clone(), MeVce::Oim, None, None)
    };

    // Build RE covariance display blocks
    let alpha_ci = (100.0 - parsed.level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha_ci / 2.0);
    let theta_re = &opt_p[p_fe + n_aux..];
    let mut re_covs = Vec::with_capacity(cache.re_layouts.len());
    for lay in &cache.re_layouts {
        let sp = &parsed.re_levels[lay.eq_idx];
        let g = unpack_glmm_re_cov(lay, theta_re);
        let lvl_idx = ivars
            .iter()
            .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
            .unwrap_or(0);
        let label = if sp.is_all {
            if let Some(ref rv) = sp.r_var {
                format!("_all>R.{rv}")
            } else {
                "_all".to_string()
            }
        } else if let Some(ref rv) = sp.r_var {
            format!("{}>R.{rv}", ivars[..=lvl_idx].join(">"))
        } else {
            ivars[..=lvl_idx].join(">")
        };
        let tnames = &re_term_names[lay.eq_idx];
        let b_idxs = &re_b_idxs[lay.eq_idx];
        let mut p_labels = Vec::new();
        let mut p_ests = Vec::new();
        let mut p_ses = Vec::new();
        let mut p_lo = Vec::new();
        let mut p_hi = Vec::new();
        match &lay.cov_type {
            ReCovType::Identity | ReCovType::Independent if lay.is_r_factor || matches!(lay.cov_type, ReCovType::Identity) => {
                let bi = b_idxs[0];
                let lns = b_est[bi];
                let se_l = vcov[bi][bi].max(0.0).sqrt();
                let var = (2.0 * lns).exp();
                let lbl_id = if lay.is_r_factor {
                    "var(_cons)".to_string()
                } else {
                    format!("var({})", tnames.join(" "))
                };
                p_labels.push(lbl_id);
                p_ests.push(var);
                p_ses.push(2.0 * var * se_l);
                p_lo.push((2.0 * (lns - z_crit * se_l)).exp());
                p_hi.push((2.0 * (lns + z_crit * se_l)).exp());
            }
            ReCovType::Independent => {
                for (j, tn) in tnames.iter().enumerate() {
                    let bi = b_idxs[j];
                    let lns = b_est[bi];
                    let se_l = vcov[bi][bi].max(0.0).sqrt();
                    let var = (2.0 * lns).exp();
                    p_labels.push(format!("var({tn})"));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_l);
                    p_lo.push((2.0 * (lns - z_crit * se_l)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_l)).exp());
                }
            }
            ReCovType::Unstructured => {
                let q = lay.q;
                for j in 0..q {
                    let bi = b_idxs[j];
                    let lns = b_est[bi];
                    let se_l = vcov[bi][bi].max(0.0).sqrt();
                    let var = (2.0 * lns).exp();
                    p_labels.push(format!("var({})", tnames[j]));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_l);
                    p_lo.push((2.0 * (lns - z_crit * se_l)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_l)).exp());
                }
                let mut k = q;
                for i in 0..q {
                    for j in (i + 1)..q {
                        let bi_i = b_idxs[i];
                        let bi_j = b_idxs[j];
                        let bi_r = b_idxs[k];
                        let si = b_est[bi_i].exp();
                        let sj = b_est[bi_j].exp();
                        let rho = b_est[bi_r].tanh();
                        let cval = si * sj * rho;
                        let grad = [cval, cval, si * sj * (1.0 - rho * rho)];
                        let i3 = [bi_i, bi_j, bi_r];
                        let mut vc = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                vc += grad[a] * grad[b] * vcov[i3[a]][i3[b]];
                            }
                        }
                        let se_c = vc.max(0.0).sqrt();
                        p_labels.push(format!("cov({},{})", tnames[i], tnames[j]));
                        p_ests.push(cval);
                        p_ses.push(se_c);
                        p_lo.push(cval - z_crit * se_c);
                        p_hi.push(cval + z_crit * se_c);
                        k += 1;
                    }
                }
            }
            ReCovType::Exchangeable => {
                let bi_l = b_idxs[0];
                let bi_r = b_idxs[1];
                let lns = b_est[bi_l];
                let se_l = vcov[bi_l][bi_l].max(0.0).sqrt();
                let var = (2.0 * lns).exp();
                for tn in tnames {
                    p_labels.push(format!("var({tn})"));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_l);
                    p_lo.push((2.0 * (lns - z_crit * se_l)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_l)).exp());
                }
                let rho = b_est[bi_r].tanh();
                let cval = var * rho;
                let grad = [2.0 * cval, var * (1.0 - rho * rho)];
                let vc = grad[0] * grad[0] * vcov[bi_l][bi_l]
                    + 2.0 * grad[0] * grad[1] * vcov[bi_l][bi_r]
                    + grad[1] * grad[1] * vcov[bi_r][bi_r];
                let se_c = vc.max(0.0).sqrt();
                if lay.is_r_factor {
                    p_labels.push(format!("cov({})", tnames[0]));
                    p_ests.push(cval);
                    p_ses.push(se_c);
                    p_lo.push(cval - z_crit * se_c);
                    p_hi.push(cval + z_crit * se_c);
                } else {
                    for i in 0..tnames.len() {
                        for j in (i + 1)..tnames.len() {
                            p_labels.push(format!("cov({},{})", tnames[i], tnames[j]));
                            p_ests.push(cval);
                            p_ses.push(se_c);
                            p_lo.push(cval - z_crit * se_c);
                            p_hi.push(cval + z_crit * se_c);
                        }
                    }
                }
            }
            ReCovType::Fixed(_) => {
                for j in 0..lay.q {
                    p_labels.push(format!("var({})", tnames[j]));
                    p_ests.push(g[j][j]);
                    p_ses.push(f64::NAN);
                    p_lo.push(f64::NAN);
                    p_hi.push(f64::NAN);
                }
            }
            _ => {}
        }
        re_covs.push(ReCovResult {
            label,
            level_var: sp.level_var.clone(),
            r_var: sp.r_var.clone(),
            cov_type: lay.cov_type.clone(),
            term_names: tnames.clone(),
            cov_mat: g,
            param_labels: p_labels,
            param_ests: p_ests,
            param_ses: p_ses,
            param_ci_lo: p_lo,
            param_ci_hi: p_hi,
            b_indices: b_idxs.clone(),
            is_r_factor: lay.is_r_factor,
            hierarchy_idx: lvl_idx,
            has_intercept: !sp.noconstant && !lay.is_r_factor,
        });
    }

    // Residual display (Gaussian / Tobit / Intreg)
    let resid = if matches!(family, MeFamily::Gaussian | MeFamily::Tobit | MeFamily::Intreg) {
        let bi = aux_b_idxs[0];
        let lns = b_est[bi];
        let se_l = vcov[bi][bi].max(0.0).sqrt();
        let var = (2.0 * lns).exp();
        Some(MeResidualResult {
            spec: ResidualCovSpec::default(),
            by_labels: Vec::new(),
            param_labels: vec![format!("var(e.{depvar_name})")],
            param_ests: vec![var],
            param_ses: vec![2.0 * var * se_l],
            param_ci_lo: vec![(2.0 * (lns - z_crit * se_l)).exp()],
            param_ci_hi: vec![(2.0 * (lns + z_crit * se_l)).exp()],
            sigma2: vec![var],
            corr_params: Vec::new(),
            full_cov: None,
            t_levels: Vec::new(),
            b_indices: vec![bi],
        })
    } else {
        None
    };

    // Ancillary params (/cut1..K, /lnalpha, /ln_p, /lnsigma, /lngamma, /logs)
    let mut aux_names = Vec::new();
    let mut aux_vals_disp = Vec::new();
    let mut aux_ses_disp = Vec::new();
    if family == MeFamily::Ordinal {
        for (i, &bi) in aux_b_idxs.iter().enumerate() {
            aux_names.push(format!("/cut{}", i + 1));
            aux_vals_disp.push(b_est[bi]);
            aux_ses_disp.push(vcov[bi][bi].max(0.0).sqrt());
        }
    } else if matches!(family, MeFamily::NbinomialMean | MeFamily::NbinomialConstant) {
        let bi = aux_b_idxs[0];
        aux_names.push(if family == MeFamily::NbinomialConstant {
            "/lndelta".to_string()
        } else {
            "/lnalpha".to_string()
        });
        aux_vals_disp.push(b_est[bi]);
        aux_ses_disp.push(vcov[bi][bi].max(0.0).sqrt());
    } else if family == MeFamily::Gamma && !aux_b_idxs.is_empty() {
        let bi = aux_b_idxs[0];
        aux_names.push("/logs".to_string());
        aux_vals_disp.push(b_est[bi]);
        aux_ses_disp.push(vcov[bi][bi].max(0.0).sqrt());
    } else if family == MeFamily::Survival && !aux_b_idxs.is_empty() {
        let bi = aux_b_idxs[0];
        aux_names.push(match surv_dist.unwrap_or(MeSurvDist::Weibull) {
            MeSurvDist::Weibull => "/ln_p".to_string(),
            MeSurvDist::Lognormal => "/lnsigma".to_string(),
            MeSurvDist::Loglogistic => "/lngamma".to_string(),
            MeSurvDist::Gamma => "/logs".to_string(),
            MeSurvDist::Exponential => "/ln_p".to_string(),
        });
        aux_vals_disp.push(b_est[bi]);
        aux_ses_disp.push(vcov[bi][bi].max(0.0).sqrt());
    }

    // Expanded beta vector aligned with fe_names
    let mut beta_full = vec![0.0; p_raw];
    for (k, &j) in non_omitted_fe_idx.iter().enumerate() {
        beta_full[j] = b_est[k];
    }

    // Compute survey design metadata post listwise deletion on full design rows
    let (svy_pop_size, svy_n_psu, svy_n_strata, svy_df_r) = if let Some(svy) = svy_info {
        let mut strata_set = std::collections::BTreeSet::new();
        let mut sp_set = std::collections::BTreeSet::new();
        let mut pop = 0.0_f64;
        for &r in &full_svy_rows {
            let sk = svy.strata_keys.get(r).cloned().unwrap_or_default();
            strata_set.insert(sk.clone());
            if svy.psu_col.is_some() {
                let pk = svy.psu_keys.get(r).cloned().unwrap_or_default();
                sp_set.insert((sk, pk));
            }
            let a = fe_weights_opt.and_then(|v| v.get(r).and_then(|x| *x)).unwrap_or(1.0);
            let mut b = 1.0_f64;
            for rw_opt in re_weights_by_eq {
                if let Some(rw) = rw_opt {
                    b *= rw.get(r).and_then(|x| *x).unwrap_or(1.0);
                }
            }
            pop += a * b;
        }
        let ns = strata_set.len().max(1);
        let np = if svy.psu_col.is_some() {
            sp_set.len()
        } else if !cache.top_nodes.is_empty() {
            n_clust.unwrap_or(cache.top_nodes.len())
        } else {
            full_svy_rows.len()
        };
        (Some(pop), Some(np), Some(ns), Some(np.saturating_sub(ns)))
    } else {
        (None, None, None, None)
    };

    // Model Wald chi2 (or F for svy)
    let non_cons_idx: Vec<usize> = (0..p_fe)
        .filter(|&k| fe_names[non_omitted_fe_idx[k]] != "_cons")
        .collect();
    let df_m = non_cons_idx.len() as f64;
    let (chi2, f_stat, ddf_m, p_model) = if !non_cons_idx.is_empty() {
        let mk = non_cons_idx.len();
        let mut vb = vec![vec![0.0; mk]; mk];
        let mut bv = vec![0.0; mk];
        for (i, &ci) in non_cons_idx.iter().enumerate() {
            bv[i] = b_est[ci];
            for (j, &cj) in non_cons_idx.iter().enumerate() {
                vb[i][j] = vcov[ci][cj];
            }
        }
        let inv_vb = invert_matrix(&vb).unwrap_or_else(|_| pinv_symmetric(&vb, 1e-10));
        let c2 = dot(&bv, &mat_vec(&inv_vb, &bv)).max(0.0);
        if is_svy {
            let d = svy_df_r.unwrap_or(n_clust.unwrap_or(10).saturating_sub(1)) as f64;
            let dd = (d - df_m + 1.0).max(1.0);
            let fv = c2 * dd / (df_m * d.max(1.0));
            (Some(c2), Some(fv), Some(dd), Some(crate::regression::f_sf(fv, df_m, dd)))
        } else {
            (Some(c2), None, None, Some(chi2_sf(c2, df_m)))
        }
    } else {
        (None, None, None, None)
    };

    // LR test vs non-mixed model (count only free unconstrained RE params)
    let df_c = re_b_idxs
        .iter()
        .flat_map(|v| v.iter())
        .filter(|bi| !fixed_est_set.contains(*bi))
        .count();
    let (ll_c, chi2_c, p_c) = if !is_pweight
        && !is_svy
        && vce_eff != MeVce::Robust
        && vce_eff != MeVce::Cluster
        && df_c > 0
    {
        let c2 = (2.0 * (ll - ll_c_val)).max(0.0);
        let pc = if df_c == 1 {
            if c2 <= 1e-10 { 1.0 } else { 0.5 * chi2_sf(c2, 1.0) }
        } else {
            chi2_sf(c2, df_c as f64)
        };
        (Some(ll_c_val), Some(c2), Some(pc))
    } else {
        (None, None, None)
    };

    let c_label = match parsed.cmd {
        MeCommand::Melogit => "logistic model".to_string(),
        MeCommand::Meprobit => "probit model".to_string(),
        MeCommand::Mecloglog => "cloglog model".to_string(),
        MeCommand::Meologit => "ologit model".to_string(),
        MeCommand::Meoprobit => "oprobit model".to_string(),
        MeCommand::Mepoisson => "Poisson model".to_string(),
        MeCommand::Menbreg => "nbreg model".to_string(),
        MeCommand::Metobit => "tobit model".to_string(),
        MeCommand::Meintreg => "intreg model".to_string(),
        MeCommand::Mestreg => format!("{} model", surv_dist.unwrap_or(MeSurvDist::Weibull).label()),
        _ => "GLM".to_string(),
    };

    let title = if is_svy {
        match parsed.cmd {
            MeCommand::Metobit => "Survey: Mixed-effects tobit regression".to_string(),
            MeCommand::Meintreg => "Survey: Mixed-effects interval regression".to_string(),
            MeCommand::Mestreg => {
                let d = surv_dist.unwrap_or(MeSurvDist::Weibull).label();
                let form = if surv_aft { "AFT" } else { "PH" };
                format!("Survey: Mixed-effects {d} {form} regression")
            }
            _ => "Survey: Mixed-effects GLM".to_string(),
        }
    } else {
        match parsed.cmd {
            MeCommand::Melogit => "Mixed-effects logistic regression".to_string(),
            MeCommand::Meprobit => "Mixed-effects probit regression".to_string(),
            MeCommand::Mecloglog => "Mixed-effects cloglog regression".to_string(),
            MeCommand::Meologit => "Mixed-effects ologit regression".to_string(),
            MeCommand::Meoprobit => "Mixed-effects oprobit regression".to_string(),
            MeCommand::Mepoisson => "Mixed-effects Poisson regression".to_string(),
            MeCommand::Menbreg => "Mixed-effects nbinomial regression".to_string(),
            MeCommand::Metobit => "Mixed-effects tobit regression".to_string(),
            MeCommand::Meintreg => "Mixed-effects interval regression".to_string(),
            MeCommand::Mestreg => {
                let d = surv_dist.unwrap_or(MeSurvDist::Weibull).label();
                let form = if surv_aft { "AFT" } else { "PH" };
                format!("Mixed-effects {d} {form} regression")
            }
            _ => "Mixed-effects GLM".to_string(),
        }
    };

    let mut extra_e = HashMap::new();
    if is_svy {
        if let Some(pop) = svy_pop_size {
            extra_e.insert("N_pop".to_string(), Cell::Number(pop));
        }
        if let Some(np) = svy_n_psu {
            extra_e.insert("N_psu".to_string(), Cell::Number(np as f64));
        }
        if let Some(ns) = svy_n_strata {
            extra_e.insert("N_strata".to_string(), Cell::Number(ns as f64));
        }
        if let Some(dr) = svy_df_r {
            extra_e.insert("df_r".to_string(), Cell::Number(dr as f64));
        }
        if svy_info.is_some_and(|s| s.subpop_mask.is_some()) {
            extra_e.insert("N_sub".to_string(), Cell::Number(n_obs as f64));
            let subpop_w: f64 = sample_rows
                .iter()
                .map(|&r| {
                    let a = fe_weights_opt.and_then(|v| v.get(r).and_then(|x| *x)).unwrap_or(1.0);
                    let mut b = 1.0_f64;
                    for rw_opt in re_weights_by_eq {
                        if let Some(rw) = rw_opt {
                            b *= rw.get(r).and_then(|x| *x).unwrap_or(1.0);
                        }
                    }
                    a * b
                })
                .sum();
            extra_e.insert("N_subpop".to_string(), Cell::Number(subpop_w));
        }
    }

    let fmt_limit = |v: f64| -> String {
        if (v - v.round()).abs() < 1e-9 && v.abs() < 1e15 {
            format!("{}", v.round() as i64)
        } else {
            format!("{v}")
        }
    };
    let ll_limit = match parsed.ll_opt.as_deref() {
        Some("") => ll_const.map(fmt_limit),
        Some(s) => Some(s.to_string()),
        None => None,
    };
    let ul_limit = match parsed.ul_opt.as_deref() {
        Some("") => ul_const.map(fmt_limit),
        Some(s) => Some(s.to_string()),
        None => None,
    };
    let (n_obs_reported, groups) = if is_fweight {
        let tot_fw = n_obs_eff.round() as usize;
        let mut fw_groups = Vec::with_capacity(groups.len());
        for (lvl_idx, gsum) in groups.into_iter().enumerate() {
            let mut g_counts: Vec<f64> = vec![0.0; gsum.n_groups];
            for (i, o) in cache.obs.iter().enumerate() {
                let mut w_hi = 1.0;
                for li in 0..ivars.len() {
                    w_hi *= sg_weights[li]
                        .get(&row_group_ids[li][i])
                        .copied()
                        .unwrap_or(1.0);
                }
                g_counts[row_group_ids[lvl_idx][i]] += w_hi * o.w1;
            }
            let min_c = g_counts.iter().map(|v| v.round() as usize).min().unwrap_or(0);
            let max_c = g_counts.iter().map(|v| v.round() as usize).max().unwrap_or(0);
            let avg_c = tot_fw as f64 / gsum.n_groups.max(1) as f64;
            fw_groups.push(MeGroupSummary {
                name: gsum.name,
                n_groups: gsum.n_groups,
                min: min_c,
                avg: avg_c,
                max: max_c,
            });
        }
        (tot_fw, fw_groups)
    } else if svy_info.is_some_and(|s| s.subpop_mask.is_some()) {
        (full_svy_rows.len(), groups)
    } else {
        (n_obs, groups)
    };

    // For `Gaussian` meglm, clear `aux_names` so `/lnsig_e` isn't printed in aux table
    let _ = b_eqs.len();

    Ok(MeFittedModel {
        cmd: parsed.cmd,
        title,
        cmdline: cmdline.to_string(),
        depvars: depvar_names_vec,
        depvar_cols: depvar_cols_vec,
        family,
        link,
        surv_dist,
        surv_aft,
        reml: false,
        noconstant: parsed.fe_noconstant,
        has_intercept,
        offset_var: parsed.exposure_var.clone().or_else(|| parsed.offset_var.clone()),
        offset_col,
        offset_is_log,
        binomial_var: parsed.binomial.clone(),
        binomial_const,
        categories,
        n_cuts,
        ll_limit,
        ul_limit,
        ll_const,
        ul_const,
        n_unc,
        n_lc,
        n_rc,
        n_int,
        n_obs: n_obs_reported,
        sample_mask: final_mask,
        sample_rows,
        x_term_names,
        x_terms,
        x_omitted,
        x_omitted_reasons,
        beta: beta_full,
        fe_names,
        k_f: p_fe,
        k_aux: aux_b_idxs.len(),
        k_r: re_b_idxs.iter().map(|v| v.len()).sum(),
        k_rs: re_b_idxs.iter().map(|v| v.len()).sum(),
        k_rc: if matches!(family, MeFamily::Gaussian | MeFamily::Tobit | MeFamily::Intreg) { 1 } else { 0 },
        b: b_est,
        b_eqs,
        b_names,
        vcov,
        vcov_modelbased: vcov_oim,
        ivars,
        ivar_cols,
        groups,
        row_group_ids,
        group_keys,
        re_specs: parsed.re_levels.clone(),
        re_term_names,
        re_terms,
        re_covs,
        resid,
        aux_names,
        aux_vals: aux_vals_disp,
        aux_ses: aux_ses_disp,
        aux_b_indices: aux_b_idxs,
        int_method,
        int_points,
        is_crossed,
        ll,
        ll_0: None,
        ll_c,
        chi2,
        df_m,
        p_model,
        chi2_c,
        df_c,
        p_c,
        lr_is_chibar: df_c == 1,
        c_model_label: c_label,
        converged: true,
        iterations: iters,
        vce: vce_eff,
        clustvar: clustvar_eff,
        n_clust,
        level: parsed.level,
        wtype,
        wexp,
        higher_weights,
        df_method: None,
        df_use_oim: false,
        df_vec: None,
        df_min: None,
        df_avg: None,
        df_max: None,
        f_stat,
        ddf_m,
        v_kr: None,
        dftable: None,
        eb_means: None,
        eb_means_ses: None,
        eb_modes: None,
        eb_modes_ses: None,
        re_eq_group_ids: Vec::new(),
        re_eq_group_keys: Vec::new(),
        show_eform: parsed.show_eform,
        eform_label: parsed.eform_label.clone(),
        show_variance: parsed.show_variance,
        nofvlabel: parsed.nofvlabel,
        nogroup: parsed.nogroup,
        noheader: parsed.noheader,
        notable: parsed.notable,
        nofetable: parsed.nofetable,
        noretable: parsed.noretable,
        coeflegend: parsed.coeflegend,
        noci: parsed.noci,
        nopvalues: parsed.nopvalues,
        estmetric: parsed.estmetric,
        small_display: false,
        is_svy,
        extra_e,
        sd_cov_params: Vec::new(),
        menl_state: None,
        mixed_cache: None,
        glmm_cache: Some(cache),
    })
}
