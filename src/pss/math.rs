//! Numerical helpers for Stata Power, Precision, and Sample-Size commands.

use crate::regression::{
    f_inv, f_sf, ln_gamma, nct_cdf, normal_cdf, normal_inv_cdf, t_inv_cdf,
};

pub use crate::regression::nchi2_cdf;

#[derive(Clone, Copy, Debug)]
pub struct SolverOpts {
    pub max_iter: usize,
    pub tol: f64,
    pub ftol: f64,
    pub init: Option<f64>,
}

impl Default for SolverOpts {
    fn default() -> Self {
        Self {
            max_iter: 300,
            tol: 1e-12,
            ftol: 1e-10,
            init: None,
        }
    }
}

pub fn f_cdf(f: f64, d1: f64, d2: f64) -> f64 {
    (1.0 - f_sf(f, d1, d2)).clamp(0.0, 1.0)
}

pub fn chi2_cdf(x: f64, df: f64) -> f64 {
    (1.0 - crate::regression::chi2_sf(x, df)).clamp(0.0, 1.0)
}

#[cfg_attr(not(test), allow(dead_code))]
fn bisect_decreasing<F: Fn(f64) -> f64>(f: F, mut lo: f64, mut hi: f64, target: f64) -> f64 {
    let mut flo = f(lo);
    while flo < target && lo > -1e12 {
        hi = lo;
        lo = lo * 2.0 - 1.0;
        flo = f(lo);
    }
    let mut fhi = f(hi);
    while fhi > target && hi < 1e15 {
        lo = hi;
        hi = hi * 2.0 + 1.0;
        fhi = f(hi);
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        let fm = f(mid);
        if fm > target {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-13 * hi.abs().max(lo.abs()).max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

pub fn chi2_inv(p: f64, df: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    let z = normal_inv_cdf(p);
    let k = df;
    let mut guess = k * (1.0 - 2.0 / (9.0 * k) + z * (2.0 / (9.0 * k)).sqrt()).powi(3);
    if !(guess.is_finite() && guess > 0.0) {
        guess = k.max(1.0);
    }
    let mut lo = 0.0;
    let mut hi = (guess * 2.0).max(k + 10.0);
    while chi2_cdf(hi, df) < p && hi < 1e15 {
        hi *= 2.0;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        if chi2_cdf(mid, df) < p {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-13 * hi.abs().max(lo.abs()).max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

#[cfg_attr(not(test), allow(dead_code))]
pub fn nchi2_inv(p: f64, df: f64, ncp: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    let mean = df + ncp;
    let sd = (2.0 * (df + 2.0 * ncp)).sqrt().max(1.0);
    let mut hi = (mean + 10.0 * sd).max(10.0);
    while nchi2_cdf(df, ncp, hi) < p && hi < 1e15 {
        hi *= 2.0;
    }
    let mut lo = 0.0;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        if nchi2_cdf(df, ncp, mid) < p {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-13 * hi.abs().max(lo.abs()).max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

#[cfg_attr(not(test), allow(dead_code))]
pub fn nct_inv_cdf_upper(df: f64, t: f64, p: f64) -> f64 {
    // find ncp such that nct_cdf(df, ncp, t) = p (decreasing in ncp)
    bisect_decreasing(|ncp| nct_cdf(df, ncp, t), -100.0, 100.0, p)
}

pub fn f_inv_lower(d1: f64, d2: f64, p: f64) -> f64 {
    f_inv(d1, d2, p)
}

/// P(X <= k) for X ~ Binomial(n, p).
pub fn binom_cdf(k: f64, n: f64, p: f64) -> f64 {
    if k < 0.0 {
        return 0.0;
    }
    let k = k.floor();
    if k >= n {
        return 1.0;
    }
    if p <= 0.0 {
        return 1.0;
    }
    if p >= 1.0 {
        return 0.0;
    }
    let ni = n.round() as i64;
    let ki = k.round() as i64;
    let mut sum = 0.0_f64;
    for i in 0..=ki.min(ni) {
        sum += binom_pmf(i as f64, ni as f64, p);
    }
    sum.clamp(0.0, 1.0)
}

/// P(X >= k) for X ~ Binomial(n, p).
pub fn binom_sf(k: f64, n: f64, p: f64) -> f64 {
    if k <= 0.0 {
        return 1.0;
    }
    let k = k.ceil();
    if k > n {
        return 0.0;
    }
    (1.0 - binom_cdf(k - 1.0, n, p)).clamp(0.0, 1.0)
}

/// P(X = k) for X ~ Binomial(n, p).
pub fn binom_pmf(k: f64, n: f64, p: f64) -> f64 {
    if k < 0.0 || k > n {
        return 0.0;
    }
    if p <= 0.0 {
        return if k == 0.0 { 1.0 } else { 0.0 };
    }
    if p >= 1.0 {
        return if (k - n).abs() < 1e-12 { 1.0 } else { 0.0 };
    }
    let ln_c = ln_gamma(n + 1.0) - ln_gamma(k + 1.0) - ln_gamma(n - k + 1.0);
    (ln_c + k * p.ln() + (n - k) * (1.0 - p).ln()).exp()
}

/// Solve `f(x) = 0` using bisection with explicit `SolverOpts`.
pub fn solve_root_with<F: Fn(f64) -> f64>(
    f: F,
    mut lo: f64,
    mut hi: f64,
    s: SolverOpts,
) -> Result<f64, String> {
    let mut flo = f(lo);
    let fhi = f(hi);
    if flo.abs() < s.ftol {
        return Ok(lo);
    }
    if fhi.abs() < s.ftol {
        return Ok(hi);
    }
    if (flo > 0.0) == (fhi > 0.0) {
        return Err(format!("root not bracketed: f({lo})={flo}, f({hi})={fhi}"));
    }
    for _ in 0..s.max_iter {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            return Ok(mid);
        }
        let fm = f(mid);
        if fm == 0.0 {
            return Ok(mid);
        }
        if (fm > 0.0) == (flo > 0.0) {
            lo = mid;
            flo = fm;
        } else {
            hi = mid;
        }
        if (hi - lo) <= s.tol * hi.abs().max(lo.abs()).max(1.0) && fm.abs() < s.ftol {
            return Ok(mid);
        }
    }
    let mid = 0.5 * (lo + hi);
    let fm = f(mid);
    let scale = hi.abs().max(lo.abs()).max(1.0);
    if (hi - lo) <= s.tol * scale || fm.abs() <= s.ftol {
        Ok(mid)
    } else {
        Err(format!("convergence not achieved after {} iterations", s.max_iter))
    }
}

/// Solve `f(x) = 0` using bracketing where possible; returns Err with message.
pub fn solve_root<F: Fn(f64) -> f64>(f: F, lo: f64, hi: f64) -> Result<f64, String> {
    solve_root_with(f, lo, hi, SolverOpts::default())
}

pub fn t_inv(p: f64, df: f64) -> f64 {
    t_inv_cdf(p, df)
}

pub fn inv_normal(p: f64) -> f64 {
    normal_inv_cdf(p)
}

pub fn logistic(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

pub fn logit(p: f64) -> f64 {
    (p / (1.0 - p)).ln()
}

pub fn norm_cdf(x: f64) -> f64 {
    normal_cdf(x)
}
