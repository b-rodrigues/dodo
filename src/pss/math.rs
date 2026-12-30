//! Numerical helpers for Stata Power, Precision, and Sample-Size commands.

use crate::regression::{
    chi2_sf, f_inv, f_sf, ln_gamma, ncf_cdf, nct_cdf, normal_cdf, normal_inv_cdf, t_inv_cdf,
};

pub use crate::regression::{nchi2_cdf, nct_cdf as nc_t_cdf};

pub fn nc_f_sf(d1: f64, d2: f64, ncp: f64, f: f64) -> f64 {
    (1.0 - ncf_cdf(d1, d2, ncp, f)).clamp(0.0, 1.0)
}

pub fn nc_f_cdf(d1: f64, d2: f64, ncp: f64, f: f64) -> f64 {
    ncf_cdf(d1, d2, ncp, f)
}

pub fn chi2_cdf(x: f64, df: f64) -> f64 {
    (1.0 - chi2_sf(x, df)).clamp(0.0, 1.0)
}

pub fn t_cdf(t: f64, df: f64) -> f64 {
    nct_cdf(df, 0.0, t)
}

pub fn f_cdf(f: f64, d1: f64, d2: f64) -> f64 {
    (1.0 - f_sf(f, d1, d2)).clamp(0.0, 1.0)
}

fn bisect_increasing<F: Fn(f64) -> f64>(mut f: F, mut lo: f64, mut hi: f64, target: f64) -> f64 {
    let mut flo = f(lo);
    while flo > target && lo > -1e12 {
        hi = lo;
        lo = lo * 2.0 - 1.0;
        flo = f(lo);
    }
    let mut fhi = f(hi);
    while fhi < target && hi < 1e15 {
        lo = hi;
        hi *= 2.0 + 1.0;
        fhi = f(hi);
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        let fm = f(mid);
        if fm < target {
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

fn bisect_decreasing<F: Fn(f64) -> f64>(mut f: F, mut lo: f64, mut hi: f64, target: f64) -> f64 {
    let mut flo = f(lo);
    while flo < target && hi < 1e15 {
        lo = hi;
        hi *= 2.0 + 1.0;
        flo = f(lo);
    }
    let mut fhi = f(hi);
    while fhi > target && lo > -1e12 {
        hi = lo;
        lo = lo * 2.0 - 1.0;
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
    // Start around a rough Wilson-Hilferty approximation.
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

pub fn nchi2_inv(p: f64, df: f64, ncp: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    let mean = df + ncp;
    let sd = (2.0 * (df + 2.0 * ncp)).sqrt().max(1.0);
    let mut hi = (mean + 10.0 * sd).max(10.0);
    while nchi2_cdf(df, ncp, hi) < p && hi < 1e15 {
        hi *= 2.0;
    }
    let lo = 0.0;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        if nchi2_cdf(df, ncp, mid) < p {
            hi = mid;
        } else {
            let _ = mid;
            break;
        }
    }
    // Proper bisection (nchi2_cdf is increasing in x).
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
        let ln_c = ln_gamma(ni as f64 + 1.0)
            - ln_gamma(i as f64 + 1.0)
            - ln_gamma((ni - i) as f64 + 1.0);
        sum += (ln_c + i as f64 * p.ln() + (ni - i) as f64 * (1.0 - p).ln()).exp();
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
    let ln_c = ln_gamma(n + 1.0) - ln_gamma(k + 1.0) - ln_gamma(n - k + 1.0);
    (ln_c + k * p.ln() + (n - k) * (1.0 - p).ln()).exp()
}

/// Solve `f(x) = 0` using bracketing where possible; returns Err with message.
pub fn solve_root<F: Fn(f64) -> f64>(mut f: F, mut lo: f64, mut hi: f64) -> Result<f64, String> {
    let mut flo = f(lo);
    let mut fhi = f(hi);
    if flo.abs() < 1e-12 {
        return Ok(lo);
    }
    if fhi.abs() < 1e-12 {
        return Ok(hi);
    }
    if (flo > 0.0) == (fhi > 0.0) {
        return Err(format!("root not bracketed: f({lo})={flo}, f({hi})={fhi}"));
    }
    for _ in 0..300 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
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
            fhi = fm;
        }
        if (hi - lo) <= 1e-12 * hi.abs().max(lo.abs()).max(1.0) && fm.abs() < 1e-10 {
            return Ok(mid);
        }
    }
    Ok(0.5 * (lo + hi))
}

/// Solve `f(x) = target` by expanding a bracket around a starting guess.
pub fn solve_monotone<F: Fn(f64) -> f64>(
    f: F,
    guess: f64,
    target: f64,
    increasing: bool,
    min: f64,
    max: f64,
) -> Result<f64, String> {
    let dir = if increasing { 1.0 } else { -1.0 };
    let mut lo = guess.max(min);
    let mut hi = lo;
    let mut vlo = f(lo) - target;
    let mut vhi = vlo;
    let mut step = (guess.abs() * 0.1).max(1e-4);
    let mut expand_hi = true;
    let mut expand_lo = true;
    for _ in 0..200 {
        if dir * vlo > 0.0 {
            // need smaller x
            expand_hi = false;
            if lo <= min + 1e-12 {
                break;
            }
            hi = lo;
            vhi = vlo;
            lo = (lo - step).max(min);
            vlo = f(lo) - target;
            step *= 2.0;
        } else if dir * vhi < 0.0 {
            // need larger x
            expand_lo = false;
            if hi >= max - 1e-12 {
                break;
            }
            lo = hi;
            vlo = vhi;
            hi = (hi + step).min(max);
            vhi = f(hi) - target;
            step *= 2.0;
        } else {
            break;
        }
    }
    if dir * vlo > 0.0 || dir * vhi < 0.0 {
        return Err("could not bracket root".into());
    }
    for _ in 0..300 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        let vm = f(mid) - target;
        if dir * vm < 0.0 {
            lo = mid;
            vlo = vm;
        } else {
            hi = mid;
            vhi = vm;
        }
        if (hi - lo) <= 1e-12 * hi.abs().max(lo.abs()).max(1.0) {
            break;
        }
    }
    let _ = (expand_hi, expand_lo);
    Ok(0.5 * (lo + hi))
}

pub fn norm_sf(x: f64) -> f64 {
    (1.0 - normal_cdf(x)).clamp(0.0, 1.0)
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
