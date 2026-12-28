//! Stata 19 `[FN] Statistical functions` implementations.
//!
//! All functions return `Option<f64>`, using `None` for out-of-domain or non-finite
//! results (mapped to Stata missing `.` by callers).

use std::f64::consts::PI;

use crate::expression::{reg_lower_gamma, stata_digamma, stata_trigamma};
use crate::regression::{
    chi2_sf, f_inv, f_sf, ln_gamma, ln_normal_cdf, ncf_cdf, nchi2_cdf, nct_cdf, normal_cdf, npnf,
    npnt, reg_incomplete_beta,
};

#[inline]
fn opt_finite(x: f64) -> Option<f64> {
    if x.is_finite() { Some(x) } else { None }
}

fn bisect_increasing<F>(f: F, mut lo: f64, mut hi: f64, target: f64, max_iter: usize) -> Option<f64>
where
    F: Fn(f64) -> f64,
{
    for _ in 0..max_iter {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        let val = f(mid);
        if !val.is_finite() {
            return None;
        }
        if val < target {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-13 * hi.abs().max(lo.abs()).max(1.0) {
            break;
        }
    }
    opt_finite(0.5 * (lo + hi))
}

fn bisect_decreasing<F>(f: F, mut lo: f64, mut hi: f64, target: f64, max_iter: usize) -> Option<f64>
where
    F: Fn(f64) -> f64,
{
    for _ in 0..max_iter {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        let val = f(mid);
        if !val.is_finite() {
            return None;
        }
        if val > target {
            lo = mid;
        } else {
            hi = mid;
        }
        if (hi - lo) <= 1e-13 * hi.abs().max(lo.abs()).max(1.0) {
            break;
        }
    }
    opt_finite(0.5 * (lo + hi))
}

// 16-point Gauss-Legendre nodes and weights on [-1, 1].
const GL16_X: [f64; 16] = [
    -0.989_400_934_991_649_9,
    -0.944_575_023_073_232_6,
    -0.865_631_202_387_831_8,
    -0.755_404_408_355_003,
    -0.617_876_244_402_643_8,
    -0.458_016_777_657_227_4,
    -0.281_603_550_779_258_9,
    -0.095_012_509_837_637_4,
    0.095_012_509_837_637_4,
    0.281_603_550_779_258_9,
    0.458_016_777_657_227_4,
    0.617_876_244_402_643_8,
    0.755_404_408_355_003,
    0.865_631_202_387_831_8,
    0.944_575_023_073_232_6,
    0.989_400_934_991_649_9,
];
const GL16_W: [f64; 16] = [
    0.027_152_459_411_754_1,
    0.062_253_523_938_647_9,
    0.095_158_511_682_492_8,
    0.124_628_971_255_533_9,
    0.149_595_988_816_576_7,
    0.169_156_519_395_002_5,
    0.182_603_415_044_923_6,
    0.189_450_610_455_068_5,
    0.189_450_610_455_068_5,
    0.182_603_415_044_923_6,
    0.169_156_519_395_002_5,
    0.149_595_988_816_576_7,
    0.124_628_971_255_533_9,
    0.095_158_511_682_492_8,
    0.062_253_523_938_647_9,
    0.027_152_459_411_754_1,
];

fn gl16_eval<F>(a: f64, b: f64, f: &F) -> f64
where
    F: Fn(f64) -> f64,
{
    let mid = 0.5 * (a + b);
    let half = 0.5 * (b - a);
    let mut sum = 0.0_f64;
    for (&xi, &wi) in GL16_X.iter().zip(GL16_W.iter()) {
        sum += wi * f(mid + half * xi);
    }
    sum * half
}

fn adaptive_gl16<F>(a: f64, b: f64, f: &F, tol: f64, depth: usize) -> f64
where
    F: Fn(f64) -> f64,
{
    let whole = gl16_eval(a, b, f);
    let mid = 0.5 * (a + b);
    let left = gl16_eval(a, mid, f);
    let right = gl16_eval(mid, b, f);
    let refined = left + right;
    if depth == 0 || (refined - whole).abs() <= tol * (refined.abs() + 1e-15) {
        refined
    } else {
        adaptive_gl16(a, mid, f, tol, depth - 1) + adaptive_gl16(mid, b, f, tol, depth - 1)
    }
}

// ---------- Normal ----------

pub fn lnnormal(z: f64) -> Option<f64> {
    if !z.is_finite() {
        return None;
    }
    opt_finite(ln_normal_cdf(z))
}

pub fn lnnormalden(x: f64, m: f64, s: f64) -> Option<f64> {
    if !x.is_finite() || !m.is_finite() || !s.is_finite() || s <= 0.0 {
        return None;
    }
    let z = (x - m) / s;
    opt_finite(-0.5 * (2.0 * PI).ln() - s.ln() - 0.5 * z * z)
}

// ---------- Cauchy ----------

pub fn cauchyden(a: f64, b: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    let z = (x - a) / b;
    opt_finite(1.0 / (PI * b * (1.0 + z * z)))
}

pub fn lncauchyden(a: f64, b: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    let z = (x - a) / b;
    opt_finite(-(PI * b).ln() - (z * z).ln_1p())
}

pub fn cauchy(a: f64, b: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    opt_finite(0.5 + ((x - a) / b).atan() / PI)
}

pub fn cauchytail(a: f64, b: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    opt_finite(0.5 - ((x - a) / b).atan() / PI)
}

pub fn invcauchy(a: f64, b: f64, p: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !p.is_finite() || b <= 0.0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    opt_finite(a + b * (PI * (p - 0.5)).tan())
}

pub fn invcauchytail(a: f64, b: f64, p: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !p.is_finite() || b <= 0.0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    opt_finite(a + b * (PI * (0.5 - p)).tan())
}

// ---------- Exponential ----------

pub fn exponentialden(b: f64, x: f64) -> Option<f64> {
    if !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    if x < 0.0 {
        return Some(0.0);
    }
    opt_finite((-x / b).exp() / b)
}

pub fn exponential(b: f64, x: f64) -> Option<f64> {
    if !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    if x < 0.0 {
        return Some(0.0);
    }
    opt_finite(-(-x / b).exp_m1())
}

pub fn exponentialtail(b: f64, x: f64) -> Option<f64> {
    if !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    if x < 0.0 {
        return Some(1.0);
    }
    opt_finite((-x / b).exp())
}

pub fn invexponential(b: f64, p: f64) -> Option<f64> {
    if !b.is_finite() || !p.is_finite() || b <= 0.0 || p < 0.0 || p >= 1.0 {
        return None;
    }
    opt_finite(-b * (-p).ln_1p())
}

pub fn invexponentialtail(b: f64, p: f64) -> Option<f64> {
    if !b.is_finite() || !p.is_finite() || b <= 0.0 || p <= 0.0 || p > 1.0 {
        return None;
    }
    opt_finite(-b * p.ln())
}

// ---------- Laplace ----------

pub fn laplaceden(m: f64, b: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    opt_finite((-(x - m).abs() / b).exp() / (2.0 * b))
}

pub fn lnlaplaceden(m: f64, b: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    opt_finite(-(2.0 * b).ln() - (x - m).abs() / b)
}

pub fn laplace(m: f64, b: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    if x < m {
        opt_finite(0.5 * ((x - m) / b).exp())
    } else {
        opt_finite(1.0 - 0.5 * (-(x - m) / b).exp())
    }
}

pub fn laplacetail(m: f64, b: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !b.is_finite() || !x.is_finite() || b <= 0.0 {
        return None;
    }
    if x < m {
        opt_finite(1.0 - 0.5 * ((x - m) / b).exp())
    } else {
        opt_finite(0.5 * (-(x - m) / b).exp())
    }
}

pub fn invlaplace(m: f64, b: f64, p: f64) -> Option<f64> {
    if !m.is_finite() || !b.is_finite() || !p.is_finite() || b <= 0.0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    if p <= 0.5 {
        opt_finite(m + b * (2.0 * p).ln())
    } else {
        opt_finite(m - b * (2.0 * (1.0 - p)).ln())
    }
}

pub fn invlaplacetail(m: f64, b: f64, p: f64) -> Option<f64> {
    if !m.is_finite() || !b.is_finite() || !p.is_finite() || b <= 0.0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    if p <= 0.5 {
        opt_finite(m - b * (2.0 * p).ln())
    } else {
        opt_finite(m + b * (2.0 * (1.0 - p)).ln())
    }
}

// ---------- Logistic ----------

pub fn logisticden(m: f64, s: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !s.is_finite() || !x.is_finite() || s <= 0.0 {
        return None;
    }
    let z = (x - m) / s;
    let az = z.abs();
    let e = (-az).exp();
    opt_finite(e / (s * (1.0 + e) * (1.0 + e)))
}

pub fn logistic(m: f64, s: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !s.is_finite() || !x.is_finite() || s <= 0.0 {
        return None;
    }
    let z = (x - m) / s;
    if z >= 0.0 {
        let e = (-z).exp();
        opt_finite(1.0 / (1.0 + e))
    } else {
        let e = z.exp();
        opt_finite(e / (1.0 + e))
    }
}

pub fn logistictail(m: f64, s: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !s.is_finite() || !x.is_finite() || s <= 0.0 {
        return None;
    }
    let z = (x - m) / s;
    if z >= 0.0 {
        let e = (-z).exp();
        opt_finite(e / (1.0 + e))
    } else {
        let e = z.exp();
        opt_finite(1.0 / (1.0 + e))
    }
}

pub fn invlogistic(m: f64, s: f64, p: f64) -> Option<f64> {
    if !m.is_finite() || !s.is_finite() || !p.is_finite() || s <= 0.0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    opt_finite(m + s * (p / (1.0 - p)).ln())
}

pub fn invlogistictail(m: f64, s: f64, p: f64) -> Option<f64> {
    if !m.is_finite() || !s.is_finite() || !p.is_finite() || s <= 0.0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    opt_finite(m + s * ((1.0 - p) / p).ln())
}

// ---------- Weibull (AFT & PH) ----------

pub fn weibullden(a: f64, b: f64, g: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !g.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0
    {
        return None;
    }
    let d = x - g;
    if d < 0.0 {
        return Some(0.0);
    }
    if d == 0.0 {
        return if a < 1.0 {
            None
        } else if a == 1.0 {
            opt_finite(1.0 / b)
        } else {
            Some(0.0)
        };
    }
    let r = d / b;
    opt_finite((a / b) * r.powf(a - 1.0) * (-r.powf(a)).exp())
}

pub fn weibull(a: f64, b: f64, g: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !g.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0
    {
        return None;
    }
    if x < g {
        return Some(0.0);
    }
    opt_finite(-(-((x - g) / b).powf(a)).exp_m1())
}

pub fn weibulltail(a: f64, b: f64, g: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !g.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0
    {
        return None;
    }
    if x < g {
        return Some(1.0);
    }
    opt_finite((-((x - g) / b).powf(a)).exp())
}

pub fn invweibull(a: f64, b: f64, g: f64, p: f64) -> Option<f64> {
    if !a.is_finite()
        || !b.is_finite()
        || !g.is_finite()
        || !p.is_finite()
        || a <= 0.0
        || b <= 0.0
        || p < 0.0
        || p >= 1.0
    {
        return None;
    }
    if p == 0.0 {
        return Some(g);
    }
    opt_finite(g + b * (-(-p).ln_1p()).powf(1.0 / a))
}

pub fn invweibulltail(a: f64, b: f64, g: f64, p: f64) -> Option<f64> {
    if !a.is_finite()
        || !b.is_finite()
        || !g.is_finite()
        || !p.is_finite()
        || a <= 0.0
        || b <= 0.0
        || p <= 0.0
        || p > 1.0
    {
        return None;
    }
    if p == 1.0 {
        return Some(g);
    }
    opt_finite(g + b * (-p.ln()).powf(1.0 / a))
}

pub fn weibullphden(a: f64, b: f64, g: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !g.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0
    {
        return None;
    }
    let d = x - g;
    if d < 0.0 {
        return Some(0.0);
    }
    if d == 0.0 {
        return if a < 1.0 {
            None
        } else if a == 1.0 {
            opt_finite(b)
        } else {
            Some(0.0)
        };
    }
    opt_finite(b * a * d.powf(a - 1.0) * (-b * d.powf(a)).exp())
}

pub fn weibullph(a: f64, b: f64, g: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !g.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0
    {
        return None;
    }
    if x < g {
        return Some(0.0);
    }
    opt_finite(-(-b * (x - g).powf(a)).exp_m1())
}

pub fn weibullphtail(a: f64, b: f64, g: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !g.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0
    {
        return None;
    }
    if x < g {
        return Some(1.0);
    }
    opt_finite((-b * (x - g).powf(a)).exp())
}

pub fn invweibullph(a: f64, b: f64, g: f64, p: f64) -> Option<f64> {
    if !a.is_finite()
        || !b.is_finite()
        || !g.is_finite()
        || !p.is_finite()
        || a <= 0.0
        || b <= 0.0
        || p < 0.0
        || p >= 1.0
    {
        return None;
    }
    if p == 0.0 {
        return Some(g);
    }
    opt_finite(g + (-(-p).ln_1p() / b).powf(1.0 / a))
}

pub fn invweibullphtail(a: f64, b: f64, g: f64, p: f64) -> Option<f64> {
    if !a.is_finite()
        || !b.is_finite()
        || !g.is_finite()
        || !p.is_finite()
        || a <= 0.0
        || b <= 0.0
        || p <= 0.0
        || p > 1.0
    {
        return None;
    }
    if p == 1.0 {
        return Some(g);
    }
    opt_finite(g + (-p.ln() / b).powf(1.0 / a))
}

// ---------- Inverse Gaussian ----------

pub fn lnigaussianden(m: f64, a: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !a.is_finite() || !x.is_finite() || m <= 0.0 || a <= 0.0 || x <= 0.0 {
        return None;
    }
    opt_finite(0.5 * (a.ln() - (2.0 * PI).ln() - 3.0 * x.ln()) - a * (x - m) * (x - m) / (2.0 * m * m * x))
}

pub fn igaussianden(m: f64, a: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !a.is_finite() || !x.is_finite() || m <= 0.0 || a <= 0.0 {
        return None;
    }
    if x <= 0.0 {
        return Some(0.0);
    }
    opt_finite(lnigaussianden(m, a, x)?.exp())
}

pub fn igaussian(m: f64, a: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !a.is_finite() || !x.is_finite() || m <= 0.0 || a <= 0.0 {
        return None;
    }
    if x <= 0.0 {
        return Some(0.0);
    }
    let s = (a / x).sqrt();
    let t1 = normal_cdf(s * (x / m - 1.0));
    let t2 = (2.0 * a / m + ln_normal_cdf(-s * (x / m + 1.0))).exp();
    opt_finite((t1 + t2).clamp(0.0, 1.0))
}

pub fn igaussiantail(m: f64, a: f64, x: f64) -> Option<f64> {
    if !m.is_finite() || !a.is_finite() || !x.is_finite() || m <= 0.0 || a <= 0.0 {
        return None;
    }
    if x <= 0.0 {
        return Some(1.0);
    }
    // Direct upper tail avoids 1.0 - igaussian() cancellation for tiny tail probabilities.
    let s = (a / x).sqrt();
    let t1 = normal_cdf(-s * (x / m - 1.0));
    let t2 = (2.0 * a / m + ln_normal_cdf(-s * (x / m + 1.0))).exp();
    opt_finite((t1 - t2).clamp(0.0, 1.0))
}

pub fn invigaussian(m: f64, a: f64, p: f64) -> Option<f64> {
    if !m.is_finite() || !a.is_finite() || !p.is_finite() || m <= 0.0 || a <= 0.0 || p < 0.0 || p >= 1.0
    {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    let mut hi = m.max(1.0);
    while igaussian(m, a, hi)? < p && hi < 1e150 {
        hi *= 2.0;
    }
    bisect_increasing(|x| igaussian(m, a, x).unwrap_or(f64::NAN), 0.0, hi, p, 120)
}

pub fn invigaussiantail(m: f64, a: f64, p: f64) -> Option<f64> {
    if !m.is_finite() || !a.is_finite() || !p.is_finite() || m <= 0.0 || a <= 0.0 || p <= 0.0 || p > 1.0 {
        return None;
    }
    if p == 1.0 {
        return Some(0.0);
    }
    let mut hi = m.max(1.0);
    while igaussiantail(m, a, hi)? > p && hi < 1e150 {
        hi *= 2.0;
    }
    bisect_decreasing(|x| igaussiantail(m, a, x).unwrap_or(f64::NAN), 0.0, hi, p, 120)
}

// ---------- Central Chi2, t, F, Gamma, Beta ----------

pub fn chi2den(df: f64, x: f64) -> Option<f64> {
    if !df.is_finite() || !x.is_finite() || df <= 0.0 {
        return None;
    }
    if x < 0.0 {
        return Some(0.0);
    }
    if x == 0.0 {
        return if df < 2.0 {
            None
        } else if df == 2.0 {
            Some(0.5)
        } else {
            Some(0.0)
        };
    }
    let a = 0.5 * df;
    opt_finite(((a - 1.0) * x.ln() - 0.5 * x - a * 2.0_f64.ln() - ln_gamma(a)).exp())
}

pub fn tden(df: f64, t: f64) -> Option<f64> {
    if !df.is_finite() || !t.is_finite() || df <= 0.0 {
        return None;
    }
    let lp = ln_gamma(0.5 * (df + 1.0))
        - ln_gamma(0.5 * df)
        - 0.5 * (df * PI).ln()
        - 0.5 * (df + 1.0) * ((t * t) / df).ln_1p();
    opt_finite(lp.exp())
}

pub fn f_den(df1: f64, df2: f64, f: f64) -> Option<f64> {
    if !df1.is_finite() || !df2.is_finite() || !f.is_finite() || df1 <= 0.0 || df2 <= 0.0 {
        return None;
    }
    if f < 0.0 {
        return Some(0.0);
    }
    if f == 0.0 {
        return if df1 < 2.0 {
            None
        } else if df1 == 2.0 {
            Some(1.0)
        } else {
            Some(0.0)
        };
    }
    let a = 0.5 * df1;
    let b = 0.5 * df2;
    let lp = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)
        + a * df1.ln()
        + b * df2.ln()
        + (a - 1.0) * f.ln()
        - (a + b) * (df1 * f + df2).ln();
    opt_finite(lp.exp())
}

pub fn f_cdf(df1: f64, df2: f64, f: f64) -> Option<f64> {
    if !df1.is_finite() || !df2.is_finite() || !f.is_finite() || df1 <= 0.0 || df2 <= 0.0 {
        return None;
    }
    if f <= 0.0 {
        return Some(0.0);
    }
    opt_finite((1.0 - f_sf(f, df1, df2)).clamp(0.0, 1.0))
}

pub fn inv_f(df1: f64, df2: f64, p: f64) -> Option<f64> {
    if !df1.is_finite() || !df2.is_finite() || !p.is_finite() || df1 <= 0.0 || df2 <= 0.0 || p < 0.0 || p >= 1.0
    {
        return None;
    }
    opt_finite(f_inv(df1, df2, p))
}

pub fn inv_ftail(df1: f64, df2: f64, p: f64) -> Option<f64> {
    if !df1.is_finite() || !df2.is_finite() || !p.is_finite() || df1 <= 0.0 || df2 <= 0.0 || p <= 0.0 || p > 1.0
    {
        return None;
    }
    if p == 1.0 {
        return Some(0.0);
    }
    // Invert upper tail f_sf() directly so tiny p avoids 1.0 - p rounding to 1.0.
    let mut hi = 2.0_f64;
    while f_sf(hi, df1, df2) > p && hi < 1e150 {
        hi *= 2.0;
    }
    bisect_decreasing(|f| f_sf(f, df1, df2), 0.0, hi, p, 140)
}

pub fn gammaden(a: f64, b: f64, g: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !g.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0
    {
        return None;
    }
    let d = x - g;
    if d < 0.0 {
        return Some(0.0);
    }
    if d == 0.0 {
        return if a < 1.0 {
            None
        } else if a == 1.0 {
            opt_finite(1.0 / b)
        } else {
            Some(0.0)
        };
    }
    opt_finite(((a - 1.0) * d.ln() - d / b - a * b.ln() - ln_gamma(a)).exp())
}

pub fn lnigammaden(a: f64, b: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0 || x <= 0.0 {
        return None;
    }
    opt_finite(a * b.ln() - ln_gamma(a) - (a + 1.0) * x.ln() - b / x)
}

pub fn gammaptail(a: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !x.is_finite() || a <= 0.0 {
        return None;
    }
    if x <= 0.0 {
        return Some(1.0);
    }
    opt_finite(chi2_sf(2.0 * x, 2.0 * a).clamp(0.0, 1.0))
}

pub fn inv_gammap(a: f64, p: f64) -> Option<f64> {
    if !a.is_finite() || !p.is_finite() || a <= 0.0 || p < 0.0 || p >= 1.0 {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    let mut hi = (a + 10.0 * a.sqrt()).max(10.0);
    while reg_lower_gamma(a, hi) < p && hi < 1e150 {
        hi *= 2.0;
    }
    bisect_increasing(|x| reg_lower_gamma(a, x), 0.0, hi, p, 120)
}

pub fn inv_gammaptail(a: f64, p: f64) -> Option<f64> {
    if !a.is_finite() || !p.is_finite() || a <= 0.0 || p <= 0.0 || p > 1.0 {
        return None;
    }
    if p == 1.0 {
        return Some(0.0);
    }
    let mut hi = (a + 10.0 * a.sqrt()).max(10.0);
    while chi2_sf(2.0 * hi, 2.0 * a) > p && hi < 1e150 {
        hi *= 2.0;
    }
    bisect_decreasing(|x| chi2_sf(2.0 * x, 2.0 * a), 0.0, hi, p, 120)
}

pub fn ibetatail(a: f64, b: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0 {
        return None;
    }
    if x <= 0.0 {
        return Some(1.0);
    }
    if x >= 1.0 {
        return Some(0.0);
    }
    opt_finite(reg_incomplete_beta(1.0 - x, b, a).clamp(0.0, 1.0))
}

pub fn inv_ibeta(a: f64, b: f64, p: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !p.is_finite() || a <= 0.0 || b <= 0.0 || p < 0.0 || p > 1.0
    {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    if p == 1.0 {
        return Some(1.0);
    }
    bisect_increasing(|x| reg_incomplete_beta(x, a, b), 0.0, 1.0, p, 100)
}

pub fn inv_ibetatail(a: f64, b: f64, p: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !p.is_finite() || a <= 0.0 || b <= 0.0 || p < 0.0 || p > 1.0
    {
        return None;
    }
    if p == 0.0 {
        return Some(1.0);
    }
    if p == 1.0 {
        return Some(0.0);
    }
    opt_finite(1.0 - inv_ibeta(b, a, p)?)
}

// ---------- Gamma CDF Derivatives ----------

pub fn dgammapdx(a: f64, x: f64) -> Option<f64> {
    gammaden(a, 1.0, 0.0, x)
}

pub fn dgammapdxdx(a: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !x.is_finite() || a <= 0.0 || x <= 0.0 {
        return None;
    }
    let pdf = gammaden(a, 1.0, 0.0, x)?;
    opt_finite(pdf * ((a - 1.0) / x - 1.0))
}

pub fn dgammapdadx(a: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !x.is_finite() || a <= 0.0 || x <= 0.0 {
        return None;
    }
    let pdf = gammaden(a, 1.0, 0.0, x)?;
    let psi = stata_digamma(a);
    opt_finite(pdf * (x.ln() - psi))
}

pub fn dgammapda(a: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !x.is_finite() || a <= 0.0 {
        return None;
    }
    if x <= 0.0 {
        return Some(0.0);
    }
    let psi = stata_digamma(a);
    let lg_a = ln_gamma(a);
    // Substitute t = x * u^pow to cluster nodes near t = 0 where ln(t) * t^(a-1) varies fastest.
    let pow = (2.5 / a).max(2.0);
    let integrand = |u: f64| {
        if u <= 0.0 {
            return 0.0;
        }
        let t = x * u.powf(pow);
        let dt_du = pow * x * u.powf(pow - 1.0);
        let lp = (a - 1.0) * t.ln() - t - lg_a;
        lp.exp() * (t.ln() - psi) * dt_du
    };
    let u_peak = (a / x).clamp(0.0, 1.0).powf(1.0 / pow);
    let val = if u_peak > 1e-6 && u_peak < 1.0 - 1e-6 {
        adaptive_gl16(0.0, u_peak, &integrand, 1e-11, 10)
            + adaptive_gl16(u_peak, 1.0, &integrand, 1e-11, 10)
    } else {
        adaptive_gl16(0.0, 1.0, &integrand, 1e-11, 10)
    };
    opt_finite(val)
}

pub fn dgammapdada(a: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !x.is_finite() || a <= 0.0 {
        return None;
    }
    if x <= 0.0 {
        return Some(0.0);
    }
    let psi = stata_digamma(a);
    let tri = stata_trigamma(a);
    let lg_a = ln_gamma(a);
    let pow = (2.5 / a).max(2.0);
    let integrand = |u: f64| {
        if u <= 0.0 {
            return 0.0;
        }
        let t = x * u.powf(pow);
        let dt_du = pow * x * u.powf(pow - 1.0);
        let lp = (a - 1.0) * t.ln() - t - lg_a;
        let diff = t.ln() - psi;
        lp.exp() * (diff * diff - tri) * dt_du
    };
    let u_peak = (a / x).clamp(0.0, 1.0).powf(1.0 / pow);
    let val = if u_peak > 1e-6 && u_peak < 1.0 - 1e-6 {
        adaptive_gl16(0.0, u_peak, &integrand, 1e-11, 10)
            + adaptive_gl16(u_peak, 1.0, &integrand, 1e-11, 10)
    } else {
        adaptive_gl16(0.0, 1.0, &integrand, 1e-11, 10)
    };
    opt_finite(val)
}

// ---------- Noncentral Chi2, Beta, F, t ----------

pub fn nchi2den(df: f64, np: f64, x: f64) -> Option<f64> {
    if !df.is_finite() || !np.is_finite() || !x.is_finite() || df <= 0.0 || np < 0.0 {
        return None;
    }
    if x < 0.0 {
        return Some(0.0);
    }
    if np == 0.0 {
        return chi2den(df, x);
    }
    let lam = 0.5 * np;
    let k0 = lam.floor() as usize;
    let w0 = ((k0 as f64) * lam.ln() - lam - ln_gamma(k0 as f64 + 1.0)).exp();
    let mut sum = w0 * chi2den(df + 2.0 * k0 as f64, x).unwrap_or(0.0);
    let mut w = w0;
    let max_up = (10.0 * lam.sqrt()).ceil().clamp(500.0, 100_000.0) as usize;
    for j in 1..=max_up {
        let k = k0 + j;
        w *= lam / k as f64;
        let term = w * chi2den(df + 2.0 * k as f64, x).unwrap_or(0.0);
        sum += term;
        if w < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    let mut w_dn = w0;
    for k in (1..=k0).rev() {
        w_dn *= k as f64 / lam;
        let term = w_dn * chi2den(df + 2.0 * (k - 1) as f64, x).unwrap_or(0.0);
        sum += term;
        if w_dn < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    opt_finite(sum)
}

pub fn npnchi2(df: f64, x: f64, p: f64) -> Option<f64> {
    if !df.is_finite()
        || !x.is_finite()
        || !p.is_finite()
        || df <= 0.0
        || x < 0.0
        || p <= 0.0
        || p >= 1.0
    {
        return None;
    }
    if nchi2_cdf(df, 0.0, x) < p {
        return None;
    }
    let mut hi = (x - df).max(10.0);
    while nchi2_cdf(df, hi, x) > p && hi < 1e12 {
        hi *= 2.0;
    }
    bisect_decreasing(|np| nchi2_cdf(df, np, x), 0.0, hi, p, 120)
}

fn beta_pdf(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 || x >= 1.0 {
        return 0.0;
    }
    (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + (a - 1.0) * x.ln() + (b - 1.0) * (-x).ln_1p())
        .exp()
}

pub fn nbetaden(a: f64, b: f64, np: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !np.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0 || np < 0.0
    {
        return None;
    }
    if x <= 0.0 || x >= 1.0 {
        return Some(0.0);
    }
    let lam = 0.5 * np;
    if lam == 0.0 {
        return opt_finite(beta_pdf(x, a, b));
    }
    let k0 = lam.floor() as usize;
    let w0 = ((k0 as f64) * lam.ln() - lam - ln_gamma(k0 as f64 + 1.0)).exp();
    let mut sum = w0 * beta_pdf(x, a + k0 as f64, b);
    let mut w = w0;
    let max_up = (10.0 * lam.sqrt()).ceil().clamp(500.0, 100_000.0) as usize;
    for j in 1..=max_up {
        let k = k0 + j;
        w *= lam / k as f64;
        let term = w * beta_pdf(x, a + k as f64, b);
        sum += term;
        if w < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    let mut w_dn = w0;
    for k in (1..=k0).rev() {
        w_dn *= k as f64 / lam;
        let term = w_dn * beta_pdf(x, a + (k - 1) as f64, b);
        sum += term;
        if w_dn < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    opt_finite(sum)
}

pub fn nibeta(a: f64, b: f64, np: f64, x: f64) -> Option<f64> {
    if !a.is_finite() || !b.is_finite() || !np.is_finite() || !x.is_finite() || a <= 0.0 || b <= 0.0 || np < 0.0
    {
        return None;
    }
    if x <= 0.0 {
        return Some(0.0);
    }
    if x >= 1.0 {
        return Some(1.0);
    }
    let lam = 0.5 * np;
    if lam == 0.0 {
        return opt_finite(reg_incomplete_beta(x, a, b).clamp(0.0, 1.0));
    }
    let k0 = lam.floor() as usize;
    let w0 = ((k0 as f64) * lam.ln() - lam - ln_gamma(k0 as f64 + 1.0)).exp();
    let mut sum = w0 * reg_incomplete_beta(x, a + k0 as f64, b);
    let mut w = w0;
    let max_up = (10.0 * lam.sqrt()).ceil().clamp(500.0, 100_000.0) as usize;
    for j in 1..=max_up {
        let k = k0 + j;
        w *= lam / k as f64;
        let term = w * reg_incomplete_beta(x, a + k as f64, b);
        sum += term;
        if w < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    let mut w_dn = w0;
    for k in (1..=k0).rev() {
        w_dn *= k as f64 / lam;
        let term = w_dn * reg_incomplete_beta(x, a + (k - 1) as f64, b);
        sum += term;
        if w_dn < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    opt_finite(sum.clamp(0.0, 1.0))
}

pub fn inv_nibeta(a: f64, b: f64, np: f64, p: f64) -> Option<f64> {
    if !a.is_finite()
        || !b.is_finite()
        || !np.is_finite()
        || !p.is_finite()
        || a <= 0.0
        || b <= 0.0
        || np < 0.0
        || p < 0.0
        || p > 1.0
    {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    if p == 1.0 {
        return Some(1.0);
    }
    bisect_increasing(|x| nibeta(a, b, np, x).unwrap_or(f64::NAN), 0.0, 1.0, p, 120)
}

pub fn nf_cdf(d1: f64, d2: f64, np: f64, f: f64) -> Option<f64> {
    opt_finite(ncf_cdf(d1, d2, np, f))
}

pub fn nf_tail(d1: f64, d2: f64, np: f64, f: f64) -> Option<f64> {
    if !d1.is_finite() || !d2.is_finite() || !np.is_finite() || !f.is_finite() || d1 <= 0.0 || d2 <= 0.0 || np < 0.0
    {
        return None;
    }
    if f <= 0.0 {
        return Some(1.0);
    }
    // Direct upper-tail Poisson mixture using 1 - I_y(a, b) = I_{1-y}(b, a).
    let q = d2 / (d1 * f + d2);
    let a = 0.5 * d1;
    let b = 0.5 * d2;
    let lam = 0.5 * np;
    if lam == 0.0 {
        return opt_finite(reg_incomplete_beta(q, b, a).clamp(0.0, 1.0));
    }
    let k0 = lam.floor() as usize;
    let w0 = ((k0 as f64) * lam.ln() - lam - ln_gamma(k0 as f64 + 1.0)).exp();
    let mut sum = w0 * reg_incomplete_beta(q, b, a + k0 as f64);
    let mut w = w0;
    let max_up = (10.0 * lam.sqrt()).ceil().clamp(500.0, 100_000.0) as usize;
    for j in 1..=max_up {
        let k = k0 + j;
        w *= lam / k as f64;
        let term = w * reg_incomplete_beta(q, b, a + k as f64);
        sum += term;
        if w < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    let mut w_dn = w0;
    for k in (1..=k0).rev() {
        w_dn *= k as f64 / lam;
        let term = w_dn * reg_incomplete_beta(q, b, a + (k - 1) as f64);
        sum += term;
        if w_dn < 1e-16 && term <= 1e-16 * sum.max(1e-300) {
            break;
        }
    }
    opt_finite(sum.clamp(0.0, 1.0))
}

pub fn nf_den(d1: f64, d2: f64, np: f64, f: f64) -> Option<f64> {
    if !d1.is_finite() || !d2.is_finite() || !np.is_finite() || !f.is_finite() || d1 <= 0.0 || d2 <= 0.0 || np < 0.0
    {
        return None;
    }
    if f <= 0.0 {
        return Some(0.0);
    }
    let denom = d1 * f + d2;
    let y = (d1 * f) / denom;
    let dy_df = (d1 * d2) / (denom * denom);
    opt_finite(nbetaden(0.5 * d1, 0.5 * d2, np, y)? * dy_df)
}

pub fn inv_nf(d1: f64, d2: f64, np: f64, p: f64) -> Option<f64> {
    if !d1.is_finite()
        || !d2.is_finite()
        || !np.is_finite()
        || !p.is_finite()
        || d1 <= 0.0
        || d2 <= 0.0
        || np < 0.0
        || p < 0.0
        || p >= 1.0
    {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    let mut hi = (1.0 + np / d1).max(2.0);
    while ncf_cdf(d1, d2, np, hi) < p && hi < 1e150 {
        hi *= 2.0;
    }
    bisect_increasing(|f| ncf_cdf(d1, d2, np, f), 0.0, hi, p, 120)
}

pub fn inv_nftail(d1: f64, d2: f64, np: f64, p: f64) -> Option<f64> {
    if !d1.is_finite()
        || !d2.is_finite()
        || !np.is_finite()
        || !p.is_finite()
        || d1 <= 0.0
        || d2 <= 0.0
        || np < 0.0
        || p <= 0.0
        || p > 1.0
    {
        return None;
    }
    if p == 1.0 {
        return Some(0.0);
    }
    let mut hi = (1.0 + np / d1).max(2.0);
    while nf_tail(d1, d2, np, hi)? > p && hi < 1e150 {
        hi *= 2.0;
    }
    bisect_decreasing(|f| nf_tail(d1, d2, np, f).unwrap_or(f64::NAN), 0.0, hi, p, 140)
}

pub fn npn_f(d1: f64, d2: f64, f: f64, p: f64) -> Option<f64> {
    opt_finite(npnf(d1, d2, f, p))
}

pub fn nt_cdf(df: f64, np: f64, t: f64) -> Option<f64> {
    opt_finite(nct_cdf(df, np, t))
}

pub fn nt_tail(df: f64, np: f64, t: f64) -> Option<f64> {
    // Exact symmetry: P(T(df, np) > t) = P(T(df, -np) <= -t).
    opt_finite(nct_cdf(df, -np, -t).clamp(0.0, 1.0))
}

pub fn nt_den(df: f64, np: f64, t: f64) -> Option<f64> {
    if !df.is_finite() || !np.is_finite() || !t.is_finite() || df <= 0.0 {
        return None;
    }
    if t.abs() < 1e-5 {
        let f0 = (ln_gamma(0.5 * (df + 1.0))
            - ln_gamma(0.5 * df)
            - 0.5 * (df * PI).ln()
            - 0.5 * np * np)
            .exp();
        if t == 0.0 {
            return opt_finite(f0);
        }
        // Central finite difference for tiny non-zero t avoids division cancellation.
        let h = 1e-5;
        return opt_finite((nct_cdf(df, np, t + h) - nct_cdf(df, np, t - h)) / (2.0 * h));
    }
    let scale = ((df + 2.0) / df).sqrt();
    let pdf = (df / t) * (nct_cdf(df + 2.0, np, t * scale) - nct_cdf(df, np, t));
    opt_finite(pdf.max(0.0))
}

pub fn inv_nt(df: f64, np: f64, p: f64) -> Option<f64> {
    if !df.is_finite() || !np.is_finite() || !p.is_finite() || df <= 0.0 || p <= 0.0 || p >= 1.0 {
        return None;
    }
    let mut lo = np - 5.0;
    let mut hi = np + 5.0;
    while nct_cdf(df, np, lo) > p && lo > -1e8 {
        lo -= (hi - lo).max(5.0);
    }
    while nct_cdf(df, np, hi) < p && hi < 1e8 {
        hi += (hi - lo).max(5.0);
    }
    bisect_increasing(|t| nct_cdf(df, np, t), lo, hi, p, 120)
}

pub fn inv_nttail(df: f64, np: f64, p: f64) -> Option<f64> {
    if p <= 0.0 || p >= 1.0 {
        return None;
    }
    // Exact symmetry: invnttail(df, np, p) = -invnt(df, -np, p).
    opt_finite(-inv_nt(df, -np, p)?)
}

pub fn npn_t(df: f64, t: f64, p: f64) -> Option<f64> {
    opt_finite(npnt(df, t, p))
}

// ---------- Dunnett Multiple Range ----------

fn dunnett_inner(k: f64, a: f64) -> f64 {
    let inv_sqrt_2pi = 1.0 / (2.0 * PI).sqrt();
    let bound = 10.0_f64;
    let n = 256usize;
    let h = (2.0 * bound) / n as f64;
    let mut sum = 0.0_f64;
    for i in 0..n {
        let u = -bound + (i as f64 + 0.5) * h;
        let diff = (normal_cdf(u + a) - normal_cdf(u - a)).max(0.0);
        if diff > 0.0 {
            sum += diff.powf(k) * inv_sqrt_2pi * (-0.5 * u * u).exp();
        }
    }
    (sum * h).clamp(0.0, 1.0)
}

pub fn dunnettprob(k: f64, df: Option<f64>, x: f64) -> Option<f64> {
    if !k.is_finite() || !x.is_finite() || k < 2.0 {
        return None;
    }
    if x < 0.0 {
        return Some(0.0);
    }
    let sqrt2 = std::f64::consts::SQRT_2;
    let Some(nu) = df else {
        return Some(dunnett_inner(k, sqrt2 * x));
    };
    if !nu.is_finite() || nu <= 0.0 {
        return None;
    }
    if nu >= 1e6 {
        return Some(dunnett_inner(k, sqrt2 * x));
    }
    // Integrate over t = ln(s) where S = sqrt(chi2_nu / nu).
    let half_nu = 0.5 * nu;
    let log_c = 2.0_f64.ln() + half_nu * half_nu.ln() - ln_gamma(half_nu);
    let sigma_t = 1.0 / (2.0 * nu).sqrt();
    let t_lo = -(10.0 * sigma_t).max(18.0 / nu).min(22.0);
    let t_hi = (9.0 * sigma_t).min(4.0);
    let n = 192usize;
    let h = (t_hi - t_lo) / n as f64;
    let mut sum = 0.0_f64;
    for i in 0..n {
        let t = t_lo + (i as f64 + 0.5) * h;
        let s = t.exp();
        let log_wt = log_c + nu * t - half_nu * s * s;
        if log_wt > -80.0 {
            sum += log_wt.exp() * dunnett_inner(k, sqrt2 * x * s);
        }
    }
    opt_finite((sum * h).clamp(0.0, 1.0))
}

pub fn invdunnettprob(k: f64, df: Option<f64>, p: f64) -> Option<f64> {
    if !k.is_finite() || !p.is_finite() || k < 2.0 || p < 0.0 || p >= 1.0 {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    let mut hi = 2.0_f64;
    while dunnettprob(k, df, hi)? < p && hi < 1e6 {
        hi *= 2.0;
    }
    bisect_increasing(|x| dunnettprob(k, df, x).unwrap_or(f64::NAN), 0.0, hi, p, 80)
}

// ---------- Discrete Distributions & Inverses ----------

pub fn invbinomial(n: f64, k: f64, p: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || !p.is_finite() || n < 0.0 || p < 0.0 || p > 1.0 {
        return None;
    }
    let nf = n.floor();
    let kf = k.floor();
    if kf < 0.0 {
        return None;
    }
    if kf >= nf {
        return Some(0.0);
    }
    if p == 0.0 {
        return Some(1.0);
    }
    if p == 1.0 {
        return Some(0.0);
    }
    opt_finite(1.0 - inv_ibeta(nf - kf, kf + 1.0, p)?)
}

pub fn invbinomialtail(n: f64, k: f64, p: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || !p.is_finite() || n < 0.0 || p < 0.0 || p > 1.0 {
        return None;
    }
    let nf = n.floor();
    let kf = k.floor();
    if kf <= 0.0 {
        return Some(0.0);
    }
    if kf > nf {
        return None;
    }
    if p == 0.0 {
        return Some(0.0);
    }
    if p == 1.0 {
        return Some(1.0);
    }
    inv_ibeta(kf, nf - kf + 1.0, p)
}

pub fn nbinomialp(n: f64, k: f64, p: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || !p.is_finite() || n <= 0.0 || p <= 0.0 || p > 1.0 {
        return None;
    }
    let kf = k.floor();
    if kf < 0.0 {
        return Some(0.0);
    }
    if p == 1.0 {
        return Some(if kf == 0.0 { 1.0 } else { 0.0 });
    }
    let lp = ln_gamma(n + kf) - ln_gamma(n) - ln_gamma(kf + 1.0) + n * p.ln() + kf * (-p).ln_1p();
    opt_finite(lp.exp())
}

pub fn nbinomial(n: f64, k: f64, p: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || !p.is_finite() || n <= 0.0 || p <= 0.0 || p > 1.0 {
        return None;
    }
    let kf = k.floor();
    if kf < 0.0 {
        return Some(0.0);
    }
    if p == 1.0 {
        return Some(1.0);
    }
    opt_finite(reg_incomplete_beta(p, n, kf + 1.0).clamp(0.0, 1.0))
}

pub fn nbinomialtail(n: f64, k: f64, p: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || !p.is_finite() || n <= 0.0 || p <= 0.0 || p > 1.0 {
        return None;
    }
    let kf = k.floor();
    if kf <= 0.0 {
        return Some(1.0);
    }
    if p == 1.0 {
        return Some(0.0);
    }
    opt_finite(reg_incomplete_beta(1.0 - p, kf, n).clamp(0.0, 1.0))
}

pub fn invnbinomial(n: f64, k: f64, p: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || !p.is_finite() || n <= 0.0 || p < 0.0 || p > 1.0 {
        return None;
    }
    let kf = k.floor();
    if kf < 0.0 {
        return None;
    }
    inv_ibeta(n, kf + 1.0, p)
}

pub fn invnbinomialtail(n: f64, k: f64, p: f64) -> Option<f64> {
    if !n.is_finite() || !k.is_finite() || !p.is_finite() || n <= 0.0 || p < 0.0 || p > 1.0 {
        return None;
    }
    let kf = k.floor();
    if kf <= 0.0 {
        return Some(0.0);
    }
    opt_finite(1.0 - inv_ibeta(kf, n, p)?)
}

pub fn poissonp(m: f64, k: f64) -> Option<f64> {
    if !m.is_finite() || !k.is_finite() || m < 0.0 {
        return None;
    }
    let kf = k.floor();
    if kf < 0.0 {
        return Some(0.0);
    }
    if m == 0.0 {
        return Some(if kf == 0.0 { 1.0 } else { 0.0 });
    }
    opt_finite((kf * m.ln() - m - ln_gamma(kf + 1.0)).exp())
}

pub fn poisson(m: f64, k: f64) -> Option<f64> {
    if !m.is_finite() || !k.is_finite() || m < 0.0 {
        return None;
    }
    let kf = k.floor();
    if kf < 0.0 {
        return Some(0.0);
    }
    if m == 0.0 {
        return Some(1.0);
    }
    gammaptail(kf + 1.0, m)
}

pub fn poissontail(m: f64, k: f64) -> Option<f64> {
    if !m.is_finite() || !k.is_finite() || m < 0.0 {
        return None;
    }
    let kf = k.floor();
    if kf <= 0.0 {
        return Some(1.0);
    }
    if m == 0.0 {
        return Some(0.0);
    }
    opt_finite(reg_lower_gamma(kf, m).clamp(0.0, 1.0))
}

pub fn invpoisson(k: f64, p: f64) -> Option<f64> {
    if !k.is_finite() || !p.is_finite() || p <= 0.0 || p > 1.0 {
        return None;
    }
    let kf = k.floor();
    if kf < 0.0 {
        return None;
    }
    inv_gammaptail(kf + 1.0, p)
}

pub fn invpoissontail(k: f64, p: f64) -> Option<f64> {
    if !k.is_finite() || !p.is_finite() || p < 0.0 || p >= 1.0 {
        return None;
    }
    let kf = k.floor();
    if kf <= 0.0 {
        return Some(0.0);
    }
    inv_gammap(kf, p)
}

pub fn hypergeometricp(big_n: f64, big_k: f64, n: f64, k: f64) -> Option<f64> {
    if !big_n.is_finite() || !big_k.is_finite() || !n.is_finite() || !k.is_finite() {
        return None;
    }
    let nn = big_n.floor();
    let kk = big_k.floor();
    let draw = n.floor();
    let x = k.floor();
    if nn < 0.0 || kk < 0.0 || draw < 0.0 || kk > nn || draw > nn {
        return None;
    }
    let lo = (draw - (nn - kk)).max(0.0);
    let hi = draw.min(kk);
    if x < lo || x > hi {
        return Some(0.0);
    }
    let log_choose = |a: f64, b: f64| ln_gamma(a + 1.0) - ln_gamma(b + 1.0) - ln_gamma(a - b + 1.0);
    opt_finite((log_choose(kk, x) + log_choose(nn - kk, draw - x) - log_choose(nn, draw)).exp())
}

pub fn hypergeometric(big_n: f64, big_k: f64, n: f64, k: f64) -> Option<f64> {
    if !big_n.is_finite() || !big_k.is_finite() || !n.is_finite() || !k.is_finite() {
        return None;
    }
    let nn = big_n.floor();
    let kk = big_k.floor();
    let draw = n.floor();
    let x = k.floor();
    if nn < 0.0 || kk < 0.0 || draw < 0.0 || kk > nn || draw > nn {
        return None;
    }
    let lo = (draw - (nn - kk)).max(0.0);
    let hi = draw.min(kk);
    if x < lo {
        return Some(0.0);
    }
    if x >= hi {
        return Some(1.0);
    }
    // Walk outward from x away from the mode using the exact hypergeometric recurrence,
    // stopping early when terms fall below machine precision.
    let mode = ((draw + 1.0) * (kk + 1.0) / (nn + 2.0)).floor();
    let max_iters = 1_000_000usize;
    if x < mode {
        let mut term = hypergeometricp(nn, kk, draw, x)?;
        let mut sum = term;
        let mut j = x;
        for _ in 0..max_iters {
            if j <= lo {
                break;
            }
            let num = j * (nn - kk - draw + j);
            let den = (kk - j + 1.0) * (draw - j + 1.0);
            if den <= 0.0 {
                break;
            }
            term *= num / den;
            sum += term;
            if term <= 1e-16 * sum.max(1e-300) {
                break;
            }
            j -= 1.0;
        }
        opt_finite(sum.clamp(0.0, 1.0))
    } else {
        let mut j = x + 1.0;
        let mut term = hypergeometricp(nn, kk, draw, j)?;
        let mut tail = term;
        for _ in 0..max_iters {
            if j >= hi {
                break;
            }
            let num = (kk - j) * (draw - j);
            let den = (j + 1.0) * (nn - kk - draw + j + 1.0);
            if den <= 0.0 {
                break;
            }
            term *= num / den;
            tail += term;
            if term <= 1e-16 * tail.max(1e-300) {
                break;
            }
            j += 1.0;
        }
        opt_finite((1.0 - tail).clamp(0.0, 1.0))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distributions_key_identities() {
        assert!((inv_gammaptail(2.0, gammaptail(2.0, 1.5).unwrap()).unwrap() - 1.5).abs() < 1e-10);
        assert!((inv_ibetatail(2.0, 3.0, ibetatail(2.0, 3.0, 0.4).unwrap()).unwrap() - 0.4).abs() < 1e-10);
        assert!((inv_nf(5.0, 10.0, 1.0, nf_cdf(5.0, 10.0, 1.0, 1.5).unwrap()).unwrap() - 1.5).abs() < 1e-9);
        assert!((inv_nt(5.0, 1.0, nt_cdf(5.0, 1.0, 0.5).unwrap()).unwrap() - 0.5).abs() < 1e-9);
        assert!((inv_nibeta(2.0, 3.0, 1.0, nibeta(2.0, 3.0, 1.0, 0.4).unwrap()).unwrap() - 0.4).abs() < 1e-9);
        assert!((invdunnettprob(2.0, Some(10.0), dunnettprob(2.0, Some(10.0), 1.5).unwrap()).unwrap() - 1.5).abs() < 1e-8);
        assert!((invpoisson(5.0, poisson(3.0, 5.0).unwrap()).unwrap() - 3.0).abs() < 1e-9);
        assert!((invpoissontail(5.0, poissontail(3.0, 5.0).unwrap()).unwrap() - 3.0).abs() < 1e-9);
        assert!((invbinomial(10.0, 3.0, 0.25).unwrap() + invbinomialtail(10.0, 7.0, 0.25).unwrap() - 1.0).abs() < 1e-9);
        assert!((hypergeometric(50.0, 10.0, 5.0, 5.0).unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn distributions_review_regressions() {
        // Density singularities return None (Stata missing `.`), never f64::INFINITY.
        assert_eq!(weibullden(0.5, 1.0, 0.0, 0.0), None);
        assert_eq!(weibullphden(0.5, 1.0, 0.0, 0.0), None);
        assert_eq!(chi2den(1.0, 0.0), None);
        assert_eq!(f_den(1.0, 5.0, 0.0), None);
        assert_eq!(gammaden(0.5, 1.0, 0.0, 0.0), None);

        // Direct upper-tail inversion stays finite for tiny p < 1e-16.
        let p_tiny = 1e-20;
        let xf = inv_ftail(5.0, 10.0, p_tiny).expect("inv_ftail tiny p");
        assert!(xf.is_finite() && xf > 100.0);
        assert!((f_sf(xf, 5.0, 10.0) - p_tiny).abs() / p_tiny < 1e-6);

        let xig = invigaussiantail(2.0, 3.0, p_tiny).expect("invigaussiantail tiny p");
        assert!(xig.is_finite() && xig > 10.0);
        assert!((igaussiantail(2.0, 3.0, xig).unwrap() - p_tiny).abs() / p_tiny < 1e-5);

        let xnf = inv_nftail(5.0, 10.0, 1.0, p_tiny).expect("inv_nftail tiny p");
        assert!(xnf.is_finite() && xnf > 100.0);
        assert!((nf_tail(5.0, 10.0, 1.0, xnf).unwrap() - p_tiny).abs() / p_tiny < 1e-5);

        let xnt = inv_nttail(5.0, 1.0, p_tiny).expect("inv_nttail tiny p");
        assert!(xnt.is_finite() && xnt > 10.0);

        // Large-N hypergeometric terminates instantaneously via mode-outward recurrence.
        let h = hypergeometric(1e9, 5e8, 5e8, 2e8).unwrap();
        assert!((0.0..=1e-12).contains(&h), "got {h}");
        assert!((hypergeometric(50.0, 10.0, 5.0, 2.0).unwrap() - 0.951_739_696_803_791).abs() < 1e-10);

        // Adaptive GL16 quadrature for small shape a and large x.
        let d1 = dgammapda(0.05, 50.0).unwrap();
        let d2 = dgammapdada(0.05, 50.0).unwrap();
        assert!(d1.is_finite() && d2.is_finite());
        let eps = 1e-6;
        let fd = (reg_lower_gamma(0.05 + eps, 50.0) - reg_lower_gamma(0.05 - eps, 50.0)) / (2.0 * eps);
        assert!((d1 - fd).abs() < 1e-5, "d1={d1} fd={fd}");
    }
}
