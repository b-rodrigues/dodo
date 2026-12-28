#![allow(clippy::excessive_precision)]

use std::f64::consts::{PI, SQRT_2};
use std::sync::OnceLock;

pub const NORM_PDF_SCALE: f64 = 0.3989422804014327; // 1 / sqrt(2 * pi)

pub fn norm_pdf(x: f64) -> f64 {
    NORM_PDF_SCALE * (-0.5 * x * x).exp()
}

/// Complementary error function accurate to ~1e-15 (Cody rational Chebyshev approximation).
pub fn erfc_approx(x: f64) -> f64 {
    let z = x.abs();
    if z > 27.0 {
        return if x >= 0.0 { 0.0 } else { 2.0 };
    }
    let r = if z <= 0.46875 {
        let y = z * z;
        const A: [f64; 5] = [
            3.1611237438705656,
            1.1386415415105016e2,
            3.7748523768530202e2,
            3.2093775891384695e3,
            1.8577770618460315e-1,
        ];
        const B: [f64; 4] = [
            2.3601290952344121e1,
            2.4402463793444417e2,
            1.2826165260773723e3,
            2.8442368334391706e3,
        ];
        let num = (((A[4] * y + A[0]) * y + A[1]) * y + A[2]) * y + A[3];
        let den = (((y + B[0]) * y + B[1]) * y + B[2]) * y + B[3];
        return 1.0 - x * (num / den);
    } else if z <= 4.0 {
        const C: [f64; 9] = [
            5.6418849698867009e-1,
            8.8831497943883759,
            6.6119190637141629e1,
            2.9863513819740013e2,
            8.8195222124176909e2,
            1.7120476126340706e3,
            2.0510783778260715e3,
            1.2303393547979973e3,
            2.1531153547440385e-8,
        ];
        const D: [f64; 8] = [
            1.5744926110709835e1,
            1.1769395089131250e2,
            5.3718110186200986e2,
            1.6213895745666902e3,
            3.2907992357334596e3,
            4.3626190901432472e3,
            3.4393676741437216e3,
            1.2303393548037494e3,
        ];
        let mut num = C[8];
        for &c in &C[..8] {
            num = num * z + c;
        }
        let mut den = 1.0;
        for &d in &D {
            den = den * z + d;
        }
        (-z * z).exp() * (num / den)
    } else {
        let y = 1.0 / (z * z);
        const P: [f64; 6] = [
            3.0532663496123234e-1,
            3.6034489994980444e-1,
            1.2578172611122925e-1,
            1.6083785148742277e-2,
            6.5874916152983780e-4,
            1.6315387137302098e-2,
        ];
        const Q: [f64; 5] = [
            2.5685201922898224,
            1.8729528499234604,
            5.2790510295142841e-1,
            6.0518341312441319e-2,
            2.3352049762686919e-3,
        ];
        let num = y * (((((P[5] * y + P[4]) * y + P[3]) * y + P[2]) * y + P[1]) * y + P[0]);
        let den = ((((y + Q[4]) * y + Q[3]) * y + Q[2]) * y + Q[1]) * y + Q[0];
        (-z * z).exp() * ((1.0 / PI.sqrt() - num / den) / z)
    };
    if x >= 0.0 { r } else { 2.0 - r }
}

pub fn norm_cdf(x: f64) -> f64 {
    0.5 * erfc_approx(-x / SQRT_2)
}

pub fn norm_sf(x: f64) -> f64 {
    0.5 * erfc_approx(x / SQRT_2)
}

/// Inverse standard normal CDF (Acklam's initialization + Halley polish to ~1e-16).
pub fn invnormal(p: f64) -> f64 {
    if !p.is_finite() {
        return f64::NAN;
    }
    if p <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    const A: [f64; 6] = [
        -3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2,
        1.383577518672690e2, -3.066479806614716e1, 2.506628277459239,
    ];
    const B: [f64; 5] = [
        -5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2,
        6.680131188771972e1, -1.328068155288572e1,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838,
        -2.549732539343734, 4.374664141464968, 2.938163982698783,
    ];
    const D: [f64; 4] = [
        7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996, 3.754408661907416,
    ];
    let p_low = 0.02425;
    let p_high = 1.0 - p_low;
    let mut x = if p < p_low {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= p_high {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };
    let e = norm_cdf(x) - p;
    let u = e / norm_pdf(x);
    x -= u / (1.0 + 0.5 * x * u);
    x
}

/// 64-node Gauss-Legendre quadrature on [-1, 1] via Legendre polynomial Newton-Raphson.
pub fn gauss_legendre_64() -> &'static ([f64; 64], [f64; 64]) {
    static GL: OnceLock<([f64; 64], [f64; 64])> = OnceLock::new();
    GL.get_or_init(|| {
        let n = 64usize;
        let mut nodes = [0.0; 64];
        let mut weights = [0.0; 64];
        let m = n / 2;
        for i in 0..m {
            let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut pp;
            loop {
                let mut p1 = 1.0;
                let mut p2 = 0.0;
                for j in 1..=n {
                    let p3 = p2;
                    p2 = p1;
                    p1 = ((2 * j - 1) as f64 * z * p2 - (j - 1) as f64 * p3) / (j as f64);
                }
                pp = (n as f64) * (z * p1 - p2) / (z * z - 1.0);
                let z1 = z;
                z = z1 - p1 / pp;
                if (z - z1).abs() <= 1e-15 {
                    break;
                }
            }
            let w = 2.0 / ((1.0 - z * z) * pp * pp);
            nodes[i] = -z;
            nodes[n - 1 - i] = z;
            weights[i] = w;
            weights[n - 1 - i] = w;
        }
        (nodes, weights)
    })
}

/// Brent's 1D root finder on [a, b].
pub fn brent_root<F: FnMut(f64) -> f64>(mut f: F, mut a: f64, mut b: f64, tol: f64) -> Result<f64, String> {
    let mut fa = f(a);
    let mut fb = f(b);
    if fa == 0.0 {
        return Ok(a);
    }
    if fb == 0.0 {
        return Ok(b);
    }
    if (fa > 0.0) == (fb > 0.0) {
        return Err(format!("Root not bracketed on [{a}, {b}]: f(a)={fa}, f(b)={fb}"));
    }
    let mut c = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut e = d;
    for _ in 0..200 {
        if (fb > 0.0) == (fc > 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol;
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol1 || fb == 0.0 {
            return Ok(b);
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q) = if a == c {
                (2.0 * xm * s, 1.0 - s)
            } else {
                let q = fa / fc;
                let r = fb / fc;
                (s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0)), (q - 1.0) * (r - 1.0) * (s - 1.0))
            };
            if p > 0.0 {
                q = -q;
            }
            p = p.abs();
            if 2.0 * p < (3.0 * xm * q - (tol1 * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        if d.abs() > tol1 {
            b += d;
        } else {
            b += if xm >= 0.0 { tol1 } else { -tol1 };
        }
        fb = f(b);
    }
    Ok(b)
}

fn lgamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.99999999999980993, 676.5203681218851, -1259.1392167224028,
        771.32342877765313, -176.61502916214059, 12.507343278686905,
        -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7,
    ];
    let z = z - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS[1..].iter().enumerate() {
        x += c / (z + (i + 1) as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = (1.0 - qab * x / qap).max(1e-30).recip();
    let mut h = d;
    for m in 1..=200 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < 1e-30 { d = 1e-30; }
        c = 1.0 + aa / c;
        if c.abs() < 1e-30 { c = 1e-30; }
        d = d.recip();
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < 1e-30 { d = 1e-30; }
        c = 1.0 + aa / c;
        if c.abs() < 1e-30 { c = 1e-30; }
        d = d.recip();
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-14 {
            break;
        }
    }
    h
}

pub fn reg_inc_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 { return 0.0; }
    if x >= 1.0 { return 1.0; }
    let bt = (lgamma(a + b) - lgamma(a) - lgamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(a, b, x) / a
    } else {
        1.0 - bt * betacf(b, a, 1.0 - x) / b
    }
}

pub fn central_t_inv(p: f64, df: f64) -> f64 {
    if (p - 0.5).abs() < 1e-15 { return 0.0; }
    let upper_p = if p > 0.5 { p } else { 1.0 - p };
    let root = brent_root(
        |t| {
            let x = df / (df + t * t);
            (1.0 - 0.5 * reg_inc_beta(x, 0.5 * df, 0.5)) - upper_p
        },
        0.0,
        1e6,
        1e-13,
    )
    .unwrap_or_else(|_| invnormal(upper_p));
    if p > 0.5 { root } else { -root }
}

/// Noncentral Student's t CDF P(T_{df, ncp} <= t) via AS 243 Poisson-beta series.
pub fn noncentral_t_cdf(t: f64, df: f64, ncp: f64) -> f64 {
    if t < 0.0 {
        return 1.0 - noncentral_t_cdf(-t, df, -ncp);
    }
    if t == 0.0 {
        return norm_cdf(-ncp);
    }
    let x = (t * t) / (t * t + df);
    let y2 = 0.5 * ncp * ncp;
    let mut p = (-y2).exp();
    let mut q = ncp * (2.0 / PI).sqrt() * p;
    let mut sum = 0.0;
    for j in 0..500 {
        let jf = j as f64;
        let ix1 = reg_inc_beta(x, jf + 0.5, 0.5 * df);
        let ix2 = reg_inc_beta(x, jf + 1.0, 0.5 * df);
        let term = p * ix1 + q * ix2;
        sum += term;
        if j > y2 as usize && term.abs() < 1e-15 {
            break;
        }
        p *= y2 / (jf + 1.0);
        q *= y2 / (jf + 1.5);
    }
    (norm_cdf(-ncp) + 0.5 * sum).clamp(0.0, 1.0)
}
