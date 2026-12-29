//! Clean-room Stata 19 Extended Regression Models (`[ERM]`) statistical engine.
//!
//! Supports `eregress`, `xteregress`, `eintreg`, `xteintreg`, `eprobit`, `xteprobit`,
//! `eoprobit`, and `xteoprobit`, including:
//! - Recursive triangular system validation (Kahn's algorithm; `r(459)` on cycles).
//! - Continuous, binary probit, and ordered probit `endogenous()` equations.
//! - Binary and ordinal `entreat()` and `extreat()` with interaction expansion,
//!   `nointeract`, `nomain`, `nocutsinteract`, `povariance`, and `pocorrelation`.
//! - Binary probit `select()` and censored continuous `tobitselect()`.
//! - Panel random effects (`xt*`) with exact Woodbury/Cholesky marginalization for
//!   all-linear Gaussian systems and `mvaghermite` / `ghermite` Gauss-Hermite
//!   quadrature for nonlinear/mixed panel systems.
//! - High-precision MVN rectangle probabilities: 1D `normal_cdf`, 2D Genz (2004)
//!   `bvnormal_rect`, 3D Gauss-Legendre conditioning `tvnormal_rect`, and d >= 4
//!   deterministic Halton Genz (1992) separation-of-variables `mvnormal_rect`.
//! - Unconstrained strictly-PD correlation Cholesky parameterization (Pinheiro & Bates).
//! - Postestimation predictions (`mean`, `pr`, `xb`, `expmean`, `ystar()`, `e()`, `pr()`,
//!   `pomean`, `te`, `tet`, `asf`/`fixedasf`/`noasf`, `target()`, `fix()`, `base()`,
//!   `equation()`, `scores`) and parameter Jacobians for delta-method & unconditional SEs.

use std::collections::{HashMap, VecDeque};

use crate::dataset::Dataset;
use crate::distributions::lnnormal;
use crate::errors::rc_err;
use crate::output::println;
use crate::regression::{
    invert_matrix, jacobi_eigen_symmetric, normal_cdf, normal_inv_cdf, normal_pdf,
    solve_linear_system,
};

const LN_2PI: f64 = 1.8378770664093453;
const INF_BOUND: f64 = 1e20;

// ---------------------------------------------------------------------------
// 1. Multivariate normal probabilities & Gauss-Legendre / Gauss-Hermite rules
// ---------------------------------------------------------------------------

/// Compute Gauss-Legendre nodes and weights on `[-1, 1]` using Golub-Welsch
/// or Newton iteration on Legendre polynomials.
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    // Hard-coded high-precision symmetric rules for common sizes, Newton fallback otherwise.
    let m = n.div_ceil(2);
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];
    for i in 0..m {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut pp = 0.0;
        for _ in 0..60 {
            let mut p1 = 1.0;
            let mut p2 = 0.0;
            for j in 1..=n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j - 1) as f64 * z * p2 - (j - 1) as f64 * p3) / j as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-15 {
                break;
            }
        }
        nodes[i] = -z;
        nodes[n - 1 - i] = z;
        let w = 2.0 / ((1.0 - z * z) * pp * pp);
        weights[i] = w;
        weights[n - 1 - i] = w;
    }
    (nodes, weights)
}

/// Cached Gauss-Legendre nodes/weights for common quadrature orders.
fn cached_gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    use std::sync::OnceLock;
    static GL16: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    static GL20: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    static GL24: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    static GL32: OnceLock<(Vec<f64>, Vec<f64>)> = OnceLock::new();
    match n {
        16 => GL16.get_or_init(|| gauss_legendre(16)).clone(),
        20 => GL20.get_or_init(|| gauss_legendre(20)).clone(),
        24 => GL24.get_or_init(|| gauss_legendre(24)).clone(),
        32 => GL32.get_or_init(|| gauss_legendre(32)).clone(),
        _ => gauss_legendre(n),
    }
}

/// Golub-Welsch probabilists' Gauss-Hermite nodes and weights for
/// `integral f(z) * phi(z) dz ≈ sum_k w_k * f(z_k)`.
pub fn gauss_hermite_prob(n: usize) -> (Vec<f64>, Vec<f64>) {
    if n == 0 {
        return (vec![], vec![]);
    }
    if n == 1 {
        return (vec![0.0], vec![1.0]);
    }
    let mut j = vec![vec![0.0; n]; n];
    for i in 0..(n - 1) {
        let off = ((i + 1) as f64).sqrt();
        j[i][i + 1] = off;
        j[i + 1][i] = off;
    }
    let (evals, evecs) = jacobi_eigen_symmetric(&j);
    let mut pairs: Vec<(f64, f64)> = (0..n)
        .map(|k| (evals[k], evecs[0][k] * evecs[0][k]))
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let nodes = pairs.iter().map(|p| p.0).collect();
    let weights = pairs.iter().map(|p| p.1).collect();
    (nodes, weights)
}

/// Fast Genz/Drezner-Wesolowsky bivariate normal CDF for `|r| < 0.925` using adaptive
/// 6/12/20-point symmetric Gauss-Legendre on `[0, asin(r)]` (~1e-13 accuracy).
fn binormal_cdf_gl(h: f64, k: f64, r: f64) -> f64 {
    if r == 0.0 {
        return normal_cdf(h) * normal_cdf(k);
    }
    if r.abs() >= 0.925 {
        return crate::mata::bivariate_normal_cdf(h, k, r).clamp(0.0, 1.0);
    }
    const X6: [f64; 3] = [0.2386191860831969, 0.6612093864662645, 0.932469514203152];
    const W6: [f64; 3] = [0.467913934572691, 0.3607615730481386, 0.1713244923791704];
    const X12: [f64; 6] = [
        0.1252334085114689, 0.3678314989981802, 0.5873179542866175,
        0.7699026741943047, 0.9041172563704749, 0.9815606342467192,
    ];
    const W12: [f64; 6] = [
        0.2491470458134028, 0.2334925365383548, 0.2031674267230659,
        0.1600783285433462, 0.1069393259953184, 0.0471753363865118,
    ];
    const X20: [f64; 10] = [
        0.07652652113349733, 0.22778585114164508, 0.37370608871541956,
        0.5108670019508271, 0.636053680726515, 0.7463319064601508,
        0.8391169718222188, 0.912_234_428_251_326, 0.9639719272779138,
        0.9931285991850949,
    ];
    const W20: [f64; 10] = [
        0.15275338713072585, 0.14917298647260375, 0.14209610931838205,
        0.13168863844917663, 0.11819453196151842, 0.10193011981724044,
        0.08327674157670475, 0.06267204833410906, 0.04060142980038694,
        0.017614007139152118,
    ];
    let (xs, ws): (&[f64], &[f64]) = if r.abs() < 0.3 {
        (&X6, &W6)
    } else if r.abs() < 0.75 {
        (&X12, &W12)
    } else {
        (&X20, &W20)
    };
    let hk = h * k;
    let hs = 0.5 * (h * h + k * k);
    let half = 0.5 * r.asin();
    let mut bvn = 0.0;
    for i in 0..xs.len() {
        let s1 = (half * (1.0 + xs[i])).sin();
        let d1 = 1.0 - s1 * s1;
        if d1 > 0.0 {
            bvn += ws[i] * ((s1 * hk - hs) / d1).exp();
        }
        let s2 = (half * (1.0 - xs[i])).sin();
        let d2 = 1.0 - s2 * s2;
        if d2 > 0.0 {
            bvn += ws[i] * ((s2 * hk - hs) / d2).exp();
        }
    }
    (normal_cdf(h) * normal_cdf(k) + bvn * half / (2.0 * std::f64::consts::PI)).clamp(0.0, 1.0)
}

/// Simultaneous evaluation of `P(l1 <= Z1 <= u1, Z2 <= k)` sharing sin/denom evaluations.
fn binormal_cdf_pair(u1: f64, l1: f64, k: f64, r: f64) -> f64 {
    if r == 0.0 {
        return (normal_rect(l1, u1) * normal_cdf(k)).clamp(0.0, 1.0);
    }
    const X6: [f64; 3] = [0.2386191860831969, 0.6612093864662645, 0.932469514203152];
    const W6: [f64; 3] = [0.467913934572691, 0.3607615730481386, 0.1713244923791704];
    const X12: [f64; 6] = [
        0.1252334085114689, 0.3678314989981802, 0.5873179542866175,
        0.7699026741943047, 0.9041172563704749, 0.9815606342467192,
    ];
    const W12: [f64; 6] = [
        0.2491470458134028, 0.2334925365383548, 0.2031674267230659,
        0.1600783285433462, 0.1069393259953184, 0.0471753363865118,
    ];
    const X20: [f64; 10] = [
        0.07652652113349733, 0.22778585114164508, 0.37370608871541956,
        0.5108670019508271, 0.636053680726515, 0.7463319064601508,
        0.8391169718222188, 0.912_234_428_251_326, 0.9639719272779138,
        0.9931285991850949,
    ];
    const W20: [f64; 10] = [
        0.15275338713072585, 0.14917298647260375, 0.14209610931838205,
        0.13168863844917663, 0.11819453196151842, 0.10193011981724044,
        0.08327674157670475, 0.06267204833410906, 0.04060142980038694,
        0.017614007139152118,
    ];
    let (xs, ws): (&[f64], &[f64]) = if r.abs() < 0.3 {
        (&X6, &W6)
    } else if r.abs() < 0.75 {
        (&X12, &W12)
    } else {
        (&X20, &W20)
    };
    let uk = u1 * k;
    let lk = l1 * k;
    let k2 = k * k;
    let hsu = 0.5 * (u1 * u1 + k2);
    let hsl = 0.5 * (l1 * l1 + k2);
    let half = 0.5 * r.asin();
    let mut bvn = 0.0;
    for i in 0..xs.len() {
        let s1 = (half * (1.0 + xs[i])).sin();
        let d1 = 1.0 - s1 * s1;
        if d1 > 0.0 {
            let id1 = 1.0 / d1;
            bvn += ws[i] * (((s1 * uk - hsu) * id1).exp() - ((s1 * lk - hsl) * id1).exp());
        }
        let s2 = (half * (1.0 - xs[i])).sin();
        let d2 = 1.0 - s2 * s2;
        if d2 > 0.0 {
            let id2 = 1.0 / d2;
            bvn += ws[i] * (((s2 * uk - hsu) * id2).exp() - ((s2 * lk - hsl) * id2).exp());
        }
    }
    ((normal_cdf(u1) - normal_cdf(l1)) * normal_cdf(k)
        + bvn * half / (2.0 * std::f64::consts::PI))
    .clamp(0.0, 1.0)
}

/// Standard bivariate normal CDF `P(Z1 <= h, Z2 <= k)` with correlation `rho`.
pub fn binormal_cdf(h: f64, k: f64, rho_in: f64) -> f64 {
    if h.is_nan() || k.is_nan() || rho_in.is_nan() {
        return f64::NAN;
    }
    let rho = rho_in.clamp(-1.0, 1.0);
    binormal_cdf_gl(h, k, rho)
}

/// Standard bivariate normal rectangle probability `P(l1 <= Z1 <= u1, l2 <= Z2 <= u2)`.
pub fn bvnormal_rect(mut l1: f64, mut u1: f64, mut l2: f64, mut u2: f64, mut rho: f64) -> f64 {
    if l1 >= u1 || l2 >= u2 {
        return 0.0;
    }
    if l1 <= -38.0 && u1 >= 38.0 {
        return normal_rect(l2, u2);
    }
    if l2 <= -38.0 && u2 >= 38.0 {
        return normal_rect(l1, u1);
    }
    // Flip positive intervals to negative side for numerical stability in tails.
    if l1 > 0.0 {
        let tmp = -u1;
        u1 = -l1;
        l1 = tmp;
        rho = -rho;
    }
    if l2 > 0.0 {
        let tmp = -u2;
        u2 = -l2;
        l2 = tmp;
        rho = -rho;
    }
    if l2 <= -38.0 && l1 > -38.0 && rho.abs() < 0.925 {
        return binormal_cdf_pair(u1, l1, u2, rho);
    }
    if l1 <= -38.0 && l2 > -38.0 && rho.abs() < 0.925 {
        return binormal_cdf_pair(u2, l2, u1, rho);
    }
    let p_uu = binormal_cdf(u1, u2, rho);
    let p_lu = if l1 > -38.0 { binormal_cdf(l1, u2, rho) } else { 0.0 };
    let p_ul = if l2 > -38.0 { binormal_cdf(u1, l2, rho) } else { 0.0 };
    let p_ll = if l1 > -38.0 && l2 > -38.0 { binormal_cdf(l1, l2, rho) } else { 0.0 };
    (p_uu - p_lu - p_ul + p_ll).clamp(0.0, 1.0)
}

/// Standard normal interval probability `P(l <= Z <= u)` without tail cancellation.
pub fn normal_rect(l: f64, u: f64) -> f64 {
    if l >= u {
        return 0.0;
    }
    if l <= -38.0 && u >= 38.0 {
        return 1.0;
    }
    if l > 0.0 {
        return (normal_cdf(-l) - normal_cdf(-u)).clamp(0.0, 1.0);
    }
    (normal_cdf(u) - normal_cdf(l)).clamp(0.0, 1.0)
}

/// Trivariate normal rectangle probability using exact conditioning + GL quadrature.
pub fn tvnormal_rect(l: &[f64; 3], u: &[f64; 3], corr: &[[f64; 3]; 3], n_pts: usize) -> f64 {
    for i in 0..3 {
        if l[i] >= u[i] {
            return 0.0;
        }
    }
    // Choose variable with smallest marginal probability to integrate in p-space.
    let mut best = 0;
    let mut best_p = normal_rect(l[0], u[0]);
    for i in 1..3 {
        let p = normal_rect(l[i], u[i]);
        if p < best_p {
            best_p = p;
            best = i;
        }
    }
    if best_p <= 0.0 {
        return 0.0;
    }
    let idx = match best {
        0 => [0, 1, 2],
        1 => [1, 0, 2],
        _ => [2, 0, 1],
    };
    let (a1, b1) = (l[idx[0]], u[idx[0]]);
    let (a2, b2) = (l[idx[1]], u[idx[1]]);
    let (a3, b3) = (l[idx[2]], u[idx[2]]);
    let r12 = corr[idx[0]][idx[1]].clamp(-0.999999, 0.999999);
    let r13 = corr[idx[0]][idx[2]].clamp(-0.999999, 0.999999);
    let r23 = corr[idx[1]][idx[2]].clamp(-0.999999, 0.999999);
    let s2 = (1.0 - r12 * r12).max(1e-12).sqrt();
    let s3 = (1.0 - r13 * r13).max(1e-12).sqrt();
    let r23_1 = ((r23 - r12 * r13) / (s2 * s3)).clamp(-0.999999, 0.999999);

    let q_pts = n_pts.clamp(16, 64);
    let (gl_x, gl_w) = cached_gauss_legendre(q_pts);
    let z_lo = a1.max(-8.0);
    let z_hi = b1.min(8.0);
    if z_lo >= z_hi {
        return 0.0;
    }
    let n_panels = if s2 < 0.25 || s3 < 0.25 { 2 } else { 1 };
    let h = (z_hi - z_lo) / n_panels as f64;
    let mut sum = 0.0;
    for panel in 0..n_panels {
        let p_a = z_lo + panel as f64 * h;
        let mid = p_a + 0.5 * h;
        let half = 0.5 * h;
        for k in 0..q_pts {
            let z1 = mid + half * gl_x[k];
            let m2 = r12 * z1;
            let m3 = r13 * z1;
            let l2c = (a2 - m2) / s2;
            let u2c = (b2 - m2) / s2;
            let l3c = (a3 - m3) / s3;
            let u3c = (b3 - m3) / s3;
            sum += half * gl_w[k] * normal_pdf(z1) * bvnormal_rect(l2c, u2c, l3c, u3c, r23_1);
        }
    }
    sum.clamp(0.0, 1.0)
}

/// Deterministic van der Corput / Halton radical inverse in prime base `b`.
fn halton(mut idx: usize, base: usize) -> f64 {
    let mut f = 1.0;
    let mut r = 0.0;
    let bf = base as f64;
    while idx > 0 {
        f /= bf;
        r += f * (idx % base) as f64;
        idx /= base;
    }
    r
}

/// Multivariate normal rectangle probability `P(l <= Z <= u)` for `Z ~ N(0, cov)`.
/// Uses exact formulas for d = 1, 2, 3 and deterministic antithetic Halton Genz (1992)
/// separation-of-variables QMC for d >= 4.
pub fn mvnormal_rect(l: &[f64], u: &[f64], cov: &[Vec<f64>], tri_pts: usize, int_pts: usize) -> f64 {
    let d = l.len();
    if d == 0 {
        return 1.0;
    }
    let mut sds = Vec::with_capacity(d);
    let mut ls = Vec::with_capacity(d);
    let mut us = Vec::with_capacity(d);
    for i in 0..d {
        let sd = cov[i][i].max(1e-16).sqrt();
        sds.push(sd);
        let li = if l[i] <= -INF_BOUND * 0.5 { -40.0 } else { l[i] / sd };
        let ui = if u[i] >= INF_BOUND * 0.5 { 40.0 } else { u[i] / sd };
        if li >= ui {
            return 0.0;
        }
        ls.push(li);
        us.push(ui);
    }
    if d == 1 {
        return normal_rect(ls[0], us[0]);
    }
    if d == 2 {
        let rho = (cov[0][1] / (sds[0] * sds[1])).clamp(-1.0, 1.0);
        return bvnormal_rect(ls[0], us[0], ls[1], us[1], rho);
    }
    if d == 3 {
        let mut r = [[0.0; 3]; 3];
        for i in 0..3 {
            r[i][i] = 1.0;
            for j in (i + 1)..3 {
                let c = (cov[i][j] / (sds[i] * sds[j])).clamp(-0.999999, 0.999999);
                r[i][j] = c;
                r[j][i] = c;
            }
        }
        return tvnormal_rect(&[ls[0], ls[1], ls[2]], &[us[0], us[1], us[2]], &r, tri_pts);
    }

    // Correlation matrix
    let mut r = vec![vec![0.0; d]; d];
    for i in 0..d {
        r[i][i] = 1.0;
        for j in (i + 1)..d {
            let c = (cov[i][j] / (sds[i] * sds[j])).clamp(-0.999999, 0.999999);
            r[i][j] = c;
            r[j][i] = c;
        }
    }
    // Greedy ordering by smallest marginal probability
    let mut order: Vec<usize> = (0..d).collect();
    order.sort_by(|&a, &b| normal_rect(ls[a], us[a]).total_cmp(&normal_rect(ls[b], us[b])));
    let mut lo = vec![0.0; d];
    let mut hi = vec![0.0; d];
    let mut rr = vec![vec![0.0; d]; d];
    for i in 0..d {
        lo[i] = ls[order[i]];
        hi[i] = us[order[i]];
        for j in 0..d {
            rr[i][j] = r[order[i]][order[j]];
        }
    }
    let lchol = match cholesky_lower_mat(&rr) {
        Some(c) => c,
        None => return 0.0,
    };
    const PRIMES: [usize; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    let n_half = (int_pts.clamp(16, 5000)).div_ceil(2);
    let mut total = 0.0;
    let mut z = vec![0.0; d];
    for s in 1..=n_half {
        for anti in [false, true] {
            let mut d0 = normal_cdf(lo[0]);
            let mut e0 = normal_cdf(hi[0]);
            let mut f = (e0 - d0).max(0.0);
            if f <= 0.0 {
                continue;
            }
            let mut ok = true;
            for k in 1..d {
                let u_raw = halton(s, PRIMES[(k - 1) % PRIMES.len()]);
                let uq = if anti { 1.0 - u_raw } else { u_raw };
                let p = (d0 + uq * (e0 - d0)).clamp(1e-15, 1.0 - 1e-15);
                z[k - 1] = normal_inv_cdf(p);
                let mut sum_lz = 0.0;
                for j in 0..k {
                    sum_lz += lchol[k][j] * z[j];
                }
                let diag = lchol[k][k].max(1e-12);
                d0 = normal_cdf((lo[k] - sum_lz) / diag);
                e0 = normal_cdf((hi[k] - sum_lz) / diag);
                let diff = (e0 - d0).max(0.0);
                f *= diff;
                if f <= 0.0 {
                    ok = false;
                    break;
                }
            }
            if ok {
                total += f;
            }
        }
    }
    (total / (2 * n_half) as f64).clamp(0.0, 1.0)
}

/// Cholesky lower-triangular factor `L` such that `A = L * L'`.
pub fn cholesky_lower_mat(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for (&lik, &ljk) in l[i].iter().zip(l[j].iter()).take(j) {
                s -= lik * ljk;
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

/// Multivariate normal log-density `ln phi_d(r; cov)`.
pub fn mvn_log_pdf(r: &[f64], cov: &[Vec<f64>]) -> Option<f64> {
    let d = r.len();
    if d == 0 {
        return Some(0.0);
    }
    if d == 1 {
        let v = cov[0][0];
        if v <= 0.0 || !v.is_finite() {
            return None;
        }
        return Some(-0.5 * (LN_2PI + v.ln() + r[0] * r[0] / v));
    }
    let l = cholesky_lower_mat(cov)?;
    let mut log_det = 0.0;
    let mut y = vec![0.0; d];
    let mut quad = 0.0;
    for i in 0..d {
        log_det += l[i][i].ln();
        let mut s = r[i];
        for j in 0..i {
            s -= l[i][j] * y[j];
        }
        let yi = s / l[i][i];
        y[i] = yi;
        quad += yi * yi;
    }
    Some(-0.5 * (d as f64 * LN_2PI + 2.0 * log_det + quad))
}

/// Log of `normal_rect(l, u)` safe far into the tails.
pub fn ln_normal_rect(l: f64, u: f64) -> f64 {
    if l >= u {
        return -1e30;
    }
    if l <= -INF_BOUND * 0.5 && u >= INF_BOUND * 0.5 {
        return 0.0;
    }
    if l <= -INF_BOUND * 0.5 {
        return lnnormal(u).unwrap_or(-1e30);
    }
    if u >= INF_BOUND * 0.5 {
        return lnnormal(-l).unwrap_or(-1e30);
    }
    let p = normal_rect(l, u);
    if p > 1e-300 {
        p.ln()
    } else {
        // Tail fallback using asymptotic Mills ratio
        let mid = 0.5 * (l + u);
        let width = (u - l).max(1e-30);
        (-0.5 * (LN_2PI + mid * mid) + width.ln()).max(-1e30)
    }
}

/// Compute `E[Z | l <= Z <= u]` for `Z ~ N(0, V)` using Tallis (1961) / Manjunath & Wilhelm (2012).
/// Returns `(P(l <= Z <= u), E[Z | l <= Z <= u])`.
pub fn truncated_mvn_mean(
    l: &[f64],
    u: &[f64],
    cov: &[Vec<f64>],
    tri_pts: usize,
    int_pts: usize,
) -> (f64, Vec<f64>) {
    let d = l.len();
    if d == 0 {
        return (1.0, vec![]);
    }
    let p = mvnormal_rect(l, u, cov, tri_pts, int_pts);
    if p <= 1e-300 {
        return (0.0, vec![0.0; d]);
    }
    if d == 1 {
        let sd = cov[0][0].max(1e-16).sqrt();
        let a = if l[0] <= -INF_BOUND * 0.5 { -40.0 } else { l[0] / sd };
        let b = if u[0] >= INF_BOUND * 0.5 { 40.0 } else { u[0] / sd };
        let num = normal_pdf(a) - normal_pdf(b);
        return (p, vec![sd * num / p]);
    }
    let mut fk = vec![0.0; d];
    for k in 0..d {
        let vk = cov[k][k].max(1e-16);
        let sk = vk.sqrt();
        let eval_marg = |x: f64| -> f64 {
            if x <= -INF_BOUND * 0.5 || x >= INF_BOUND * 0.5 {
                return 0.0;
            }
            let phi_x = normal_pdf(x / sk) / sk;
            if phi_x <= 1e-300 {
                return 0.0;
            }
            let mut l_sub = Vec::with_capacity(d - 1);
            let mut u_sub = Vec::with_capacity(d - 1);
            let mut v_sub = vec![vec![0.0; d - 1]; d - 1];
            let others: Vec<usize> = (0..d).filter(|&j| j != k).collect();
            for (ii, &oi) in others.iter().enumerate() {
                let mu_i = (cov[oi][k] / vk) * x;
                l_sub.push(if l[oi] <= -INF_BOUND * 0.5 { -INF_BOUND } else { l[oi] - mu_i });
                u_sub.push(if u[oi] >= INF_BOUND * 0.5 { INF_BOUND } else { u[oi] - mu_i });
                for (jj, &oj) in others.iter().enumerate() {
                    v_sub[ii][jj] = cov[oi][oj] - cov[oi][k] * cov[k][oj] / vk;
                }
            }
            phi_x * mvnormal_rect(&l_sub, &u_sub, &v_sub, tri_pts, int_pts)
        };
        fk[k] = eval_marg(l[k]) - eval_marg(u[k]);
    }
    let mut means = vec![0.0; d];
    for i in 0..d {
        let mut s = 0.0;
        for k in 0..d {
            s += cov[i][k] * fk[k];
        }
        means[i] = s / p;
    }
    (p, means)
}

// ---------------------------------------------------------------------------
// 2. Model specification types
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ErmCmdKind {
    Eregress,
    XtEregress,
    Eintreg,
    XtEintreg,
    Eprobit,
    XtEprobit,
    Eoprobit,
    XtEoprobit,
}

impl ErmCmdKind {
    pub fn as_str(self) -> &'static str {
        match self {
            ErmCmdKind::Eregress => "eregress",
            ErmCmdKind::XtEregress => "xteregress",
            ErmCmdKind::Eintreg => "eintreg",
            ErmCmdKind::XtEintreg => "xteintreg",
            ErmCmdKind::Eprobit => "eprobit",
            ErmCmdKind::XtEprobit => "xteprobit",
            ErmCmdKind::Eoprobit => "eoprobit",
            ErmCmdKind::XtEoprobit => "xteoprobit",
        }
    }

    pub fn title(self) -> &'static str {
        match self {
            ErmCmdKind::Eregress | ErmCmdKind::XtEregress => "Extended linear regression",
            ErmCmdKind::Eintreg | ErmCmdKind::XtEintreg => "Extended interval regression",
            ErmCmdKind::Eprobit | ErmCmdKind::XtEprobit => "Extended probit regression",
            ErmCmdKind::Eoprobit | ErmCmdKind::XtEoprobit => "Extended ordered probit regression",
        }
    }

    pub fn is_xt(self) -> bool {
        matches!(
            self,
            ErmCmdKind::XtEregress
                | ErmCmdKind::XtEintreg
                | ErmCmdKind::XtEprobit
                | ErmCmdKind::XtEoprobit
        )
    }

    pub fn is_linear(self) -> bool {
        matches!(self, ErmCmdKind::Eregress | ErmCmdKind::XtEregress)
    }

    pub fn is_intreg(self) -> bool {
        matches!(self, ErmCmdKind::Eintreg | ErmCmdKind::XtEintreg)
    }

    pub fn is_probit(self) -> bool {
        matches!(self, ErmCmdKind::Eprobit | ErmCmdKind::XtEprobit)
    }

    pub fn is_oprobit(self) -> bool {
        matches!(self, ErmCmdKind::Eoprobit | ErmCmdKind::XtEoprobit)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ErmEqKind {
    Linear,
    Interval,
    Probit,
    Oprobit,
    TobitSelect,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum ErmEqRole {
    Main,
    Endogenous {
        nomain: bool,
        povariance: bool,
        pocorrelation: bool,
    },
    Entreat {
        nomain: bool,
        nointeract: bool,
        nocutsinteract: bool,
        povariance: bool,
        pocorrelation: bool,
    },
    Select,
    TobitSelect {
        ll: Option<BoundSpec>,
        ul: Option<BoundSpec>,
        main: bool,
    },
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum BoundSpec {
    Const(f64),
    Col(usize, String),
}

impl BoundSpec {
    pub fn eval(&self, ds: &Dataset, row: usize, overrides: Option<&HashMap<usize, f64>>) -> Option<f64> {
        match self {
            BoundSpec::Const(v) => Some(*v),
            BoundSpec::Col(col, _) => overrides
                .and_then(|m| m.get(col).copied())
                .or_else(|| ds.rows.get(row)?.get(*col)?.as_number()),
        }
    }

    pub fn remap_cols(&mut self, remap: &HashMap<usize, usize>) {
        if let BoundSpec::Col(col, _) = self {
            if let Some(&nc) = remap.get(col) {
                *col = nc;
            }
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum ErmTerm {
    Const,
    Var(usize),
    Ind { col: usize, level: f64 },
    Prod(Vec<ErmTerm>),
}

impl ErmTerm {
    pub fn eval(
        &self,
        ds: &Dataset,
        row: usize,
        overrides: Option<&HashMap<usize, f64>>,
    ) -> Option<f64> {
        let get_num = |col: usize| -> Option<f64> {
            overrides
                .and_then(|m| m.get(&col).copied())
                .or_else(|| ds.rows.get(row)?.get(col)?.as_number())
        };
        match self {
            ErmTerm::Const => Some(1.0),
            ErmTerm::Var(col) => get_num(*col),
            ErmTerm::Ind { col, level } => {
                let v = get_num(*col)?;
                Some(if (v - *level).abs() < 1e-9 { 1.0 } else { 0.0 })
            }
            ErmTerm::Prod(parts) => {
                let mut prod = 1.0;
                for p in parts {
                    prod *= p.eval(ds, row, overrides)?;
                }
                Some(prod)
            }
        }
    }

    pub fn references_col(&self, col: usize) -> bool {
        match self {
            ErmTerm::Const => false,
            ErmTerm::Var(c) | ErmTerm::Ind { col: c, .. } => *c == col,
            ErmTerm::Prod(parts) => parts.iter().any(|p| p.references_col(col)),
        }
    }

    pub fn collect_cols(&self, out: &mut Vec<usize>) {
        match self {
            ErmTerm::Const => {}
            ErmTerm::Var(c) | ErmTerm::Ind { col: c, .. } => {
                if !out.contains(c) {
                    out.push(*c);
                }
            }
            ErmTerm::Prod(parts) => {
                for p in parts {
                    p.collect_cols(out);
                }
            }
        }
    }

    pub fn remap_cols(&mut self, remap: &HashMap<usize, usize>) {
        match self {
            ErmTerm::Const => {}
            ErmTerm::Var(c) | ErmTerm::Ind { col: c, .. } => {
                if let Some(&nc) = remap.get(c) {
                    *c = nc;
                }
            }
            ErmTerm::Prod(parts) => {
                for p in parts {
                    p.remap_cols(remap);
                }
            }
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ErmParamDisplay {
    pub eq_name: String,
    pub coef_name: String,
    pub group_header: Option<String>,
    pub row_label: String,
    pub is_slope: bool,
    pub is_cons: bool,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ErmEqSpec {
    pub name: String,
    pub depvar_col: usize,
    pub depvar_u_col: Option<usize>, // For eintreg
    pub depvar_u_name: Option<String>,
    pub kind: ErmEqKind,
    pub role: ErmEqRole,
    pub terms: Vec<ErmTerm>,
    pub term_displays: Vec<ErmParamDisplay>,
    pub offset_col: Option<usize>,
    pub offset_name: Option<String>,
    pub has_re: bool,
    /// Ordered categories for Probit (2 values) or Oprobit (>= 2 values).
    pub categories: Vec<f64>,
    /// Treatment interaction cutpoint levels (only for main `eoprobit` with `!nointeract && !nocutsinteract`).
    pub cut_treat_col: Option<usize>,
    pub cut_treat_levels: Vec<f64>,
    pub cut_treat_name: Option<String>,
    /// Index of equation's parameter block in `theta`
    pub coef_start: usize,
    pub coef_len: usize,
    /// Index of cutpoint block in `theta` (ordered probit only)
    pub cut_start: usize,
    pub cut_len: usize,
    /// Number of cutpoints per regime (for oprobit = categories.len() - 1)
    pub n_cuts_per_regime: usize,
    /// Raw RHS column indices (used for triangularization checks)
    pub rhs_cols: Vec<usize>,
    /// True when any user linear constraint touches `cut2+`, switching from incremental
    /// `cut1 + sum(exp(d_k))` to direct ascending cutpoint parameters.
    #[serde(default)]
    pub direct_cuts: bool,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ErmTreatmentInfo {
    pub name: String,
    pub col: usize,
    pub levels: Vec<f64>,
    pub eq_idx: Option<usize>, // Index into `equations` if entreat
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ErmPoFactor {
    pub col: usize,
    pub name: String,
    pub levels: Vec<f64>,
    pub varies_var: bool,
    pub varies_corr: bool,
}

#[derive(Debug, Clone)]
pub enum ErmVceSpec {
    Oim,
    Opg,
    Robust,
    Cluster(String),
}

#[derive(Debug, Clone)]
pub struct ErmFitOptions {
    pub vce: ErmVceSpec,
    pub level: f64,
    pub tri_pts: usize,
    pub int_pts: usize,
    pub re_pts: usize,
    pub re_method: String, // "mvaghermite" or "ghermite"
    pub max_iter: usize,
    pub log: bool,
    pub constraints: Vec<ErmLinearConstraint>,
    pub panel_col: Option<usize>,
    pub panel_name: Option<String>,
    pub collinear: bool,
    pub cmdline: String,
}

#[derive(Debug, Clone)]
pub struct ErmLinearConstraint {
    /// `(param_user_idx, coeff)` pairs for `sum c_j * b_j = rhs`.
    pub coeffs: Vec<(usize, f64)>,
    pub rhs: f64,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ErmUserParamMeta {
    pub eq_name: String,
    pub coef_name: String,
    pub is_var: bool,
    pub is_corr: bool,
    pub is_slope: bool,
    pub label_lines: Vec<String>,
    pub group_header: Option<String>,
    pub row_label: String,
    #[serde(default)]
    pub is_omitted: bool,
}

#[derive(Debug, Clone)]
pub struct ErmFittedModel {
    pub cmd: ErmCmdKind,
    pub cmdline: String,
    pub equations: Vec<ErmEqSpec>, // aux_eqs in topological order, then main eq last
    pub main_idx: usize,
    pub treatment: Option<ErmTreatmentInfo>,
    pub po_factors: Vec<ErmPoFactor>,
    pub po_var_combos: Vec<Vec<f64>>, // distinct combos for variance
    pub po_corr_combos: Vec<Vec<f64>>, // distinct combos for correlations
    pub re_eqs: Vec<usize>, // indices into `equations` that carry random effects
    pub theta: Vec<f64>,
    pub v_theta: Vec<Vec<f64>>,
    pub v_oim_theta: Vec<Vec<f64>>,
    pub b: Vec<f64>,
    pub v: Vec<Vec<f64>>,
    pub v_modelbased: Vec<Vec<f64>>,
    pub obs_scores_theta: Vec<Vec<f64>>, // aligned with `sample_rows`
    pub panel_scores_theta: Vec<Vec<f64>>, // aligned with `panels` (for xt*)
    pub user_meta: Vec<ErmUserParamMeta>,
    pub sample_mask: Vec<bool>,
    pub sample_rows: Vec<usize>,
    pub panel_name: Option<String>,
    pub panels: Vec<Vec<usize>>, // indices into `sample_rows`
    pub cluster_name: Option<String>,
    pub n_clust: Option<usize>,
    pub n_obs: usize,
    pub n_selected: Option<usize>,
    pub n_nonselected: Option<usize>,
    pub n_uncens: Option<usize>,
    pub n_left: Option<usize>,
    pub n_right: Option<usize>,
    pub n_int: Option<usize>,
    pub ll: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_model: f64,
    pub rank: usize,
    pub ic: usize,
    pub converged: bool,
    pub vce_name: String,
    pub vcetype_label: String,
    pub tri_pts: usize,
    pub int_pts: usize,
    pub re_pts: usize,
    pub re_method: String,
    pub level: f64,
    pub tsel_ll: Option<String>,
    pub tsel_ul: Option<String>,
    // Parameter index layout in `theta`:
    pub sigma_start: usize,
    pub corr_start: usize,
    pub re_sigma_start: usize,
    pub re_corr_start: usize,
    /// Mapping from aux eq index to its fixed `n_po_var` / `n_po_corr` lookup
    pub aux_sigma_idx: Vec<Option<usize>>,
    pub main_sigma_idx: Vec<usize>, // indexed by po_var combo index
    pub shared_corr_count: usize,
    pub main_corr_per_combo: usize,
    /// Equation indices for any discrete equations that belong to `main_eq` RHS conditioning
    pub main_cond_aux: Vec<usize>,
    /// Pre-captured value labels for outcome / treatment variables (used in formatting)
    pub value_label_maps: HashMap<String, HashMap<i64, String>>,
    /// Per-observation cluster IDs (into 0..n_clust) when clustered
    pub obs_cluster_ids: Option<Vec<usize>>,
    /// Per-sample-row panel ID (into 0..panels.len())
    pub obs_panel_ids: Option<Vec<usize>>,
    /// Estimation weights aligned with `sample_rows`
    pub obs_weights: Vec<f64>,
    pub wtype: Option<String>,
    pub wexp: Option<String>,
    pub ilog: Vec<f64>,
    pub grad_user: Vec<f64>,
    /// Linear constraint matrix `[C | r]` stored row-major `(nrows, ncols, data)` where `ncols = n_user + 1`
    pub cns_mat: Option<(usize, usize, Vec<f64>)>,
    /// Mapping from column index at fit time to canonical variable name (for `.ster` rebinding)
    pub var_col_names: HashMap<usize, String>,
    /// Collinearity omission notes printed above the estimation table
    pub collin_notes: Vec<String>,
}

/// TOML-safe serialized representation of `ErmFittedModel` for `.ster` files.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct SterErm {
    pub cmd: ErmCmdKind,
    pub cmdline: String,
    pub equations: Vec<ErmEqSpec>,
    pub main_idx: usize,
    pub treatment: Option<ErmTreatmentInfo>,
    pub po_factors: Vec<ErmPoFactor>,
    pub po_var_combos: Vec<Vec<f64>>,
    pub po_corr_combos: Vec<Vec<f64>>,
    pub re_eqs: Vec<usize>,
    pub theta: Vec<f64>,
    pub v_theta: Vec<Vec<f64>>,
    pub v_oim_theta: Vec<Vec<f64>>,
    pub b: Vec<f64>,
    pub v: Vec<Vec<f64>>,
    pub v_modelbased: Vec<Vec<f64>>,
    pub obs_scores_theta: Vec<Vec<f64>>,
    pub panel_scores_theta: Vec<Vec<f64>>,
    pub user_meta: Vec<ErmUserParamMeta>,
    pub sample_rows: Vec<usize>,
    pub panel_name: Option<String>,
    pub panels: Vec<Vec<usize>>,
    pub cluster_name: Option<String>,
    pub n_clust: Option<usize>,
    pub n_obs: usize,
    pub n_selected: Option<usize>,
    pub n_nonselected: Option<usize>,
    pub n_uncens: Option<usize>,
    pub n_left: Option<usize>,
    pub n_right: Option<usize>,
    pub n_int: Option<usize>,
    pub ll: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_model: f64,
    pub rank: usize,
    pub ic: usize,
    pub converged: bool,
    pub vce_name: String,
    pub vcetype_label: String,
    pub tri_pts: usize,
    pub int_pts: usize,
    pub re_pts: usize,
    pub re_method: String,
    pub level: f64,
    pub tsel_ll: Option<String>,
    pub tsel_ul: Option<String>,
    pub sigma_start: usize,
    pub corr_start: usize,
    pub re_sigma_start: usize,
    pub re_corr_start: usize,
    pub aux_sigma_idx: Vec<i64>,
    pub main_sigma_idx: Vec<i64>,
    pub shared_corr_count: usize,
    pub main_corr_per_combo: usize,
    pub main_cond_aux: Vec<usize>,
    pub value_label_maps: Vec<(String, Vec<(i64, String)>)>,
    pub obs_cluster_ids: Option<Vec<usize>>,
    pub obs_panel_ids: Option<Vec<usize>>,
    pub obs_weights: Vec<f64>,
    pub wtype: Option<String>,
    pub wexp: Option<String>,
    pub ilog: Vec<f64>,
    pub grad_user: Vec<f64>,
    pub cns_mat: Option<(usize, usize, Vec<f64>)>,
    #[serde(default)]
    pub var_col_names: Vec<(usize, String)>,
    #[serde(default)]
    pub collin_notes: Vec<String>,
}

impl From<&ErmFittedModel> for SterErm {
    fn from(m: &ErmFittedModel) -> Self {
        let mut vl: Vec<(String, Vec<(i64, String)>)> = m
            .value_label_maps
            .iter()
            .map(|(k, map)| {
                let mut entries: Vec<(i64, String)> =
                    map.iter().map(|(&code, lbl)| (code, lbl.clone())).collect();
                entries.sort_by_key(|(code, _)| *code);
                (k.clone(), entries)
            })
            .collect();
        vl.sort_by(|a, b| a.0.cmp(&b.0));
        let mut var_col_names: Vec<(usize, String)> = m
            .var_col_names
            .iter()
            .map(|(&c, name)| (c, name.clone()))
            .collect();
        var_col_names.sort_by_key(|(c, _)| *c);
        Self {
            cmd: m.cmd,
            cmdline: m.cmdline.clone(),
            equations: m.equations.clone(),
            main_idx: m.main_idx,
            treatment: m.treatment.clone(),
            po_factors: m.po_factors.clone(),
            po_var_combos: m.po_var_combos.clone(),
            po_corr_combos: m.po_corr_combos.clone(),
            re_eqs: m.re_eqs.clone(),
            theta: m.theta.clone(),
            v_theta: m.v_theta.clone(),
            v_oim_theta: m.v_oim_theta.clone(),
            b: m.b.clone(),
            v: m.v.clone(),
            v_modelbased: m.v_modelbased.clone(),
            obs_scores_theta: m.obs_scores_theta.clone(),
            panel_scores_theta: m.panel_scores_theta.clone(),
            user_meta: m.user_meta.clone(),
            sample_rows: m.sample_rows.clone(),
            panel_name: m.panel_name.clone(),
            panels: m.panels.clone(),
            cluster_name: m.cluster_name.clone(),
            n_clust: m.n_clust,
            n_obs: m.n_obs,
            n_selected: m.n_selected,
            n_nonselected: m.n_nonselected,
            n_uncens: m.n_uncens,
            n_left: m.n_left,
            n_right: m.n_right,
            n_int: m.n_int,
            ll: m.ll,
            chi2: m.chi2,
            df_m: m.df_m,
            p_model: m.p_model,
            rank: m.rank,
            ic: m.ic,
            converged: m.converged,
            vce_name: m.vce_name.clone(),
            vcetype_label: m.vcetype_label.clone(),
            tri_pts: m.tri_pts,
            int_pts: m.int_pts,
            re_pts: m.re_pts,
            re_method: m.re_method.clone(),
            level: m.level,
            tsel_ll: m.tsel_ll.clone(),
            tsel_ul: m.tsel_ul.clone(),
            sigma_start: m.sigma_start,
            corr_start: m.corr_start,
            re_sigma_start: m.re_sigma_start,
            re_corr_start: m.re_corr_start,
            aux_sigma_idx: m
                .aux_sigma_idx
                .iter()
                .map(|o| o.map(|i| i as i64).unwrap_or(-1))
                .collect(),
            main_sigma_idx: m
                .main_sigma_idx
                .iter()
                .map(|&i| if i == usize::MAX { -1 } else { i as i64 })
                .collect(),
            shared_corr_count: m.shared_corr_count,
            main_corr_per_combo: m.main_corr_per_combo,
            main_cond_aux: m.main_cond_aux.clone(),
            value_label_maps: vl,
            obs_cluster_ids: m.obs_cluster_ids.clone(),
            obs_panel_ids: m.obs_panel_ids.clone(),
            obs_weights: m.obs_weights.clone(),
            wtype: m.wtype.clone(),
            wexp: m.wexp.clone(),
            ilog: m.ilog.clone(),
            grad_user: m.grad_user.clone(),
            cns_mat: m.cns_mat.clone(),
            var_col_names,
            collin_notes: m.collin_notes.clone(),
        }
    }
}

impl From<SterErm> for ErmFittedModel {
    fn from(s: SterErm) -> Self {
        let value_label_maps: HashMap<String, HashMap<i64, String>> = s
            .value_label_maps
            .into_iter()
            .map(|(k, entries)| (k, entries.into_iter().collect()))
            .collect();
        let var_col_names: HashMap<usize, String> = s.var_col_names.into_iter().collect();
        // Per Stata [R] estimates use, e(sample) and sample-aligned state are cleared when restoring from disk.
        // Keep `panels` intact so xt* replay headers still display group counts and min/avg/max.
        Self {
            cmd: s.cmd,
            cmdline: s.cmdline,
            equations: s.equations,
            main_idx: s.main_idx,
            treatment: s.treatment,
            po_factors: s.po_factors,
            po_var_combos: s.po_var_combos,
            po_corr_combos: s.po_corr_combos,
            re_eqs: s.re_eqs,
            theta: s.theta,
            v_theta: s.v_theta,
            v_oim_theta: s.v_oim_theta,
            b: s.b,
            v: s.v,
            v_modelbased: s.v_modelbased,
            obs_scores_theta: Vec::new(),
            panel_scores_theta: Vec::new(),
            user_meta: s.user_meta,
            sample_mask: Vec::new(),
            sample_rows: Vec::new(),
            panel_name: s.panel_name,
            panels: s.panels,
            cluster_name: s.cluster_name,
            n_clust: s.n_clust,
            n_obs: s.n_obs,
            n_selected: s.n_selected,
            n_nonselected: s.n_nonselected,
            n_uncens: s.n_uncens,
            n_left: s.n_left,
            n_right: s.n_right,
            n_int: s.n_int,
            ll: s.ll,
            chi2: s.chi2,
            df_m: s.df_m,
            p_model: s.p_model,
            rank: s.rank,
            ic: s.ic,
            converged: s.converged,
            vce_name: s.vce_name,
            vcetype_label: s.vcetype_label,
            tri_pts: s.tri_pts,
            int_pts: s.int_pts,
            re_pts: s.re_pts,
            re_method: s.re_method,
            level: s.level,
            tsel_ll: s.tsel_ll,
            tsel_ul: s.tsel_ul,
            sigma_start: s.sigma_start,
            corr_start: s.corr_start,
            re_sigma_start: s.re_sigma_start,
            re_corr_start: s.re_corr_start,
            aux_sigma_idx: s
                .aux_sigma_idx
                .into_iter()
                .map(|i| if i < 0 { None } else { Some(i as usize) })
                .collect(),
            main_sigma_idx: s
                .main_sigma_idx
                .into_iter()
                .map(|i| if i < 0 { usize::MAX } else { i as usize })
                .collect(),
            shared_corr_count: s.shared_corr_count,
            main_corr_per_combo: s.main_corr_per_combo,
            main_cond_aux: s.main_cond_aux,
            value_label_maps,
            obs_cluster_ids: None,
            obs_panel_ids: None,
            obs_weights: Vec::new(),
            wtype: s.wtype,
            wexp: s.wexp,
            ilog: s.ilog,
            grad_user: s.grad_user,
            cns_mat: s.cns_mat,
            var_col_names,
            collin_notes: s.collin_notes,
        }
    }
}

// ---------------------------------------------------------------------------
// 3. Triangularization check (Kahn's algorithm)
// ---------------------------------------------------------------------------

/// Verify that `aux_eqs` plus `main_eq` form a recursive triangular system.
/// Returns a topologically sorted permutation of `0..aux_eqs.len()` on success,
/// or Stata error `r(459)` on any cycle or reference to the main dependent variable.
pub fn triangularize_equations(
    aux_dep_cols: &[usize],
    aux_rhs_cols: &[Vec<usize>],
    main_dep_cols: &[usize],
) -> Result<Vec<usize>, String> {
    let err = || {
        rc_err(
            459,
            "endogenous variables do not form a triangular system\n    The problem may be fixable. See triangularizing the system.",
        )
    };
    let n = aux_dep_cols.len();
    // Main outcome(s) cannot appear as an auxiliary depvar or in any auxiliary equation RHS.
    for &c in aux_dep_cols {
        if main_dep_cols.contains(&c) {
            return Err(err());
        }
    }
    for rhs in aux_rhs_cols {
        if main_dep_cols.iter().any(|mc| rhs.contains(mc)) {
            return Err(err());
        }
    }
    let mut dep_to_idx: HashMap<usize, usize> = HashMap::new();
    for (i, &c) in aux_dep_cols.iter().enumerate() {
        if dep_to_idx.insert(c, i).is_some() {
            return Err(rc_err(
                198,
                "duplicate endogenous/auxiliary dependent variable",
            ));
        }
    }
    let mut indeg = vec![0usize; n];
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, rhs) in aux_rhs_cols.iter().enumerate() {
        let mut seen = Vec::new();
        for &rc in rhs {
            if let Some(&dep_i) = dep_to_idx.get(&rc) {
                if dep_i == i {
                    return Err(err());
                }
                if !seen.contains(&dep_i) {
                    seen.push(dep_i);
                    adj[dep_i].push(i);
                    indeg[i] += 1;
                }
            }
        }
    }
    let mut q: VecDeque<usize> = VecDeque::new();
    for (i, &d) in indeg.iter().enumerate() {
        if d == 0 {
            q.push_back(i);
        }
    }
    let mut order = Vec::with_capacity(n);
    while let Some(u) = q.pop_front() {
        order.push(u);
        for &v in &adj[u] {
            indeg[v] -= 1;
            if indeg[v] == 0 {
                q.push_back(v);
            }
        }
    }
    if order.len() != n {
        return Err(err());
    }
    Ok(order)
}

// ---------------------------------------------------------------------------
// 4. Covariance unpacking from unconstrained theta
// ---------------------------------------------------------------------------

/// Build strictly positive-definite correlation matrix `R` from row-normalized
/// unconstrained lower-triangular entries `raw`.
/// `raw` has length `d * (d - 1) / 2` in row-major strictly-lower order:
/// row 1 has `[a_{1,0}]`, row 2 has `[a_{2,0}, a_{2,1}]`, etc.
fn corr_from_raw(d: usize, raw: &[f64]) -> Vec<Vec<f64>> {
    let mut l = vec![vec![0.0; d]; d];
    if d == 0 {
        return l;
    }
    l[0][0] = 1.0;
    let mut pos = 0;
    for (i, row_l) in l.iter_mut().enumerate().skip(1) {
        let mut sq = 1.0;
        for cell in row_l.iter_mut().take(i) {
            let v = raw[pos].clamp(-20.0, 20.0);
            pos += 1;
            *cell = v;
            sq += v * v;
        }
        let inv_n = 1.0 / sq.sqrt();
        for cell in row_l.iter_mut().take(i) {
            *cell *= inv_n;
        }
        row_l[i] = inv_n;
    }
    let mut r = vec![vec![0.0; d]; d];
    for i in 0..d {
        for j in 0..=i {
            let mut s = 0.0;
            for (li, lj) in l[i].iter().zip(l[j].iter()).take(j + 1) {
                s += li * lj;
            }
            r[i][j] = s;
            r[j][i] = s;
        }
    }
    r
}

/// Inverse map: given a PD correlation matrix `R`, recover row-normalized
/// unconstrained lower-triangular entries `raw`.
fn raw_from_corr(r: &[Vec<f64>]) -> Vec<f64> {
    let d = r.len();
    let mut raw = Vec::with_capacity(d * d.saturating_sub(1) / 2);
    if d <= 1 {
        return raw;
    }
    // Ensure strict PD by slight ridge if needed.
    let mut r_pd = r.to_vec();
    let l = cholesky_lower_mat(&r_pd).unwrap_or_else(|| {
        for (i, row) in r_pd.iter_mut().enumerate().take(d) {
            for (j, cell) in row.iter_mut().enumerate().take(d) {
                if i != j {
                    *cell *= 0.8;
                }
            }
        }
        cholesky_lower_mat(&r_pd).unwrap_or_else(|| {
            let mut id = vec![vec![0.0; d]; d];
            for (i, row) in id.iter_mut().enumerate().take(d) {
                row[i] = 1.0;
            }
            id
        })
    });
    for (i, row_l) in l.iter().enumerate().skip(1) {
        let diag = row_l[i].max(1e-6);
        for &lv in row_l.iter().take(i) {
            raw.push((lv / diag).clamp(-8.0, 8.0));
        }
    }
    raw
}

/// Compute `Sigma` (n_eq x n_eq) for a specific `(var_regime, corr_regime)`.
#[allow(clippy::too_many_arguments)]
pub fn build_sigma_for_regime(
    model_eq_count: usize,
    aux_sigma_idx: &[Option<usize>],
    main_sigma_idx: &[usize],
    sigma_start: usize,
    corr_start: usize,
    shared_corr_count: usize,
    main_corr_per_combo: usize,
    theta: &[f64],
    var_regime: usize,
    corr_regime: usize,
) -> Vec<Vec<f64>> {
    let d = model_eq_count;
    let mut sds = vec![1.0; d];
    for (i, opt_idx) in aux_sigma_idx.iter().enumerate() {
        if let Some(si) = opt_idx {
            sds[i] = theta[sigma_start + *si].clamp(-12.0, 12.0).exp();
        }
    }
    let m_si = main_sigma_idx[var_regime.min(main_sigma_idx.len().saturating_sub(1))];
    if m_si != usize::MAX {
        sds[d - 1] = theta[sigma_start + m_si].clamp(-12.0, 12.0).exp();
    }
    let mut raw = Vec::with_capacity(d * d.saturating_sub(1) / 2);
    for k in 0..shared_corr_count {
        raw.push(theta[corr_start + k]);
    }
    if main_corr_per_combo > 0 {
        let off = corr_start + shared_corr_count + corr_regime * main_corr_per_combo;
        for k in 0..main_corr_per_combo {
            raw.push(theta[off + k]);
        }
    }
    let r = corr_from_raw(d, &raw);
    let mut cov = vec![vec![0.0; d]; d];
    for i in 0..d {
        for j in 0..d {
            cov[i][j] = sds[i] * sds[j] * r[i][j];
        }
    }
    cov
}

/// Compute `Sigma_u` (q x q) for random effects equations.
pub fn build_re_sigma(q: usize, re_sigma_start: usize, re_corr_start: usize, theta: &[f64]) -> Vec<Vec<f64>> {
    if q == 0 {
        return Vec::new();
    }
    let mut sds = Vec::with_capacity(q);
    for i in 0..q {
        sds.push(theta[re_sigma_start + i].clamp(-12.0, 12.0).exp());
    }
    let n_c = q * (q - 1) / 2;
    let raw = &theta[re_corr_start..re_corr_start + n_c];
    let r = corr_from_raw(q, raw);
    let mut cov = vec![vec![0.0; q]; q];
    for i in 0..q {
        for j in 0..q {
            cov[i][j] = sds[i] * sds[j] * r[i][j];
        }
    }
    cov
}

// ---------------------------------------------------------------------------
// 5. Internal fast dataset cache & per-observation likelihood evaluation
// ---------------------------------------------------------------------------

struct ErmCache {
    n_eq: usize,
    main_idx: usize,
    eq_kinds: Vec<ErmEqKind>,
    /// `x_mats[eq_idx][s_idx]` = design vector for sample row `s_idx`
    x_mats: Vec<Vec<Vec<f64>>>,
    /// `offsets[eq_idx][s_idx]`
    offsets: Vec<Vec<f64>>,
    /// `y_vals[eq_idx][s_idx]` = observed value (or lower bound for interval)
    y_vals: Vec<Vec<f64>>,
    /// `yu_vals[s_idx]` = upper bound for main eq if interval
    yu_vals: Vec<f64>,
    /// `y_cats[eq_idx][s_idx]` = category index (0..K-1) for probit/oprobit
    y_cats: Vec<Vec<usize>>,
    /// `selected[s_idx]`
    selected: Vec<bool>,
    /// `tobit_cens[s_idx]`: 0 = uncensored, -1 = left, +1 = right
    tobit_cens: Vec<i8>,
    /// `tobit_ll[s_idx]`, `tobit_ul[s_idx]`
    tobit_ll: Vec<f64>,
    tobit_ul: Vec<f64>,
    /// `main_cens[s_idx]` for interval main eq: 0=uncens, -1=left, +1=right, 2=interval
    main_cens: Vec<i8>,
    /// `var_regime[s_idx]`, `corr_regime[s_idx]`
    var_regime: Vec<usize>,
    corr_regime: Vec<usize>,
    /// `cut_regime[s_idx]` for main oprobit with treatment-interacted cutpoints
    cut_regime: Vec<usize>,
    /// Observation weights
    weights: Vec<f64>,
    /// Panels: each panel is list of `s_idx`
    panels: Vec<Vec<usize>>,
    re_eqs: Vec<usize>,
    all_linear_panel: bool,
    // Layout copies
    coef_starts: Vec<usize>,
    cut_starts: Vec<usize>,
    cut_lens: Vec<usize>,
    n_cuts_per_regime: Vec<usize>,
    direct_cuts: Vec<bool>,
    sigma_start: usize,
    corr_start: usize,
    shared_corr_count: usize,
    main_corr_per_combo: usize,
    aux_sigma_idx: Vec<Option<usize>>,
    main_sigma_idx: Vec<usize>,
    re_sigma_start: usize,
    re_corr_start: usize,
    n_var_regimes: usize,
    n_corr_regimes: usize,
    tri_pts: usize,
    int_pts: usize,
    re_nodes: Vec<f64>,
    re_log_w: Vec<f64>,
    re_method_adaptive: bool,
}

type PanelModeCache = Vec<(Vec<f64>, Vec<Vec<f64>>)>;

impl ErmCache {
    fn build_all_cuts(&self, theta: &[f64]) -> Option<Vec<Vec<Vec<f64>>>> {
        let mut all = Vec::with_capacity(self.n_eq);
        for eq_i in 0..self.n_eq {
            let nc = self.n_cuts_per_regime[eq_i];
            if nc == 0 {
                all.push(Vec::new());
                continue;
            }
            let n_reg = self.cut_lens[eq_i] / nc;
            let mut regs = Vec::with_capacity(n_reg);
            for reg in 0..n_reg {
                let cuts = self.cutpoints(eq_i, reg, theta);
                if self.direct_cuts[eq_i] {
                    for k in 1..cuts.len() {
                        if !cuts[k].is_finite()
                            || !cuts[k - 1].is_finite()
                            || cuts[k] <= cuts[k - 1] + 1e-9
                        {
                            return None;
                        }
                    }
                }
                regs.push(cuts);
            }
            all.push(regs);
        }
        Some(all)
    }

    fn cutpoints(&self, eq_i: usize, regime: usize, theta: &[f64]) -> Vec<f64> {
        let nc = self.n_cuts_per_regime[eq_i];
        let start = self.cut_starts[eq_i] + regime * nc;
        let mut cuts = Vec::with_capacity(nc);
        if nc == 0 {
            return cuts;
        }
        if self.direct_cuts[eq_i] {
            cuts.extend_from_slice(&theta[start..start + nc]);
            return cuts;
        }
        let mut cur = theta[start];
        cuts.push(cur);
        for k in 1..nc {
            cur += theta[start + k].clamp(-12.0, 12.0).exp();
            cuts.push(cur);
        }
        cuts
    }

    fn obs_xb(&self, eq_i: usize, s_idx: usize, theta: &[f64]) -> f64 {
        let cs = self.coef_starts[eq_i];
        let x = &self.x_mats[eq_i][s_idx];
        let mut mu = self.offsets[eq_i][s_idx];
        for (j, &xv) in x.iter().enumerate() {
            mu += xv * theta[cs + j];
        }
        mu
    }

    /// Evaluate log-likelihood of a single sample observation `s_idx` conditional on RE vector `u_eq`
    /// (indexed by `eq_i`; pass `&[]` for cross-sectional models).
    fn eval_obs_ll(
        &self,
        s_idx: usize,
        theta: &[f64],
        sigmas: &[Vec<Vec<f64>>], // indexed by [var_regime * n_corr_regimes + corr_regime]
        cuts_cache: &[Vec<Vec<f64>>],
        xb_row: Option<&[f64]>,
        u_eq: &[f64],
    ) -> f64 {
        let d = self.n_eq;
        let vr = self.var_regime[s_idx];
        let cr = self.corr_regime[s_idx];
        let cov = &sigmas[vr * self.n_corr_regimes + cr];
        let is_sel = self.selected[s_idx];

        let mut c_idx = [0usize; 8];
        let mut c_res = [0.0f64; 8];
        let mut d_idx = [0usize; 8];
        let mut d_lo = [0.0f64; 8];
        let mut d_hi = [0.0f64; 8];
        let mut nc = 0usize;
        let mut nd = 0usize;
        let mut overflow = false;

        let mut c_idx_v = Vec::new();
        let mut c_res_v = Vec::new();
        let mut d_idx_v = Vec::new();
        let mut d_lo_v = Vec::new();
        let mut d_hi_v = Vec::new();

        for eq_i in 0..d {
            let is_main = eq_i == self.main_idx;
            if is_main && !is_sel {
                continue;
            }
            let u_i = if u_eq.is_empty() { 0.0 } else { u_eq[eq_i] };
            let mu = match xb_row {
                Some(row_xb) => row_xb[eq_i] + u_i,
                None => self.obs_xb(eq_i, s_idx, theta) + u_i,
            };
            match self.eq_kinds[eq_i] {
                ErmEqKind::Linear => {
                    let r = self.y_vals[eq_i][s_idx] - mu;
                    if d <= 8 {
                        c_idx[nc] = eq_i;
                        c_res[nc] = r;
                    } else {
                        c_idx_v.push(eq_i);
                        c_res_v.push(r);
                    }
                    nc += 1;
                }
                ErmEqKind::TobitSelect => {
                    let cens = self.tobit_cens[s_idx];
                    if cens == 0 {
                        let r = self.y_vals[eq_i][s_idx] - mu;
                        if d <= 8 {
                            c_idx[nc] = eq_i;
                            c_res[nc] = r;
                        } else {
                            c_idx_v.push(eq_i);
                            c_res_v.push(r);
                        }
                        nc += 1;
                    } else {
                        let (lo, hi) = if cens < 0 {
                            (-INF_BOUND, self.tobit_ll[s_idx] - mu)
                        } else {
                            (self.tobit_ul[s_idx] - mu, INF_BOUND)
                        };
                        if d <= 8 {
                            d_idx[nd] = eq_i;
                            d_lo[nd] = lo;
                            d_hi[nd] = hi;
                        } else {
                            d_idx_v.push(eq_i);
                            d_lo_v.push(lo);
                            d_hi_v.push(hi);
                        }
                        nd += 1;
                    }
                }
                ErmEqKind::Interval => {
                    let cens = self.main_cens[s_idx];
                    if cens == 0 {
                        let r = self.y_vals[eq_i][s_idx] - mu;
                        if d <= 8 {
                            c_idx[nc] = eq_i;
                            c_res[nc] = r;
                        } else {
                            c_idx_v.push(eq_i);
                            c_res_v.push(r);
                        }
                        nc += 1;
                    } else {
                        let (lo, hi) = if cens < 0 {
                            (-INF_BOUND, self.yu_vals[s_idx] - mu)
                        } else if cens > 0 && cens != 2 {
                            (self.y_vals[eq_i][s_idx] - mu, INF_BOUND)
                        } else {
                            (self.y_vals[eq_i][s_idx] - mu, self.yu_vals[s_idx] - mu)
                        };
                        if d <= 8 {
                            d_idx[nd] = eq_i;
                            d_lo[nd] = lo;
                            d_hi[nd] = hi;
                        } else {
                            d_idx_v.push(eq_i);
                            d_lo_v.push(lo);
                            d_hi_v.push(hi);
                        }
                        nd += 1;
                    }
                }
                ErmEqKind::Probit => {
                    let cat = self.y_cats[eq_i][s_idx];
                    let (lo, hi) = if cat == 0 { (-INF_BOUND, -mu) } else { (-mu, INF_BOUND) };
                    if d <= 8 {
                        d_idx[nd] = eq_i;
                        d_lo[nd] = lo;
                        d_hi[nd] = hi;
                    } else {
                        d_idx_v.push(eq_i);
                        d_lo_v.push(lo);
                        d_hi_v.push(hi);
                    }
                    nd += 1;
                }
                ErmEqKind::Oprobit => {
                    let cat = self.y_cats[eq_i][s_idx];
                    let reg = if is_main { self.cut_regime[s_idx] } else { 0 };
                    let cuts = &cuts_cache[eq_i][reg];
                    let n_cut = cuts.len();
                    let lo = if cat == 0 { -INF_BOUND } else { cuts[cat - 1] - mu };
                    let hi = if cat >= n_cut { INF_BOUND } else { cuts[cat] - mu };
                    if d <= 8 {
                        d_idx[nd] = eq_i;
                        d_lo[nd] = lo;
                        d_hi[nd] = hi;
                    } else {
                        d_idx_v.push(eq_i);
                        d_lo_v.push(lo);
                        d_hi_v.push(hi);
                    }
                    nd += 1;
                }
            }
        }
        if d > 8 {
            overflow = true;
        }
        let c_idx_s: &[usize] = if overflow { &c_idx_v } else { &c_idx[..nc] };
        let c_res_s: &[f64] = if overflow { &c_res_v } else { &c_res[..nc] };
        let d_idx_s: &[usize] = if overflow { &d_idx_v } else { &d_idx[..nd] };
        let d_lo_s: &[f64] = if overflow { &d_lo_v } else { &d_lo[..nd] };
        let d_hi_s: &[f64] = if overflow { &d_hi_v } else { &d_hi[..nd] };

        let mut ll = 0.0;
        if nc == 0 {
            if nd == 1 {
                let v = cov[d_idx_s[0]][d_idx_s[0]].max(1e-16);
                let sd = v.sqrt();
                let li = if d_lo_s[0] <= -INF_BOUND * 0.5 { -INF_BOUND } else { d_lo_s[0] / sd };
                let hi = if d_hi_s[0] >= INF_BOUND * 0.5 { INF_BOUND } else { d_hi_s[0] / sd };
                ll += ln_normal_rect(li, hi);
            } else if nd == 2 {
                let (i0, i1) = (d_idx_s[0], d_idx_s[1]);
                let sd0 = cov[i0][i0].max(1e-16).sqrt();
                let sd1 = cov[i1][i1].max(1e-16).sqrt();
                let l0 = if d_lo_s[0] <= -INF_BOUND * 0.5 { -40.0 } else { d_lo_s[0] / sd0 };
                let u0 = if d_hi_s[0] >= INF_BOUND * 0.5 { 40.0 } else { d_hi_s[0] / sd0 };
                let l1 = if d_lo_s[1] <= -INF_BOUND * 0.5 { -40.0 } else { d_lo_s[1] / sd1 };
                let u1 = if d_hi_s[1] >= INF_BOUND * 0.5 { 40.0 } else { d_hi_s[1] / sd1 };
                let rho = (cov[i0][i1] / (sd0 * sd1)).clamp(-1.0, 1.0);
                let p = bvnormal_rect(l0, u0, l1, u1, rho);
                ll += if p > 1e-300 { p.ln() } else { -700.0 };
            } else if nd == 3 {
                let mut sds = [0.0; 3];
                let mut ls = [0.0; 3];
                let mut us = [0.0; 3];
                let mut r = [[0.0; 3]; 3];
                for i in 0..3 {
                    let ii = d_idx_s[i];
                    sds[i] = cov[ii][ii].max(1e-16).sqrt();
                    ls[i] = if d_lo_s[i] <= -INF_BOUND * 0.5 { -40.0 } else { d_lo_s[i] / sds[i] };
                    us[i] = if d_hi_s[i] >= INF_BOUND * 0.5 { 40.0 } else { d_hi_s[i] / sds[i] };
                    r[i][i] = 1.0;
                }
                for i in 0..3 {
                    for j in (i + 1)..3 {
                        let c = (cov[d_idx_s[i]][d_idx_s[j]] / (sds[i] * sds[j])).clamp(-0.999999, 0.999999);
                        r[i][j] = c;
                        r[j][i] = c;
                    }
                }
                let p = tvnormal_rect(&ls, &us, &r, self.tri_pts);
                ll += if p > 1e-300 { p.ln() } else { -700.0 };
            } else if nd > 3 {
                let mut d_cov = vec![vec![0.0; nd]; nd];
                for i in 0..nd {
                    for j in 0..nd {
                        d_cov[i][j] = cov[d_idx_s[i]][d_idx_s[j]];
                    }
                }
                let p = mvnormal_rect(d_lo_s, d_hi_s, &d_cov, self.tri_pts, self.int_pts);
                ll += if p > 1e-300 { p.ln() } else { -700.0 };
            }
            return ll;
        }

        // Fast stack-allocated conditioning for nc == 1 (covers >90% of continuous-endog models!)
        if nc == 1 {
            let ci = c_idx_s[0];
            let v = cov[ci][ci];
            if v <= 1e-16 || !v.is_finite() {
                return -1e12;
            }
            let r0 = c_res_s[0];
            let lp_c = -0.5 * (LN_2PI + v.ln() + r0 * r0 / v);
            if nd == 0 {
                return lp_c;
            } else if nd == 1 {
                let di = d_idx_s[0];
                let c_dc = cov[di][ci];
                let mu_dc = c_dc * (r0 / v);
                let d_v = (cov[di][di] - c_dc * c_dc / v).max(1e-12);
                let sd = d_v.sqrt();
                let li = if d_lo_s[0] <= -INF_BOUND * 0.5 { -INF_BOUND } else { (d_lo_s[0] - mu_dc) / sd };
                let hi = if d_hi_s[0] >= INF_BOUND * 0.5 { INF_BOUND } else { (d_hi_s[0] - mu_dc) / sd };
                return lp_c + ln_normal_rect(li, hi);
            } else if nd == 2 {
                let (d0, d1) = (d_idx_s[0], d_idx_s[1]);
                let alpha = r0 / v;
                let (c0, c1) = (cov[d0][ci], cov[d1][ci]);
                let v0 = (cov[d0][d0] - c0 * c0 / v).max(1e-12);
                let v1 = (cov[d1][d1] - c1 * c1 / v).max(1e-12);
                let sd0 = v0.sqrt();
                let sd1 = v1.sqrt();
                let m0 = c0 * alpha;
                let m1 = c1 * alpha;
                let l0 = if d_lo_s[0] <= -INF_BOUND * 0.5 { -40.0 } else { (d_lo_s[0] - m0) / sd0 };
                let u0 = if d_hi_s[0] >= INF_BOUND * 0.5 { 40.0 } else { (d_hi_s[0] - m0) / sd0 };
                let l1 = if d_lo_s[1] <= -INF_BOUND * 0.5 { -40.0 } else { (d_lo_s[1] - m1) / sd1 };
                let u1 = if d_hi_s[1] >= INF_BOUND * 0.5 { 40.0 } else { (d_hi_s[1] - m1) / sd1 };
                let rho = ((cov[d0][d1] - c0 * c1 / v) / (sd0 * sd1)).clamp(-1.0, 1.0);
                let p = bvnormal_rect(l0, u0, l1, u1, rho);
                return lp_c + if p > 1e-300 { p.ln() } else { -700.0 };
            }
        }

        // Fast stack-allocated conditioning for nc == 2, nd == 0 (e.g., eregress + 1 continuous endog)
        if nc == 2 && nd == 0 {
            let (i0, i1) = (c_idx_s[0], c_idx_s[1]);
            let (a, b, c) = (cov[i0][i0], cov[i0][i1], cov[i1][i1]);
            let det = a * c - b * b;
            if det <= 1e-18 || !det.is_finite() {
                return -1e12;
            }
            let (r0, r1) = (c_res_s[0], c_res_s[1]);
            let quad = (c * r0 * r0 - 2.0 * b * r0 * r1 + a * r1 * r1) / det;
            return -0.5 * (2.0 * LN_2PI + det.ln() + quad);
        }

        // Partition covariance and condition D on C (general case).
        let mut c_cov = vec![vec![0.0; nc]; nc];
        for i in 0..nc {
            for j in 0..nc {
                c_cov[i][j] = cov[c_idx_s[i]][c_idx_s[j]];
            }
        }
        match mvn_log_pdf(c_res_s, &c_cov) {
            Some(lp) => ll += lp,
            None => return -1e12,
        }
        if nd > 0 {
            let c_inv = match invert_matrix(&c_cov) {
                Ok(inv) => inv,
                Err(_) => return -1e12,
            };
            let mut alpha = vec![0.0; nc];
            for i in 0..nc {
                let mut s = 0.0;
                for j in 0..nc {
                    s += c_inv[i][j] * c_res_s[j];
                }
                alpha[i] = s;
            }
            let mut lo_c = vec![0.0; nd];
            let mut hi_c = vec![0.0; nd];
            let mut d_cov_c = vec![vec![0.0; nd]; nd];
            for i in 0..nd {
                let di = d_idx_s[i];
                let mut mu_dc = 0.0;
                for j in 0..nc {
                    mu_dc += cov[di][c_idx_s[j]] * alpha[j];
                }
                lo_c[i] = if d_lo_s[i] <= -INF_BOUND * 0.5 { -INF_BOUND } else { d_lo_s[i] - mu_dc };
                hi_c[i] = if d_hi_s[i] >= INF_BOUND * 0.5 { INF_BOUND } else { d_hi_s[i] - mu_dc };
                for j in 0..nd {
                    let dj = d_idx_s[j];
                    let mut adj = 0.0;
                    for a in 0..nc {
                        let c_da = cov[di][c_idx_s[a]];
                        for b in 0..nc {
                            adj += c_da * c_inv[a][b] * cov[c_idx_s[b]][dj];
                        }
                    }
                    d_cov_c[i][j] = cov[di][dj] - adj;
                    if i == j && d_cov_c[i][j] < 1e-12 {
                        d_cov_c[i][j] = 1e-12;
                    }
                }
            }
            if nd == 1 {
                let sd = d_cov_c[0][0].max(1e-16).sqrt();
                let li = if lo_c[0] <= -INF_BOUND * 0.5 { -INF_BOUND } else { lo_c[0] / sd };
                let hi = if hi_c[0] >= INF_BOUND * 0.5 { INF_BOUND } else { hi_c[0] / sd };
                ll += ln_normal_rect(li, hi);
            } else {
                let p = mvnormal_rect(&lo_c, &hi_c, &d_cov_c, self.tri_pts, self.int_pts);
                ll += if p > 1e-300 { p.ln() } else { -700.0 };
            }
        }
        ll
    }

    fn build_all_sigmas(&self, theta: &[f64]) -> Vec<Vec<Vec<f64>>> {
        let mut out = Vec::with_capacity(self.n_var_regimes * self.n_corr_regimes);
        for vr in 0..self.n_var_regimes {
            for cr in 0..self.n_corr_regimes {
                out.push(build_sigma_for_regime(
                    self.n_eq,
                    &self.aux_sigma_idx,
                    &self.main_sigma_idx,
                    self.sigma_start,
                    self.corr_start,
                    self.shared_corr_count,
                    self.main_corr_per_combo,
                    theta,
                    vr,
                    cr,
                ));
            }
        }
        out
    }

    /// Evaluate exact closed-form Gaussian panel log-likelihood via Woodbury identity.
    fn eval_panel_ll_linear(
        &self,
        p_idx: usize,
        theta: &[f64],
        _cov: &[Vec<f64>],
        cov_inv: &[Vec<f64>],
        log_det_cov: f64,
        l_u: &[Vec<f64>], // q x q lower Cholesky of Sigma_u
    ) -> f64 {
        let rows = &self.panels[p_idx];
        let t_p = rows.len() as f64;
        let d = self.n_eq;
        let q = self.re_eqs.len();
        let mut s_r = vec![0.0; d];
        let mut s_rr = 0.0;
        let mut r = vec![0.0; d];
        for &s_idx in rows {
            for eq_i in 0..d {
                r[eq_i] = self.y_vals[eq_i][s_idx] - self.obs_xb(eq_i, s_idx, theta);
                s_r[eq_i] += r[eq_i];
            }
            for i in 0..d {
                let ri = r[i];
                for j in 0..d {
                    s_rr += ri * cov_inv[i][j] * r[j];
                }
            }
        }
        if q == 0 {
            return -0.5 * (t_p * d as f64 * LN_2PI + t_p * log_det_cov + s_rr);
        }
        // M = I_q + T_p * L_u' * A_rr * L_u
        let mut a_rr = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..q {
                a_rr[i][j] = cov_inv[self.re_eqs[i]][self.re_eqs[j]];
            }
        }
        // temp = A_rr * L_u (q x q)
        let mut temp = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..q {
                let mut s = 0.0;
                for k in 0..q {
                    s += a_rr[i][k] * l_u[k][j];
                }
                temp[i][j] = s;
            }
        }
        let mut m = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..q {
                let mut s = 0.0;
                for k in 0..q {
                    s += l_u[k][i] * temp[k][j];
                }
                m[i][j] = t_p * s + if i == j { 1.0 } else { 0.0 };
            }
        }
        let lm = match cholesky_lower_mat(&m) {
            Some(c) => c,
            None => return -1e12,
        };
        let mut log_det_m = 0.0;
        for (i, row) in lm.iter().enumerate().take(q) {
            log_det_m += 2.0 * row[i].ln();
        }
        // v = L_u' * (A * S_r)_re
        let mut a_sr = vec![0.0; q];
        for (i, slot) in a_sr.iter_mut().enumerate().take(q) {
            let ri = self.re_eqs[i];
            let mut s = 0.0;
            for j in 0..d {
                s += cov_inv[ri][j] * s_r[j];
            }
            *slot = s;
        }
        let mut v = vec![0.0; q];
        for i in 0..q {
            let mut s = 0.0;
            for k in i..q {
                s += l_u[k][i] * a_sr[k];
            }
            v[i] = s;
        }
        // Solve lm * y = v => v' M^{-1} v = ||y||^2
        let mut y = vec![0.0; q];
        let mut corr_quad = 0.0;
        for i in 0..q {
            let mut s = v[i];
            for j in 0..i {
                s -= lm[i][j] * y[j];
            }
            let yi = s / lm[i][i];
            y[i] = yi;
            corr_quad += yi * yi;
        }
        -0.5 * (t_p * d as f64 * LN_2PI + t_p * log_det_cov + log_det_m + s_rr - corr_quad)
    }

    /// Find adaptive posterior mode `(z_hat, s_chol)` for a single panel.
    fn compute_one_panel_mode(
        &self,
        p_idx: usize,
        sigmas: &[Vec<Vec<f64>>],
        cuts_cache: &[Vec<Vec<f64>>],
        xb_flat: &[f64],
        l_u: &[Vec<f64>],
        init_z: Option<&[f64]>,
    ) -> (Vec<f64>, Vec<Vec<f64>>) {
        let rows = &self.panels[p_idx];
        let q = self.re_eqs.len();
        let d = self.n_eq;
        let mut z_hat = match init_z {
            Some(iz) if iz.len() == q => iz.to_vec(),
            _ => vec![0.0; q],
        };
        let mut s_chol = vec![vec![0.0; q]; q];
        for (i, row) in s_chol.iter_mut().enumerate().take(q) {
            row[i] = 1.0;
        }
        let log_post = |z: &[f64]| -> f64 {
            let mut u_buf = [0.0f64; 8];
            let mut u_vec;
            let u_eq: &mut [f64] = if d <= 8 {
                &mut u_buf[..d]
            } else {
                u_vec = vec![0.0; d];
                &mut u_vec
            };
            for i in 0..q {
                let mut s = 0.0;
                for j in 0..=i {
                    s += l_u[i][j] * z[j];
                }
                u_eq[self.re_eqs[i]] = s;
            }
            let mut sum: f64 = z.iter().map(|&v| -0.5 * v * v).sum();
            for (ri, &s_idx) in rows.iter().enumerate() {
                sum += self.eval_obs_ll(s_idx, &[], sigmas, cuts_cache, Some(&xb_flat[ri * d..(ri + 1) * d]), u_eq);
            }
            sum
        };
        let h = 1e-4_f64;
        let mut f0 = log_post(&z_hat);
        let mut z_tmp = z_hat.clone();
        let mut g = vec![0.0; q];
        let mut f_plus = vec![0.0; q];
        let mut f_minus = vec![0.0; q];
        let mut neg_h = vec![vec![0.0; q]; q];
        let mut last_step_norm = 0.0_f64;
        let mut need_hess_refresh = false;
        let eval_neg_hess = |zc: &[f64], fc: f64, fp_buf: &mut [f64], fm_buf: &mut [f64], nh: &mut [Vec<f64>]| {
            let mut tmp = zc.to_vec();
            for i in 0..q {
                nh[i][i] = (-(fp_buf[i] - 2.0 * fc + fm_buf[i]) / (h * h)).max(0.05);
            }
            for i in 0..q {
                for j in (i + 1)..q {
                    let oi = tmp[i];
                    let oj = tmp[j];
                    tmp[i] = oi + h;
                    tmp[j] = oj + h;
                    let fpp = log_post(&tmp);
                    tmp[i] = oi - h;
                    tmp[j] = oj - h;
                    let fmm = log_post(&tmp);
                    tmp[i] = oi;
                    tmp[j] = oj;
                    let hij = (fpp - fp_buf[i] - fp_buf[j] + 2.0 * fc - fm_buf[i] - fm_buf[j] + fmm)
                        / (2.0 * h * h);
                    nh[i][j] = -hij;
                    nh[j][i] = -hij;
                }
            }
        };
        for _ in 0..5 {
            z_tmp.copy_from_slice(&z_hat);
            for i in 0..q {
                let orig = z_tmp[i];
                z_tmp[i] = orig + h;
                let fp = log_post(&z_tmp);
                z_tmp[i] = orig - h;
                let fm = log_post(&z_tmp);
                z_tmp[i] = orig;
                f_plus[i] = fp;
                f_minus[i] = fm;
                g[i] = (fp - fm) / (2.0 * h);
            }
            let gnorm: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            eval_neg_hess(&z_hat, f0, &mut f_plus, &mut f_minus, &mut neg_h);
            need_hess_refresh = false;
            if gnorm < 1e-3 {
                break;
            }
            let step = match solve_linear_system(&neg_h, &g) {
                Ok(s) => s,
                Err(_) => g.iter().map(|&gi| gi / 2.0).collect(),
            };
            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..6 {
                for i in 0..q {
                    z_tmp[i] = (z_hat[i] + alpha * step[i]).clamp(-8.0, 8.0);
                }
                let fn_ = log_post(&z_tmp);
                if fn_.is_finite() && fn_ >= f0 - 1e-8 {
                    last_step_norm = z_tmp
                        .iter()
                        .zip(z_hat.iter())
                        .map(|(a, b)| (a - b) * (a - b))
                        .sum::<f64>()
                        .sqrt();
                    z_hat.copy_from_slice(&z_tmp);
                    f0 = fn_;
                    accepted = true;
                    need_hess_refresh = last_step_norm >= 1e-3;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted || last_step_norm < 1e-3 {
                break;
            }
        }
        if need_hess_refresh {
            z_tmp.copy_from_slice(&z_hat);
            for i in 0..q {
                let orig = z_tmp[i];
                z_tmp[i] = orig + h;
                f_plus[i] = log_post(&z_tmp);
                z_tmp[i] = orig - h;
                f_minus[i] = log_post(&z_tmp);
                z_tmp[i] = orig;
            }
            eval_neg_hess(&z_hat, f0, &mut f_plus, &mut f_minus, &mut neg_h);
        }
        let mut nh_pd = neg_h.clone();
        for lam in [0.0, 1e-4, 1e-2, 0.1, 1.0] {
            for (i, row) in nh_pd.iter_mut().enumerate().take(q) {
                row[i] = neg_h[i][i] + lam;
            }
            if cholesky_lower_mat(&nh_pd).is_some() {
                if let Ok(cov_p) = invert_matrix(&nh_pd) {
                    if let Some(ch) = cholesky_lower_mat(&cov_p) {
                        s_chol = ch;
                        break;
                    }
                }
            }
        }
        (z_hat, s_chol)
    }

    /// Re-compute adaptive posterior modes for all panels in parallel.
    fn compute_panel_modes(&self, theta: &[f64], prev: Option<&PanelModeCache>) -> PanelModeCache {
        let sigmas = self.build_all_sigmas(theta);
        let q = self.re_eqs.len();
        let Some(cuts_cache) = self.build_all_cuts(theta) else {
            let mut id = vec![vec![0.0; q]; q];
            for (i, row) in id.iter_mut().enumerate().take(q) {
                row[i] = 1.0;
            }
            return vec![(vec![0.0; q], id); self.panels.len()];
        };
        let d = self.n_eq;
        let sigma_u = build_re_sigma(q, self.re_sigma_start, self.re_corr_start, theta);
        let l_u = cholesky_lower_mat(&sigma_u).unwrap_or_else(|| {
            let mut id = vec![vec![0.0; q]; q];
            for (i, row) in id.iter_mut().enumerate().take(q) {
                row[i] = 1.0;
            }
            id
        });
        let n_p = self.panels.len();
        let mut out: PanelModeCache = vec![(Vec::new(), Vec::new()); n_p];
        let n_threads = erm_num_threads().min(n_p.max(1));
        let chunk = n_p.div_ceil(n_threads);
        std::thread::scope(|s| {
            for (ci, out_chunk) in out.chunks_mut(chunk).enumerate() {
                let start = ci * chunk;
                let sig_r = &sigmas;
                let cuts_r = &cuts_cache;
                let lu_r = &l_u;
                s.spawn(move || {
                    let mut xb_flat = Vec::new();
                    for (off, slot) in out_chunk.iter_mut().enumerate() {
                        let p_idx = start + off;
                        let rows = &self.panels[p_idx];
                        xb_flat.clear();
                        xb_flat.reserve(rows.len() * d);
                        for &s_idx in rows {
                            for eq_i in 0..d {
                                xb_flat.push(self.obs_xb(eq_i, s_idx, theta));
                            }
                        }
                        let iz = prev.map(|pm| pm[p_idx].0.as_slice());
                        *slot = self.compute_one_panel_mode(p_idx, sig_r, cuts_r, &xb_flat, lu_r, iz);
                    }
                });
            }
        });
        out
    }

    /// Evaluate panel log-likelihood via GH or adaptive MVAGH quadrature.
    fn eval_panel_ll_quad(
        &self,
        p_idx: usize,
        theta: &[f64],
        sigmas: &[Vec<Vec<f64>>],
        cuts_cache: &[Vec<Vec<f64>>],
        l_u: &[Vec<f64>],
        cached_mode: Option<&(Vec<f64>, Vec<Vec<f64>>)>,
    ) -> f64 {
        let rows = &self.panels[p_idx];
        let q = self.re_eqs.len();
        let d = self.n_eq;
        if q == 0 {
            let mut s = 0.0;
            for &s_idx in rows {
                s += self.eval_obs_ll(s_idx, theta, sigmas, cuts_cache, None, &[]);
            }
            return s;
        }
        let mut xb_buf = [0.0f64; 32];
        let mut xb_vec;
        let xb_flat: &mut [f64] = if rows.len() * d <= 32 {
            &mut xb_buf[..rows.len() * d]
        } else {
            xb_vec = vec![0.0; rows.len() * d];
            &mut xb_vec
        };
        for (ri, &s_idx) in rows.iter().enumerate() {
            for eq_i in 0..d {
                xb_flat[ri * d + eq_i] = self.obs_xb(eq_i, s_idx, theta);
            }
        }
        let owned_mode;
        let (z_hat, s_chol): (&[f64], &[Vec<f64>]) = if let Some((zh, sc)) = cached_mode {
            (zh.as_slice(), sc.as_slice())
        } else if self.re_method_adaptive {
            owned_mode = self.compute_one_panel_mode(p_idx, sigmas, cuts_cache, xb_flat, l_u, None);
            (owned_mode.0.as_slice(), owned_mode.1.as_slice())
        } else {
            owned_mode = (vec![0.0; q], vec![vec![0.0; q]; q]);
            (owned_mode.0.as_slice(), owned_mode.1.as_slice())
        };
        let log_det_s: f64 = if self.re_method_adaptive {
            (0..q).map(|i| s_chol[i][i].ln()).sum()
        } else {
            0.0
        };
        let k_pts = self.re_nodes.len();
        let mut total_pts = 1usize;
        for _ in 0..q {
            total_pts *= k_pts;
        }
        let mut max_lt = f64::NEG_INFINITY;
        let mut sum_exp = 0.0_f64;
        let mut z = [0.0f64; 8];
        let mut xi = [0.0f64; 8];
        let mut u_buf = [0.0f64; 8];
        let mut u_vec;
        let mut z_vec;
        let mut xi_vec;
        let (z_s, xi_s): (&mut [f64], &mut [f64]) = if q <= 8 {
            (&mut z[..q], &mut xi[..q])
        } else {
            z_vec = vec![0.0; q];
            xi_vec = vec![0.0; q];
            (&mut z_vec, &mut xi_vec)
        };
        let u_eq: &mut [f64] = if d <= 8 {
            &mut u_buf[..d]
        } else {
            u_vec = vec![0.0; d];
            &mut u_vec
        };
        for flat in 0..total_pts {
            let mut tmp = flat;
            let mut lw = 0.0;
            let mut xi_sq = 0.0;
            for slot in xi_s.iter_mut().take(q) {
                let idx = tmp % k_pts;
                tmp /= k_pts;
                let x = self.re_nodes[idx];
                *slot = x;
                lw += self.re_log_w[idx];
                xi_sq += x * x;
            }
            let z_use: &[f64] = if self.re_method_adaptive {
                for i in 0..q {
                    let mut s = z_hat[i];
                    for j in 0..=i {
                        s += s_chol[i][j] * xi_s[j];
                    }
                    z_s[i] = s;
                }
                z_s
            } else {
                xi_s
            };
            for i in 0..q {
                let mut s = 0.0;
                for j in 0..=i {
                    s += l_u[i][j] * z_use[j];
                }
                u_eq[self.re_eqs[i]] = s;
            }
            let mut obs_sum = 0.0;
            for (ri, &s_idx) in rows.iter().enumerate() {
                obs_sum += self.eval_obs_ll(s_idx, theta, sigmas, cuts_cache, Some(&xb_flat[ri * d..(ri + 1) * d]), u_eq);
            }
            let term = if self.re_method_adaptive {
                let z_sq: f64 = z_use.iter().map(|&v| v * v).sum();
                lw + log_det_s + 0.5 * (xi_sq - z_sq) + obs_sum
            } else {
                lw + obs_sum
            };
            if term > max_lt {
                sum_exp = sum_exp * (max_lt - term).exp() + 1.0;
                max_lt = term;
            } else {
                sum_exp += (term - max_lt).exp();
            }
        }
        if !max_lt.is_finite() {
            return -1e12;
        }
        max_lt + sum_exp.ln()
    }

    /// Evaluate total weighted log-likelihood across all observations or panels.
    fn eval_ll_modes(&self, theta: &[f64], panel_modes: Option<&PanelModeCache>) -> f64 {
        let sigmas = self.build_all_sigmas(theta);
        let Some(cuts_cache) = self.build_all_cuts(theta) else {
            return -1e30;
        };
        if self.panels.is_empty() {
            let mut sum = 0.0;
            for s_idx in 0..self.selected.len() {
                sum += self.weights[s_idx] * self.eval_obs_ll(s_idx, theta, &sigmas, &cuts_cache, None, &[]);
            }
            return sum;
        }
        let q = self.re_eqs.len();
        let sigma_u = build_re_sigma(q, self.re_sigma_start, self.re_corr_start, theta);
        let l_u = if q == 0 {
            Vec::new()
        } else {
            match cholesky_lower_mat(&sigma_u) {
                Some(c) => c,
                None => return -1e12,
            }
        };
        if self.all_linear_panel && self.re_method_adaptive {
            let cov = &sigmas[0];
            let l_c = match cholesky_lower_mat(cov) {
                Some(c) => c,
                None => return -1e12,
            };
            let log_det_cov: f64 = (0..self.n_eq).map(|i| 2.0 * l_c[i][i].ln()).sum();
            let cov_inv = match invert_matrix(cov) {
                Ok(inv) => inv,
                Err(_) => return -1e12,
            };
            let mut sum = 0.0;
            for p_idx in 0..self.panels.len() {
                let w = self.weights[self.panels[p_idx][0]];
                sum += w * self.eval_panel_ll_linear(p_idx, theta, cov, &cov_inv, log_det_cov, &l_u);
            }
            return sum;
        }
        let mut sum = 0.0;
        for p_idx in 0..self.panels.len() {
            let w = self.weights[self.panels[p_idx][0]];
            let cm = panel_modes.map(|pm| &pm[p_idx]);
            sum += w * self.eval_panel_ll_quad(p_idx, theta, &sigmas, &cuts_cache, &l_u, cm);
        }
        sum
    }

    /// Evaluate total weighted log-likelihood in parallel across panels when `panels.len() >= 100`.
    fn eval_ll_modes_par(&self, theta: &[f64], panel_modes: Option<&PanelModeCache>) -> f64 {
        if self.panels.len() < 100 || (self.all_linear_panel && self.re_method_adaptive) {
            return self.eval_ll_modes(theta, panel_modes);
        }
        let sigmas = self.build_all_sigmas(theta);
        let Some(cuts_cache) = self.build_all_cuts(theta) else {
            return -1e30;
        };
        let q = self.re_eqs.len();
        let sigma_u = build_re_sigma(q, self.re_sigma_start, self.re_corr_start, theta);
        let l_u = if q == 0 {
            Vec::new()
        } else {
            match cholesky_lower_mat(&sigma_u) {
                Some(c) => c,
                None => return -1e12,
            }
        };
        let n_p = self.panels.len();
        let n_threads = erm_num_threads().min(n_p);
        let chunk = n_p.div_ceil(n_threads);
        let mut partial = vec![0.0f64; n_threads];
        std::thread::scope(|s| {
            for (ci, slot) in partial.iter_mut().enumerate() {
                let start = ci * chunk;
                let end = (start + chunk).min(n_p);
                if start >= end {
                    continue;
                }
                let sig_r = &sigmas;
                let cuts_r = &cuts_cache;
                let lu_r = &l_u;
                s.spawn(move || {
                    let mut sum = 0.0;
                    for p_idx in start..end {
                        let w = self.weights[self.panels[p_idx][0]];
                        let cm = panel_modes.map(|pm| &pm[p_idx]);
                        sum += w * self.eval_panel_ll_quad(p_idx, theta, sig_r, cuts_r, lu_r, cm);
                    }
                    *slot = sum;
                });
            }
        });
        partial.into_iter().sum()
    }

    /// Evaluate per-unit (observation or panel) log-likelihoods into `out`.
    fn eval_unit_lls_modes(&self, theta: &[f64], panel_modes: Option<&PanelModeCache>) -> Vec<f64> {
        let sigmas = self.build_all_sigmas(theta);
        let Some(cuts_cache) = self.build_all_cuts(theta) else {
            let n_units = if self.panels.is_empty() {
                self.selected.len()
            } else {
                self.panels.len()
            };
            return vec![-1e30; n_units];
        };
        if self.panels.is_empty() {
            return (0..self.selected.len())
                .map(|s_idx| self.weights[s_idx] * self.eval_obs_ll(s_idx, theta, &sigmas, &cuts_cache, None, &[]))
                .collect();
        }
        let q = self.re_eqs.len();
        let sigma_u = build_re_sigma(q, self.re_sigma_start, self.re_corr_start, theta);
        let l_u = if q == 0 {
            Vec::new()
        } else {
            cholesky_lower_mat(&sigma_u).unwrap_or_default()
        };
        if self.all_linear_panel && self.re_method_adaptive {
            let cov = &sigmas[0];
            if let (Some(l_c), Ok(cov_inv)) = (cholesky_lower_mat(cov), invert_matrix(cov)) {
                let log_det_cov: f64 = (0..self.n_eq).map(|i| 2.0 * l_c[i][i].ln()).sum();
                return (0..self.panels.len())
                    .map(|p_idx| {
                        let w = self.weights[self.panels[p_idx][0]];
                        w * self.eval_panel_ll_linear(p_idx, theta, cov, &cov_inv, log_det_cov, &l_u)
                    })
                    .collect();
            }
        }
        (0..self.panels.len())
            .map(|p_idx| {
                let w = self.weights[self.panels[p_idx][0]];
                let cm = panel_modes.map(|pm| &pm[p_idx]);
                w * self.eval_panel_ll_quad(p_idx, theta, &sigmas, &cuts_cache, &l_u, cm)
            })
            .collect()
    }
}

// ---------------------------------------------------------------------------
// 6. Warm-start initialization & BFGS + NR optimizer
// ---------------------------------------------------------------------------

fn fit_ols_init(xs: &[Vec<f64>], ys: &[f64]) -> (Vec<f64>, Vec<f64>, f64) {
    let n = xs.len();
    let k = if n > 0 { xs[0].len() } else { 0 };
    if k == 0 || n == 0 {
        return (vec![], ys.to_vec(), 1.0);
    }
    let mut xtx = vec![vec![0.0; k]; k];
    let mut xty = vec![0.0; k];
    for i in 0..n {
        for a in 0..k {
            xty[a] += xs[i][a] * ys[i];
            for b in a..k {
                let v = xs[i][a] * xs[i][b];
                xtx[a][b] += v;
                if a != b {
                    xtx[b][a] += v;
                }
            }
        }
    }
    for (i, row) in xtx.iter_mut().enumerate().take(k) {
        row[i] += 1e-8;
    }
    let beta = solve_linear_system(&xtx, &xty).unwrap_or_else(|_| vec![0.0; k]);
    let mut resid = Vec::with_capacity(n);
    let mut rss = 0.0;
    for i in 0..n {
        let mu: f64 = (0..k).map(|a| xs[i][a] * beta[a]).sum();
        let e = ys[i] - mu;
        resid.push(e);
        rss += e * e;
    }
    let sigma = (rss / (n.max(1) as f64)).sqrt().max(1e-3);
    (beta, resid, sigma)
}

fn fit_probit_init(xs: &[Vec<f64>], ys: &[usize]) -> Vec<f64> {
    let n = xs.len();
    let k = if n > 0 { xs[0].len() } else { 0 };
    let mut beta = vec![0.0; k];
    if k == 0 || n == 0 {
        return beta;
    }
    let eval_probit_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for i in 0..n {
            let eta: f64 = (0..k).map(|a| xs[i][a] * b[a]).sum();
            let s = if ys[i] == 1 { 1.0 } else { -1.0 };
            let z = s * eta;
            let cdf = normal_cdf(z);
            ll += if cdf > 1e-300 { cdf.ln() } else { -700.0 };
        }
        ll
    };
    let mut ll_cur = eval_probit_ll(&beta);
    for _ in 0..25 {
        let mut g = vec![0.0; k];
        let mut h = vec![vec![0.0; k]; k];
        for i in 0..n {
            let eta: f64 = (0..k).map(|a| xs[i][a] * beta[a]).sum::<f64>().clamp(-8.0, 8.0);
            let s = if ys[i] == 1 { 1.0 } else { -1.0 };
            let z = s * eta;
            let phi = normal_pdf(z);
            let cdf = normal_cdf(z).max(1e-12);
            let ratio = phi / cdf;
            let lam = s * ratio;
            let wt = (ratio * (ratio + z)).max(1e-6);
            for a in 0..k {
                g[a] += lam * xs[i][a];
                for b in a..k {
                    let v = wt * xs[i][a] * xs[i][b];
                    h[a][b] += v;
                    if a != b {
                        h[b][a] += v;
                    }
                }
            }
        }
        for (a, row) in h.iter_mut().enumerate().take(k) {
            row[a] += 1e-6;
        }
        let step = match solve_linear_system(&h, &g) {
            Ok(s) => s,
            Err(_) => break,
        };
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if !max_step.is_finite() || max_step < 1e-6 {
            break;
        }
        let base_scale = (5.0 / max_step).min(1.0);
        let mut alpha = base_scale;
        let mut accepted = false;
        let mut beta_next = beta.clone();
        for _ in 0..10 {
            for a in 0..k {
                beta_next[a] = beta[a] + alpha * step[a];
            }
            let ll_next = eval_probit_ll(&beta_next);
            if ll_next.is_finite() && ll_next > ll_cur {
                beta.copy_from_slice(&beta_next);
                ll_cur = ll_next;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || alpha * max_step < 1e-6 {
            break;
        }
    }
    beta
}

fn fit_oprobit_init(xs: &[Vec<f64>], ys: &[usize], n_cats: usize) -> (Vec<f64>, Vec<f64>) {
    let n = xs.len();
    let k = if n > 0 { xs[0].len() } else { 0 };
    let nc = n_cats.saturating_sub(1);
    let mut beta = vec![0.0; k];
    let mut cut_raw = vec![0.0; nc];
    if n == 0 || nc == 0 {
        return (beta, cut_raw);
    }
    // Initialize cutpoints from empirical CDF quantiles.
    let mut counts = vec![0usize; n_cats];
    for &c in ys {
        if c < n_cats {
            counts[c] += 1;
        }
    }
    let mut cum = 0.0;
    let mut prev = 0.0;
    for c in 0..nc {
        cum += counts[c] as f64 / n as f64;
        let q = normal_inv_cdf(cum.clamp(0.02, 0.98));
        if c == 0 {
            cut_raw[0] = q;
        } else {
            cut_raw[c] = (q - prev).max(0.05).ln();
        }
        prev = q;
    }
    // Quick BFGS/coordinate polish for beta + cuts
    let mut th = Vec::with_capacity(k + nc);
    th.extend_from_slice(&beta);
    th.extend_from_slice(&cut_raw);
    let eval = |p: &[f64]| -> f64 {
        let mut cuts = Vec::with_capacity(nc);
        let mut cur = p[k];
        cuts.push(cur);
        for c in 1..nc {
            cur += p[k + c].clamp(-8.0, 8.0).exp();
            cuts.push(cur);
        }
        let mut ll = 0.0;
        for i in 0..n {
            let mu: f64 = (0..k).map(|a| xs[i][a] * p[a]).sum();
            let cat = ys[i];
            let lo = if cat == 0 { -INF_BOUND } else { cuts[cat - 1] - mu };
            let hi = if cat >= nc { INF_BOUND } else { cuts[cat] - mu };
            ll += ln_normal_rect(lo, hi);
        }
        ll
    };
    let (opt, _, _) = bfgs_maximize(&th, &eval, &eval, 40, false, false, false, None);
    beta.copy_from_slice(&opt[..k]);
    cut_raw.copy_from_slice(&opt[k..k + nc]);
    (beta, cut_raw)
}

#[allow(clippy::too_many_arguments)]
fn bfgs_maximize<FP: Fn(&[f64]) -> f64, FS: Fn(&[f64]) -> f64 + Sync>(
    init: &[f64],
    f_par: &FP,
    f_seq: &FS,
    max_iter: usize,
    use_fwd_grad: bool,
    use_threads: bool,
    print_log: bool,
    iter_offset: Option<&mut Vec<f64>>,
) -> (Vec<f64>, f64, usize) {
    let p = init.len();
    let mut x = init.to_vec();
    let mut fx = f_par(&x);
    let mut log_vec = iter_offset;
    if let Some(ref mut v) = log_vec {
        v.push(fx);
    }
    if print_log {
        println!("Iteration 0:  Log likelihood = {:>12.8}", fx);
    }
    if p == 0 {
        return (x, fx, 0);
    }
    let mut g = if use_fwd_grad {
        numeric_grad_fwd(f_seq, &x, fx, use_threads)
    } else {
        numeric_grad(f_seq, &x, use_threads)
    };
    // Inverse Hessian approximation H_k (positive definite, we maximize f)
    let mut h_inv = vec![vec![0.0; p]; p];
    for (i, row) in h_inv.iter_mut().enumerate().take(p) {
        row[i] = 1.0;
    }
    let mut iters = 0;
    for it in 1..=max_iter {
        let gnorm: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-6 * (1.0 + fx.abs()) {
            break;
        }
        // d = H_inv * g
        let mut d = vec![0.0; p];
        for i in 0..p {
            let mut s = 0.0;
            for j in 0..p {
                s += h_inv[i][j] * g[j];
            }
            d[i] = s;
        }
        let mut dg: f64 = (0..p).map(|i| d[i] * g[i]).sum();
        if !dg.is_finite() || dg <= 0.0 {
            for (i, row) in h_inv.iter_mut().enumerate().take(p) {
                for (j, cell) in row.iter_mut().enumerate().take(p) {
                    *cell = if i == j { 1.0 } else { 0.0 };
                }
            }
            d = g.clone();
            dg = g.iter().map(|v| v * v).sum();
        }
        // Backtracking Armijo line search
        let mut step = 1.0;
        let max_d = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if max_d > 5.0 {
            step = 5.0 / max_d;
        }
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..24 {
            for i in 0..p {
                x_new[i] = x[i] + step * d[i];
            }
            f_new = f_par(&x_new);
            if f_new.is_finite() && f_new >= fx + 1e-4 * step * dg {
                accepted = true;
                break;
            }
            if f_new.is_finite() && f_new > fx + 1e-12 {
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
        let s: Vec<f64> = (0..p).map(|i| x_new[i] - x[i]).collect();
        let g_new = if use_fwd_grad {
            numeric_grad_fwd(f_seq, &x_new, f_new, use_threads)
        } else {
            numeric_grad(f_seq, &x_new, use_threads)
        };
        let y: Vec<f64> = (0..p).map(|i| g[i] - g_new[i]).collect(); // -Δg for maximization
        let sy: f64 = (0..p).map(|i| s[i] * y[i]).sum();
        if sy > 1e-12 && sy.is_finite() {
            let rho = 1.0 / sy;
            // BFGS update: H_{k+1} = (I - rho s y') H (I - rho y s') + rho s s'
            let mut hy = vec![0.0; p];
            for i in 0..p {
                let mut sum = 0.0;
                for j in 0..p {
                    sum += h_inv[i][j] * y[j];
                }
                hy[i] = sum;
            }
            let yhy: f64 = (0..p).map(|i| y[i] * hy[i]).sum();
            let scale = rho * (1.0 + rho * yhy);
            for i in 0..p {
                for j in 0..p {
                    h_inv[i][j] = h_inv[i][j]
                        - rho * (s[i] * hy[j] + hy[i] * s[j])
                        + scale * s[i] * s[j];
                }
            }
        }
        let df = (f_new - fx).abs();
        let dx = s.iter().map(|v| v * v).sum::<f64>().sqrt();
        x = x_new;
        g = g_new;
        fx = f_new;
        iters = it;
        if let Some(ref mut v) = log_vec {
            v.push(fx);
        }
        if print_log {
            println!("Iteration {it}:  Log likelihood = {:>12.8}", fx);
        }
        if df < 1e-10 * (1.0 + fx.abs()) && dx < 1e-8 * (1.0 + x.iter().map(|v| v.abs()).sum::<f64>()) {
            break;
        }
    }
    (x, fx, iters)
}

fn erm_num_threads() -> usize {
    std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(12)
}

/// Parallel numerical forward-difference gradient (uses known `f0`, ~2x faster than central diff).
fn numeric_grad_fwd<F: Fn(&[f64]) -> f64 + Sync>(
    f: &F,
    x: &[f64],
    f0: f64,
    use_threads: bool,
) -> Vec<f64> {
    let p = x.len();
    if p == 0 {
        return Vec::new();
    }
    let mut g = vec![0.0; p];
    let n_threads = if use_threads { erm_num_threads().min(p) } else { 1 };
    if n_threads <= 1 {
        let mut tmp = x.to_vec();
        for i in 0..p {
            let h = 1e-7 * x[i].abs().max(1.0);
            let orig = tmp[i];
            tmp[i] = orig + h;
            let fp = f(&tmp);
            tmp[i] = orig;
            g[i] = (fp - f0) / h;
        }
        return g;
    }
    let chunk = p.div_ceil(n_threads);
    std::thread::scope(|s| {
        for (ci, g_chunk) in g.chunks_mut(chunk).enumerate() {
            let start = ci * chunk;
            s.spawn(move || {
                let mut tmp = x.to_vec();
                for (offset, slot) in g_chunk.iter_mut().enumerate() {
                    let i = start + offset;
                    let h = 1e-7 * x[i].abs().max(1.0);
                    let orig = tmp[i];
                    tmp[i] = orig + h;
                    let fp = f(&tmp);
                    tmp[i] = orig;
                    *slot = (fp - f0) / h;
                }
            });
        }
    });
    g
}

/// Parallel numerical gradient via central differences (`std::thread::scope`).
fn numeric_grad<F: Fn(&[f64]) -> f64 + Sync>(f: &F, x: &[f64], use_threads: bool) -> Vec<f64> {
    let p = x.len();
    if p == 0 {
        return Vec::new();
    }
    let n_threads = if use_threads { erm_num_threads().min(p) } else { 1 };
    if n_threads <= 1 {
        let mut g = vec![0.0; p];
        let mut tmp = x.to_vec();
        for i in 0..p {
            let h = 1e-6 * x[i].abs().max(1.0);
            let orig = tmp[i];
            tmp[i] = orig + h;
            let fp = f(&tmp);
            tmp[i] = orig - h;
            let fm = f(&tmp);
            tmp[i] = orig;
            g[i] = (fp - fm) / (2.0 * h);
        }
        return g;
    }
    let mut g = vec![0.0; p];
    let chunk = p.div_ceil(n_threads);
    std::thread::scope(|s| {
        for (ci, g_chunk) in g.chunks_mut(chunk).enumerate() {
            let start = ci * chunk;
            s.spawn(move || {
                let mut tmp = x.to_vec();
                for (offset, slot) in g_chunk.iter_mut().enumerate() {
                    let i = start + offset;
                    let h = 1e-6 * x[i].abs().max(1.0);
                    let orig = tmp[i];
                    tmp[i] = orig + h;
                    let fp = f(&tmp);
                    tmp[i] = orig - h;
                    let fm = f(&tmp);
                    tmp[i] = orig;
                    *slot = (fp - fm) / (2.0 * h);
                }
            });
        }
    });
    g
}

/// Parallel direct symmetric 2nd-order central-difference negative Hessian.
/// Uses `h_i = 1e-4 * max(|x_i|, 1)` to avoid cancellation noise.
fn numeric_neg_hess<F: Fn(&[f64]) -> f64 + Sync>(
    f: &F,
    x: &[f64],
    use_threads: bool,
) -> Vec<Vec<f64>> {
    let p = x.len();
    let mut nh = vec![vec![0.0; p]; p];
    if p == 0 {
        return nh;
    }
    let f0 = f(x);
    let hs: Vec<f64> = (0..p).map(|i| 1e-4 * x[i].abs().max(1.0)).collect();
    let mut tasks: Vec<(usize, usize)> = Vec::with_capacity(p * (p + 1) / 2);
    for i in 0..p {
        for j in i..p {
            tasks.push((i, j));
        }
    }
    let n_threads = if use_threads {
        erm_num_threads().min(tasks.len().max(1))
    } else {
        1
    };
    let chunk = tasks.len().div_ceil(n_threads);
    let mut results = vec![0.0f64; tasks.len()];
    if n_threads <= 1 {
        let mut tmp = x.to_vec();
        for (k, &(i, j)) in tasks.iter().enumerate() {
            if i == j {
                let hi = hs[i];
                let orig = tmp[i];
                tmp[i] = orig + hi;
                let fp = f(&tmp);
                tmp[i] = orig - hi;
                let fm = f(&tmp);
                tmp[i] = orig;
                results[k] = -(fp - 2.0 * f0 + fm) / (hi * hi);
            } else {
                let hi = hs[i];
                let hj = hs[j];
                let oi = tmp[i];
                let oj = tmp[j];
                tmp[i] = oi + hi;
                tmp[j] = oj + hj;
                let fpp = f(&tmp);
                tmp[j] = oj - hj;
                let fpm = f(&tmp);
                tmp[i] = oi - hi;
                tmp[j] = oj + hj;
                let fmp = f(&tmp);
                tmp[j] = oj - hj;
                let fmm = f(&tmp);
                tmp[i] = oi;
                tmp[j] = oj;
                results[k] = -(fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
            }
        }
    } else {
        std::thread::scope(|s| {
            for (ci, res_chunk) in results.chunks_mut(chunk).enumerate() {
                let start = ci * chunk;
                let t_slice = &tasks[start..start + res_chunk.len()];
                let hs_ref = &hs;
                s.spawn(move || {
                    let mut tmp = x.to_vec();
                    for (k, &(i, j)) in t_slice.iter().enumerate() {
                        if i == j {
                            let hi = hs_ref[i];
                            let orig = tmp[i];
                            tmp[i] = orig + hi;
                            let fp = f(&tmp);
                            tmp[i] = orig - hi;
                            let fm = f(&tmp);
                            tmp[i] = orig;
                            res_chunk[k] = -(fp - 2.0 * f0 + fm) / (hi * hi);
                        } else {
                            let hi = hs_ref[i];
                            let hj = hs_ref[j];
                            let oi = tmp[i];
                            let oj = tmp[j];
                            tmp[i] = oi + hi;
                            tmp[j] = oj + hj;
                            let fpp = f(&tmp);
                            tmp[j] = oj - hj;
                            let fpm = f(&tmp);
                            tmp[i] = oi - hi;
                            tmp[j] = oj + hj;
                            let fmp = f(&tmp);
                            tmp[j] = oj - hj;
                            let fmm = f(&tmp);
                            tmp[i] = oi;
                            tmp[j] = oj;
                            res_chunk[k] = -(fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                        }
                    }
                });
            }
        });
    }
    for (&(i, j), &val) in tasks.iter().zip(results.iter()) {
        nh[i][j] = val;
        nh[j][i] = val;
    }
    nh
}

/// Parallel per-unit score matrix `S` (`n_units x p`) via central differences.
fn numeric_unit_scores(
    cache: &ErmCache,
    theta: &[f64],
    theta_scale: &[f64],
    panel_modes: Option<&PanelModeCache>,
) -> Vec<Vec<f64>> {
    let p = theta.len();
    let n_u = if cache.panels.is_empty() {
        cache.selected.len()
    } else {
        cache.panels.len()
    };
    let mut scores = vec![vec![0.0; p]; n_u];
    if p == 0 || n_u == 0 {
        return scores;
    }
    let use_threads = n_u * p >= 4000 || !cache.panels.is_empty();
    let mut cols: Vec<Vec<f64>> = vec![vec![0.0; n_u]; p];
    let n_threads = if use_threads { erm_num_threads().min(p) } else { 1 };
    if n_threads <= 1 {
        let mut tmp = theta.to_vec();
        for (j, col_out) in cols.iter_mut().enumerate() {
            let h = 1e-6 * theta[j].abs().max(1.0) * theta_scale[j];
            let orig = tmp[j];
            tmp[j] = orig + h;
            let lp = cache.eval_unit_lls_modes(&tmp, panel_modes);
            tmp[j] = orig - h;
            let lm = cache.eval_unit_lls_modes(&tmp, panel_modes);
            tmp[j] = orig;
            for u in 0..n_u {
                col_out[u] = (lp[u] - lm[u]) / (2.0 * h);
            }
        }
    } else {
        let chunk = p.div_ceil(n_threads);
        std::thread::scope(|s| {
            for (ci, col_chunk) in cols.chunks_mut(chunk).enumerate() {
                let start = ci * chunk;
                s.spawn(move || {
                    let mut tmp = theta.to_vec();
                    for (offset, col_out) in col_chunk.iter_mut().enumerate() {
                        let j = start + offset;
                        let h = 1e-6 * theta[j].abs().max(1.0) * theta_scale[j];
                        let orig = tmp[j];
                        tmp[j] = orig + h;
                        let lp = cache.eval_unit_lls_modes(&tmp, panel_modes);
                        tmp[j] = orig - h;
                        let lm = cache.eval_unit_lls_modes(&tmp, panel_modes);
                        tmp[j] = orig;
                        for u in 0..n_u {
                            col_out[u] = (lp[u] - lm[u]) / (2.0 * h);
                        }
                    }
                });
            }
        });
    }
    for (j, col) in cols.into_iter().enumerate() {
        for (u, v) in col.into_iter().enumerate() {
            scores[u][j] = v;
        }
    }
    scores
}

fn abbrev_13(s: &str) -> String {
    if s.len() <= 13 {
        return s.to_string();
    }
    let (body, tail) = if s.ends_with(')') || s.ends_with(',') {
        (&s[..s.len() - 1], &s[s.len() - 1..])
    } else {
        (s, "")
    };
    let avail = 13usize.saturating_sub(1 + tail.len());
    let head = avail.div_ceil(2);
    let suf = avail - head;
    format!("{}~{}{}", &body[..head], &body[body.len() - suf..], tail)
}

fn corr_label_lines(lbl: &str, p1: &str, p2: &str) -> Vec<String> {
    if lbl.len() <= 13 {
        vec![lbl.to_string()]
    } else {
        vec![abbrev_13(&format!("corr({p1},")), abbrev_13(&format!("{p2})"))]
    }
}

/// Transform optimizer vector `theta` into Stata user-space parameter vector `b`.
#[allow(clippy::too_many_arguments)]
pub fn theta_to_user_b(
    equations: &[ErmEqSpec],
    aux_sigma_idx: &[Option<usize>],
    main_sigma_idx: &[usize],
    sigma_start: usize,
    corr_start: usize,
    shared_corr_count: usize,
    main_corr_per_combo: usize,
    n_corr_regimes: usize,
    n_var_regimes: usize,
    re_eqs: &[usize],
    re_sigma_start: usize,
    re_corr_start: usize,
    theta: &[f64],
) -> Vec<f64> {
    let mut b = Vec::new();
    let n_eq = equations.len();
    // 1. Regression coefficients for main eq first, then aux eqs in Stata display order?
    // Actually we keep `equations` ordered `[aux..., main]`, and emit user_meta matching `main, then aux(reverse?)`
    // Let's emit `main` first, then `aux` in reverse order (matching Stata's ERM output order: main, select, entreat, endog).
    let emit_eq_order: Vec<usize> = std::iter::once(n_eq - 1)
        .chain((0..(n_eq - 1)).rev())
        .collect();
    for &ei in &emit_eq_order {
        let eq = &equations[ei];
        b.extend_from_slice(&theta[eq.coef_start..eq.coef_start + eq.coef_len]);
    }
    // 2. Cutpoints (oprobit eqs in emit order)
    for &ei in &emit_eq_order {
        let eq = &equations[ei];
        if eq.kind == ErmEqKind::Oprobit {
            let n_reg = if ei == n_eq - 1 && eq.cut_treat_col.is_some() {
                eq.cut_treat_levels.len().max(1)
            } else {
                1
            };
            let nc = eq.n_cuts_per_regime;
            for c_idx in 0..nc {
                for reg in 0..n_reg {
                    let start = eq.cut_start + reg * nc;
                    if eq.direct_cuts {
                        b.push(theta[start + c_idx]);
                    } else {
                        let mut cur = theta[start];
                        for k in 1..=c_idx {
                            cur += theta[start + k].clamp(-12.0, 12.0).exp();
                        }
                        b.push(cur);
                    }
                }
            }
        }
    }
    // 3. Error variances (main first, then aux in reverse)
    if main_sigma_idx[0] != usize::MAX {
        for &ms in main_sigma_idx.iter().take(n_var_regimes) {
            let idx = sigma_start + ms;
            b.push((2.0 * theta[idx].clamp(-12.0, 12.0)).exp());
        }
    }
    for ei in (0..(n_eq - 1)).rev() {
        if let Some(si) = aux_sigma_idx[ei] {
            b.push((2.0 * theta[sigma_start + si].clamp(-12.0, 12.0)).exp());
        }
    }
    // 4. Error correlations (pairs matching Stata order: (aux_rev, main), then (aux_rev_a, aux_rev_b))
    let covs: Vec<Vec<Vec<f64>>> = (0..n_corr_regimes)
        .map(|cr| {
            build_sigma_for_regime(
                n_eq,
                aux_sigma_idx,
                main_sigma_idx,
                sigma_start,
                corr_start,
                shared_corr_count,
                main_corr_per_combo,
                theta,
                0,
                cr,
            )
        })
        .collect();
    for (pos_a, &ea) in emit_eq_order.iter().enumerate() {
        for &eb in emit_eq_order.iter().skip(pos_a + 1) {
            let is_main_pair = ea == n_eq - 1 || eb == n_eq - 1;
            if is_main_pair && n_corr_regimes > 1 {
                for cov in &covs {
                    let denom = (cov[ea][ea] * cov[eb][eb]).max(1e-24).sqrt();
                    b.push((cov[ea][eb] / denom).clamp(-0.9999999, 0.9999999));
                }
            } else {
                let cov = &covs[0];
                let denom = (cov[ea][ea] * cov[eb][eb]).max(1e-24).sqrt();
                b.push((cov[ea][eb] / denom).clamp(-0.9999999, 0.9999999));
            }
        }
    }
    // 5. Random-effect variances and correlations (in emit order)
    let q = re_eqs.len();
    if q > 0 {
        let cov_u = build_re_sigma(q, re_sigma_start, re_corr_start, theta);
        let re_emit: Vec<usize> = emit_eq_order
            .iter()
            .filter_map(|&ei| re_eqs.iter().position(|&r| r == ei))
            .collect();
        for &ri in &re_emit {
            b.push(cov_u[ri][ri]);
        }
        for (pa, &ra) in re_emit.iter().enumerate() {
            for &rb in re_emit.iter().skip(pa + 1) {
                let denom = (cov_u[ra][ra] * cov_u[rb][rb]).max(1e-24).sqrt();
                b.push((cov_u[ra][rb] / denom).clamp(-0.9999999, 0.9999999));
            }
        }
    }
    b
}

/// Abbreviate variable name in Stata `e.name~d` / `name[pan~d]` style (max length ~12).
fn abbrev_stata(name: &str, max_len: usize) -> String {
    if name.len() <= max_len {
        return name.to_string();
    }
    let keep_prefix = max_len.saturating_sub(2).max(2);
    format!("{}~{}", &name[..keep_prefix], &name[name.len() - 1..])
}

/// Format correlation label like `corr(e.hsgpa, e.gpa)`.
fn format_re_name(eq_name: &str, panel_name: &str) -> String {
    let e_a = abbrev_stata(eq_name, 5);
    let p_a = abbrev_stata(panel_name, 5);
    format!("{e_a}[{p_a}]")
}

/// Build `ErmUserParamMeta` aligned 1:1 with `theta_to_user_b`.
#[allow(clippy::too_many_arguments)]
fn build_user_meta(
    equations: &[ErmEqSpec],
    aux_sigma_idx: &[Option<usize>],
    main_sigma_idx: &[usize],
    po_factors: &[ErmPoFactor],
    po_var_combos: &[Vec<f64>],
    po_corr_combos: &[Vec<f64>],
    re_eqs: &[usize],
    panel_name: Option<&str>,
    value_label_maps: &HashMap<String, HashMap<i64, String>>,
) -> Vec<ErmUserParamMeta> {
    let n_eq = equations.len();
    let emit_eq_order: Vec<usize> = std::iter::once(n_eq - 1)
        .chain((0..(n_eq - 1)).rev())
        .collect();
    let mut meta = Vec::new();
    let fmt_level = |fac: &ErmPoFactor, val: f64| -> String {
        if let Some(lbls) = value_label_maps.get(&fac.name) {
            if let Some(s) = lbls.get(&(val.round() as i64)) {
                return s.clone();
            }
        }
        format!("{val}")
    };
    let po_var_facs: Vec<&ErmPoFactor> = po_factors.iter().filter(|f| f.varies_var).collect();
    let po_corr_facs: Vec<&ErmPoFactor> = po_factors.iter().filter(|f| f.varies_corr).collect();
    let combo_lbl = |facs: &[&ErmPoFactor], combo: &[f64]| -> String {
        facs.iter()
            .zip(combo.iter())
            .map(|(f, &v)| fmt_level(f, v))
            .collect::<Vec<_>>()
            .join("#")
    };
    let combo_hdr = |facs: &[&ErmPoFactor]| -> String {
        facs.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join("#")
    };

    // 1. Regression coefficients
    for &ei in &emit_eq_order {
        let eq = &equations[ei];
        for disp in &eq.term_displays {
            meta.push(ErmUserParamMeta {
                eq_name: disp.eq_name.clone(),
                coef_name: disp.coef_name.clone(),
                is_var: false,
                is_corr: false,
                is_slope: ei == n_eq - 1 && disp.is_slope,
                label_lines: vec![disp.row_label.clone()],
                group_header: disp.group_header.clone(),
                row_label: disp.row_label.clone(),
                is_omitted: false,
            });
        }
    }
    // 2. Cutpoints
    for &ei in &emit_eq_order {
        let eq = &equations[ei];
        if eq.kind == ErmEqKind::Oprobit {
            let is_main_treat = ei == n_eq - 1 && eq.cut_treat_col.is_some();
            let t_name = eq.cut_treat_name.as_deref().unwrap_or("");
            let t_levels = &eq.cut_treat_levels;
            let nc = eq.n_cuts_per_regime;
            for c_idx in 0..nc {
                let cut_name = format!("cut{}", c_idx + 1);
                if is_main_treat {
                    for &lv in t_levels {
                        let lv_lbl = value_label_maps
                            .get(t_name)
                            .and_then(|m| m.get(&(lv.round() as i64)))
                            .cloned()
                            .unwrap_or_else(|| format!("{lv}"));
                        meta.push(ErmUserParamMeta {
                            eq_name: format!("/{}", eq.name),
                            coef_name: format!("{lv}.{t_name}#c.{cut_name}"),
                            is_var: false,
                            is_corr: false,
                            is_slope: false,
                            label_lines: vec![lv_lbl.clone()],
                            group_header: Some(format!("{t_name}#c.{cut_name}")),
                            row_label: lv_lbl,
                            is_omitted: false,
                        });
                    }
                } else {
                    meta.push(ErmUserParamMeta {
                        eq_name: format!("/{}", eq.name),
                        coef_name: cut_name.clone(),
                        is_var: false,
                        is_corr: false,
                        is_slope: false,
                        label_lines: vec![cut_name.clone()],
                        group_header: None,
                        row_label: cut_name,
                        is_omitted: false,
                    });
                }
            }
        }
    }
    // 3. Error variances
    if main_sigma_idx[0] != usize::MAX {
        let main_name = &equations[n_eq - 1].name;
        let lbl = format!("var(e.{main_name})");
        let disp_lbl = format!("var(e.{})", abbrev_stata(main_name, 6));
        if po_var_combos.len() > 1 {
            let hdr = combo_hdr(&po_var_facs);
            for combo in po_var_combos {
                let rl = combo_lbl(&po_var_facs, combo);
                let cn = po_var_facs
                    .iter()
                    .zip(combo.iter())
                    .map(|(f, &v)| format!("{v}.{}", f.name))
                    .collect::<Vec<_>>()
                    .join("#");
                meta.push(ErmUserParamMeta {
                    eq_name: format!("/{lbl}"),
                    coef_name: cn,
                    is_var: true,
                    is_corr: false,
                    is_slope: false,
                    label_lines: vec![rl.clone()],
                    group_header: Some(hdr.clone()),
                    row_label: rl,
                    is_omitted: false,
                });
            }
        } else {
            meta.push(ErmUserParamMeta {
                eq_name: "/".to_string(),
                coef_name: lbl.clone(),
                is_var: true,
                is_corr: false,
                is_slope: false,
                label_lines: vec![disp_lbl.clone()],
                group_header: None,
                row_label: disp_lbl,
                is_omitted: false,
            });
        }
    }
    for ei in (0..(n_eq - 1)).rev() {
        if aux_sigma_idx[ei].is_some() {
            let lbl = format!("var(e.{})", equations[ei].name);
            let disp_lbl = format!("var(e.{})", abbrev_stata(&equations[ei].name, 6));
            meta.push(ErmUserParamMeta {
                eq_name: "/".to_string(),
                coef_name: lbl.clone(),
                is_var: true,
                is_corr: false,
                is_slope: false,
                label_lines: vec![disp_lbl.clone()],
                group_header: None,
                row_label: disp_lbl,
                is_omitted: false,
            });
        }
    }
    // 4. Error correlations
    for (pos_a, &ea) in emit_eq_order.iter().enumerate() {
        for &eb in emit_eq_order.iter().skip(pos_a + 1) {
            let (first, second) = (eb, ea); // Stata prints corr(e.aux, e.main)
            let is_main_pair = ea == n_eq - 1 || eb == n_eq - 1;
            let p1 = format!("e.{}", equations[first].name);
            let p2 = format!("e.{}", equations[second].name);
            let lbl = format!("corr({p1}, {p2})");
            if is_main_pair && po_corr_combos.len() > 1 {
                let hdr = combo_hdr(&po_corr_facs);
                for combo in po_corr_combos {
                    let rl = combo_lbl(&po_corr_facs, combo);
                    let cn = po_corr_facs
                        .iter()
                        .zip(combo.iter())
                        .map(|(f, &v)| format!("{v}.{}", f.name))
                        .collect::<Vec<_>>()
                        .join("#");
                    meta.push(ErmUserParamMeta {
                        eq_name: format!("/{lbl}"),
                        coef_name: cn,
                        is_var: false,
                        is_corr: true,
                        is_slope: false,
                        label_lines: vec![rl.clone()],
                        group_header: Some(hdr.clone()),
                        row_label: rl,
                        is_omitted: false,
                    });
                }
            } else {
                let lines = corr_label_lines(&lbl, &p1, &p2);
                meta.push(ErmUserParamMeta {
                    eq_name: "/".to_string(),
                    coef_name: lbl.clone(),
                    is_var: false,
                    is_corr: true,
                    is_slope: false,
                    label_lines: lines,
                    group_header: None,
                    row_label: lbl,
                    is_omitted: false,
                });
            }
        }
    }
    // 5. RE variances and correlations
    if !re_eqs.is_empty() {
        let pnm = panel_name.unwrap_or("panel");
        let re_emit: Vec<usize> = emit_eq_order
            .iter()
            .copied()
            .filter(|ei| re_eqs.contains(ei))
            .collect();
        for &ei in &re_emit {
            let rn = format_re_name(&equations[ei].name, pnm);
            let lbl = format!("var({rn})");
            meta.push(ErmUserParamMeta {
                eq_name: "/".to_string(),
                coef_name: format!("var({}[{pnm}])", equations[ei].name),
                is_var: true,
                is_corr: false,
                is_slope: false,
                label_lines: vec!["var(".to_string(), format!("{rn})")],
                group_header: None,
                row_label: lbl,
                is_omitted: false,
            });
        }
        for (pa, &ea) in re_emit.iter().enumerate() {
            for &eb in re_emit.iter().skip(pa + 1) {
                let (first, second) = (eb, ea);
                let rn1 = format_re_name(&equations[first].name, pnm);
                let rn2 = format_re_name(&equations[second].name, pnm);
                let lbl = format!("corr({rn1}, {rn2})");
                let lines = vec!["corr(".to_string(), format!("{rn1},"), format!("{rn2})")];
                meta.push(ErmUserParamMeta {
                    eq_name: "/".to_string(),
                    coef_name: format!(
                        "corr({}[{pnm}], {}[{pnm}])",
                        equations[first].name, equations[second].name
                    ),
                    is_var: false,
                    is_corr: true,
                    is_slope: false,
                    label_lines: lines,
                    group_header: None,
                    row_label: lbl,
                    is_omitted: false,
                });
            }
        }
    }
    meta
}

// ---------------------------------------------------------------------------
// 7. Public fit_erm entry point
// ---------------------------------------------------------------------------

pub struct ErmBuildInput {
    pub cmd: ErmCmdKind,
    pub equations: Vec<ErmEqSpec>, // already topologically sorted, main last
    pub select_idx: Option<usize>,
    pub treatment: Option<ErmTreatmentInfo>,
    pub po_factors: Vec<ErmPoFactor>,
    pub po_var_combos: Vec<Vec<f64>>,
    pub po_corr_combos: Vec<Vec<f64>>,
    pub sample_rows: Vec<usize>,
    pub sample_mask: Vec<bool>,
    pub weights: Vec<f64>,
    pub wtype: Option<String>,
    pub wexp: Option<String>,
    pub cluster_col: Option<usize>,
    pub cluster_name: Option<String>,
    pub opts: ErmFitOptions,
    pub value_label_maps: HashMap<String, HashMap<i64, String>>,
    pub tsel_ll: Option<String>,
    pub tsel_ul: Option<String>,
}

pub fn fit_erm(ds: &Dataset, mut input: ErmBuildInput) -> Result<ErmFittedModel, String> {
    let n_eq = input.equations.len();
    let main_idx = n_eq - 1;
    let n_s = input.sample_rows.len();
    if n_s == 0 {
        return Err(rc_err(2000, "no observations"));
    }

    // Assign parameter blocks in `theta`
    let mut pos = 0usize;
    let mut coef_starts = Vec::with_capacity(n_eq);
    for eq in &mut input.equations {
        eq.coef_start = pos;
        eq.coef_len = eq.terms.len();
        coef_starts.push(pos);
        pos += eq.coef_len;
    }
    let mut cut_starts = Vec::with_capacity(n_eq);
    let mut cut_lens = Vec::with_capacity(n_eq);
    let mut n_cuts_per_regime = Vec::with_capacity(n_eq);
    for (ei, eq) in input.equations.iter_mut().enumerate() {
        eq.cut_start = pos;
        if eq.kind == ErmEqKind::Oprobit {
            let nc = eq.categories.len().saturating_sub(1);
            let n_reg = if ei == main_idx && eq.cut_treat_col.is_some() {
                eq.cut_treat_levels.len().max(1)
            } else {
                1
            };
            eq.n_cuts_per_regime = nc;
            eq.cut_len = nc * n_reg;
            pos += eq.cut_len;
        } else {
            eq.n_cuts_per_regime = 0;
            eq.cut_len = 0;
        }
        cut_starts.push(eq.cut_start);
        cut_lens.push(eq.cut_len);
        n_cuts_per_regime.push(eq.n_cuts_per_regime);
    }

    let n_var_regimes = input.po_var_combos.len().max(1);
    let n_corr_regimes = input.po_corr_combos.len().max(1);

    let sigma_start = pos;
    let mut aux_sigma_idx = vec![None; n_eq];
    for (ei, eq) in input.equations.iter().enumerate().take(main_idx) {
        if matches!(eq.kind, ErmEqKind::Linear | ErmEqKind::TobitSelect) {
            aux_sigma_idx[ei] = Some(pos - sigma_start);
            pos += 1;
        }
    }
    let main_sigma_idx = if matches!(input.equations[main_idx].kind, ErmEqKind::Linear | ErmEqKind::Interval) {
        let mut idxs = Vec::with_capacity(n_var_regimes);
        for _ in 0..n_var_regimes {
            idxs.push(pos - sigma_start);
            pos += 1;
        }
        idxs
    } else {
        vec![usize::MAX; n_var_regimes]
    };
    let corr_start = pos;
    let shared_corr_count = main_idx * main_idx.saturating_sub(1) / 2;
    let main_corr_per_combo = main_idx;
    let corr_len = shared_corr_count + n_corr_regimes * main_corr_per_combo;
    pos += corr_len;

    let re_eqs: Vec<usize> = if input.cmd.is_xt() {
        input
            .equations
            .iter()
            .enumerate()
            .filter_map(|(i, e)| if e.has_re { Some(i) } else { None })
            .collect()
    } else {
        Vec::new()
    };
    let q = re_eqs.len();
    let re_sigma_start = pos;
    pos += q;
    let re_corr_start = pos;
    let re_corr_len = q * q.saturating_sub(1) / 2;
    pos += re_corr_len;
    let n_theta = pos;

    // Pre-map regression coefficients and cutpoints to theta indices so explicit user
    // constraints can protect columns from `_rmcoll` and switch equations touching `cut2+`
    // to direct ascending cutpoint parameterization.
    let emit_eq_order: Vec<usize> = std::iter::once(main_idx)
        .chain((0..main_idx).rev())
        .collect();
    let mut user_to_theta_pre: Vec<Option<usize>> = Vec::new();
    let mut user_to_cut_pre: Vec<Option<(usize, usize)>> = Vec::new();
    for &ei in &emit_eq_order {
        let eq = &input.equations[ei];
        for j in 0..eq.coef_len {
            user_to_theta_pre.push(Some(eq.coef_start + j));
            user_to_cut_pre.push(None);
        }
    }
    for &ei in &emit_eq_order {
        let eq = &input.equations[ei];
        if eq.kind == ErmEqKind::Oprobit {
            let is_main_treat = ei == main_idx && eq.cut_treat_col.is_some();
            let nc = eq.n_cuts_per_regime;
            for c_idx in 0..nc {
                let n_reg = if is_main_treat {
                    eq.cut_treat_levels.len()
                } else {
                    1
                };
                for reg in 0..n_reg {
                    user_to_theta_pre.push(Some(eq.cut_start + reg * nc + c_idx));
                    user_to_cut_pre.push(Some((ei, c_idx)));
                }
            }
        }
    }
    let mut user_constrained_theta: std::collections::HashSet<usize> =
        std::collections::HashSet::new();
    for c in &input.opts.constraints {
        for &(ui, cv) in &c.coeffs {
            if cv == 0.0 {
                continue;
            }
            if let Some(Some(ti)) = user_to_theta_pre.get(ui) {
                user_constrained_theta.insert(*ti);
            }
            if let Some(Some((eq_i, c_idx))) = user_to_cut_pre.get(ui) {
                if *c_idx >= 1 {
                    input.equations[*eq_i].direct_cuts = true;
                }
            }
        }
    }
    let direct_cuts_vec: Vec<bool> = input.equations.iter().map(|e| e.direct_cuts).collect();

    // Cache design matrices, outcomes, selection flags, regimes, and panel grouping.
    let mut x_mats = vec![Vec::with_capacity(n_s); n_eq];
    let mut offsets = vec![Vec::with_capacity(n_s); n_eq];
    let mut y_vals = vec![vec![0.0; n_s]; n_eq];
    let mut yu_vals = vec![0.0; n_s];
    let mut y_cats = vec![vec![0usize; n_s]; n_eq];
    let mut selected = vec![true; n_s];
    let mut tobit_cens = vec![0i8; n_s];
    let mut tobit_ll = vec![-INF_BOUND; n_s];
    let mut tobit_ul = vec![INF_BOUND; n_s];
    let mut main_cens = vec![0i8; n_s];
    let mut var_regime = vec![0usize; n_s];
    let mut corr_regime = vec![0usize; n_s];
    let mut cut_regime = vec![0usize; n_s];

    let po_var_facs: Vec<&ErmPoFactor> = input.po_factors.iter().filter(|f| f.varies_var).collect();
    let po_corr_facs: Vec<&ErmPoFactor> = input.po_factors.iter().filter(|f| f.varies_corr).collect();
    let mut n_sel_cnt = 0usize;
    let mut n_non_cnt = 0usize;
    let mut n_uncens = 0usize;
    let mut n_left = 0usize;
    let mut n_right = 0usize;
    let mut n_int = 0usize;

    for (s_idx, &row) in input.sample_rows.iter().enumerate() {
        // Selection status
        if let Some(si) = input.select_idx {
            let seq = &input.equations[si];
            match &seq.role {
                ErmEqRole::Select => {
                    let v = ds.rows[row][seq.depvar_col].as_number().unwrap_or(0.0);
                    selected[s_idx] = (v - seq.categories[seq.categories.len() - 1]).abs() < 1e-9;
                }
                ErmEqRole::TobitSelect { ll, ul, .. } => {
                    let v = ds.rows[row][seq.depvar_col].as_number().unwrap_or(f64::NAN);
                    let ll_v = ll.as_ref().and_then(|b| b.eval(ds, row, None));
                    let ul_v = ul.as_ref().and_then(|b| b.eval(ds, row, None));
                    if let Some(lv) = ll_v {
                        tobit_ll[s_idx] = lv;
                    }
                    if let Some(uv) = ul_v {
                        tobit_ul[s_idx] = uv;
                    }
                    if let Some(lv) = ll_v {
                        if v <= lv + 1e-12 {
                            tobit_cens[s_idx] = -1;
                            selected[s_idx] = false;
                        }
                    }
                    if selected[s_idx] {
                        if let Some(uv) = ul_v {
                            if v >= uv - 1e-12 {
                                tobit_cens[s_idx] = 1;
                                selected[s_idx] = false;
                            }
                        }
                    }
                }
                _ => {}
            }
            if selected[s_idx] {
                n_sel_cnt += 1;
            } else {
                n_non_cnt += 1;
            }
        }
        // PO regimes
        if !po_var_facs.is_empty() && n_var_regimes > 1 {
            let vals: Vec<f64> = po_var_facs
                .iter()
                .map(|f| ds.rows[row][f.col].as_number().unwrap_or(0.0))
                .collect();
            if let Some(pos_r) = input.po_var_combos.iter().position(|c| {
                c.len() == vals.len() && c.iter().zip(vals.iter()).all(|(a, b)| (a - b).abs() < 1e-9)
            }) {
                var_regime[s_idx] = pos_r;
            }
        }
        if !po_corr_facs.is_empty() && n_corr_regimes > 1 {
            let vals: Vec<f64> = po_corr_facs
                .iter()
                .map(|f| ds.rows[row][f.col].as_number().unwrap_or(0.0))
                .collect();
            if let Some(pos_r) = input.po_corr_combos.iter().position(|c| {
                c.len() == vals.len() && c.iter().zip(vals.iter()).all(|(a, b)| (a - b).abs() < 1e-9)
            }) {
                corr_regime[s_idx] = pos_r;
            }
        }
        if let Some(tcol) = input.equations[main_idx].cut_treat_col {
            let tv = ds.rows[row][tcol].as_number().unwrap_or(0.0);
            if let Some(p_t) = input.equations[main_idx]
                .cut_treat_levels
                .iter()
                .position(|&lv| (lv - tv).abs() < 1e-9)
            {
                cut_regime[s_idx] = p_t;
            }
        }
        for (ei, eq) in input.equations.iter().enumerate() {
            let mut xrow = Vec::with_capacity(eq.terms.len());
            for term in &eq.terms {
                xrow.push(term.eval(ds, row, None).unwrap_or(0.0));
            }
            x_mats[ei].push(xrow);
            let off = eq
                .offset_col
                .and_then(|c| ds.rows[row][c].as_number())
                .unwrap_or(0.0);
            offsets[ei].push(off);
            let is_main = ei == main_idx;
            if is_main && !selected[s_idx] {
                continue;
            }
            match eq.kind {
                ErmEqKind::Linear | ErmEqKind::TobitSelect => {
                    if let Some(yv) = ds.rows[row][eq.depvar_col].as_number() {
                        y_vals[ei][s_idx] = yv;
                    }
                }
                ErmEqKind::Interval => {
                    let yl = ds.rows[row][eq.depvar_col].as_number();
                    let yu = eq.depvar_u_col.and_then(|c| ds.rows[row][c].as_number());
                    match (yl, yu) {
                        (Some(a), Some(b)) if a > b + 1e-12 => {
                            return Err(rc_err(
                                459,
                                "lower bound is greater than upper bound in some observations",
                            ));
                        }
                        (Some(a), Some(b)) if (a - b).abs() < 1e-12 => {
                            main_cens[s_idx] = 0;
                            y_vals[ei][s_idx] = a;
                            yu_vals[s_idx] = b;
                            n_uncens += 1;
                        }
                        (None, Some(b)) => {
                            main_cens[s_idx] = -1;
                            y_vals[ei][s_idx] = -INF_BOUND;
                            yu_vals[s_idx] = b;
                            n_left += 1;
                        }
                        (Some(a), None) => {
                            main_cens[s_idx] = 1;
                            y_vals[ei][s_idx] = a;
                            yu_vals[s_idx] = INF_BOUND;
                            n_right += 1;
                        }
                        (Some(a), Some(b)) => {
                            main_cens[s_idx] = 2;
                            y_vals[ei][s_idx] = a;
                            yu_vals[s_idx] = b;
                            n_int += 1;
                        }
                        (None, None) => {
                            // Should already be excluded unless nonselected
                        }
                    }
                }
                ErmEqKind::Probit | ErmEqKind::Oprobit => {
                    if let Some(yv) = ds.rows[row][eq.depvar_col].as_number() {
                        if let Some(ci) = eq.categories.iter().position(|&c| (c - yv).abs() < 1e-9) {
                            y_cats[ei][s_idx] = ci;
                        }
                    }
                }
            }
        }
    }

    // Build panels for xt*
    let mut panels: Vec<Vec<usize>> = Vec::new();
    let mut obs_panel_ids = None;
    if input.cmd.is_xt() {
        let pcol = input
            .opts
            .panel_col
            .ok_or_else(|| rc_err(459, "panel variable not set\n    Use xtset varname to declare the panel variable."))?;
        let mut map: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
        let mut pids = Vec::with_capacity(n_s);
        for (s_idx, &row) in input.sample_rows.iter().enumerate() {
            let key = crate::regression::cell_key_string(&ds.rows[row][pcol]);
            let pid = if let Some(&id) = map.get(&key) {
                id
            } else {
                let id = panels.len();
                panels.push(Vec::new());
                map.insert(key, id);
                id
            };
            panels[pid].push(s_idx);
            pids.push(pid);
        }
        obs_panel_ids = Some(pids);
    }

    let all_linear_panel = input.cmd.is_xt()
        && input.equations.iter().all(|e| e.kind == ErmEqKind::Linear)
        && input.select_idx.is_none()
        && n_var_regimes == 1
        && n_corr_regimes == 1;

    let (re_nodes, re_weights) = gauss_hermite_prob(input.opts.re_pts.clamp(3, 30));
    let re_log_w: Vec<f64> = re_weights.iter().map(|&w| w.max(1e-300).ln()).collect();

    let cache = ErmCache {
        n_eq,
        main_idx,
        eq_kinds: input.equations.iter().map(|e| e.kind).collect(),
        x_mats,
        offsets,
        y_vals,
        yu_vals,
        y_cats,
        selected,
        tobit_cens,
        tobit_ll,
        tobit_ul,
        main_cens,
        var_regime,
        corr_regime,
        cut_regime,
        weights: input.weights.clone(),
        panels: panels.clone(),
        re_eqs: re_eqs.clone(),
        all_linear_panel,
        coef_starts: coef_starts.clone(),
        cut_starts: cut_starts.clone(),
        cut_lens: cut_lens.clone(),
        n_cuts_per_regime: n_cuts_per_regime.clone(),
        direct_cuts: direct_cuts_vec,
        sigma_start,
        corr_start,
        shared_corr_count,
        main_corr_per_combo,
        aux_sigma_idx: aux_sigma_idx.clone(),
        main_sigma_idx: main_sigma_idx.clone(),
        re_sigma_start,
        re_corr_start,
        n_var_regimes,
        n_corr_regimes,
        tri_pts: input.opts.tri_pts,
        int_pts: input.opts.int_pts,
        re_nodes,
        re_log_w,
        re_method_adaptive: input.opts.re_method != "ghermite",
    };

    // `_rmcoll` QR pre-sweep for perfectly collinear covariates (unless `collinear` is requested).
    // User-constrained columns are placed first and protected; constants precede non-constants
    // so constant variables are omitted rather than `_cons`.
    let mut omitted_theta = vec![false; n_theta];
    let mut collin_notes: Vec<String> = Vec::new();
    if !input.opts.collinear {
        for (ei, eq) in input.equations.iter().enumerate() {
            let k = eq.coef_len;
            if k == 0 {
                continue;
            }
            let is_main = ei == main_idx;
            let rows_idx: Vec<usize> = (0..n_s)
                .filter(|&s| !is_main || cache.selected[s])
                .collect();
            if rows_idx.is_empty() {
                continue;
            }
            let mut col_order: Vec<usize> = Vec::with_capacity(k);
            for (j, disp) in eq.term_displays.iter().enumerate() {
                if disp.is_cons && user_constrained_theta.contains(&(eq.coef_start + j)) {
                    col_order.push(j);
                }
            }
            for (j, disp) in eq.term_displays.iter().enumerate() {
                if !disp.is_cons && user_constrained_theta.contains(&(eq.coef_start + j)) {
                    col_order.push(j);
                }
            }
            for (j, disp) in eq.term_displays.iter().enumerate() {
                if disp.is_cons && !user_constrained_theta.contains(&(eq.coef_start + j)) {
                    col_order.push(j);
                }
            }
            for (j, disp) in eq.term_displays.iter().enumerate() {
                if !disp.is_cons && !user_constrained_theta.contains(&(eq.coef_start + j)) {
                    col_order.push(j);
                }
            }
            let mut a_mat: Vec<Vec<f64>> = Vec::with_capacity(rows_idx.len());
            for &s in &rows_idx {
                let sw = cache.weights[s].max(0.0).sqrt();
                let row_x: Vec<f64> = col_order
                    .iter()
                    .map(|&j| cache.x_mats[ei][s][j] * sw)
                    .collect();
                a_mat.push(row_x);
            }
            let dummy_y = vec![0.0; rows_idx.len()];
            let (_, r_mat, rank) = crate::regression::solve_ols_qr(a_mat, dummy_y);
            if rank < k {
                for (pos_c, &j) in col_order.iter().enumerate() {
                    if r_mat[pos_c][pos_c] == 0.0 {
                        let ti = eq.coef_start + j;
                        if user_constrained_theta.contains(&ti) {
                            continue;
                        }
                        omitted_theta[ti] = true;
                        collin_notes.push(format!(
                            "note: {} omitted because of collinearity",
                            eq.term_displays[j].coef_name
                        ));
                    }
                }
            }
        }
    }

    // Equation-by-equation warm start (restricted to non-omitted columns)
    let mut theta0 = vec![0.0; n_theta];
    let mut resids_init: Vec<Option<Vec<f64>>> = vec![None; n_eq];
    for (ei, eq) in input.equations.iter().enumerate() {
        let is_main = ei == main_idx;
        let rows_idx: Vec<usize> = (0..n_s)
            .filter(|&s| !is_main || cache.selected[s])
            .collect();
        let active_cols: Vec<usize> = (0..eq.coef_len)
            .filter(|&j| !omitted_theta[eq.coef_start + j])
            .collect();
        let xs: Vec<Vec<f64>> = rows_idx
            .iter()
            .map(|&s| active_cols.iter().map(|&j| cache.x_mats[ei][s][j]).collect())
            .collect();
        match eq.kind {
            ErmEqKind::Linear => {
                let ys: Vec<f64> = rows_idx
                    .iter()
                    .map(|&s| cache.y_vals[ei][s] - cache.offsets[ei][s])
                    .collect();
                let (beta, res, sd) = fit_ols_init(&xs, &ys);
                for (pos_a, &j) in active_cols.iter().enumerate() {
                    theta0[eq.coef_start + j] = beta[pos_a];
                }
                let full_res = {
                    let mut v = vec![0.0; n_s];
                    for (pos_r, &s) in rows_idx.iter().enumerate() {
                        v[s] = res[pos_r];
                    }
                    v
                };
                resids_init[ei] = Some(full_res);
                if is_main {
                    for &si in &main_sigma_idx {
                        theta0[sigma_start + si] = sd.max(1e-3).ln();
                    }
                } else if let Some(si) = aux_sigma_idx[ei] {
                    theta0[sigma_start + si] = sd.max(1e-3).ln();
                }
            }
            ErmEqKind::Interval => {
                let ys: Vec<f64> = rows_idx
                    .iter()
                    .map(|&s| {
                        let a = cache.y_vals[ei][s];
                        let b = cache.yu_vals[s];
                        let mid = match cache.main_cens[s] {
                            0 => a,
                            -1 => b - 0.25,
                            1 => a + 0.25,
                            _ => 0.5 * (a + b),
                        };
                        mid - cache.offsets[ei][s]
                    })
                    .collect();
                let (beta, res, sd) = fit_ols_init(&xs, &ys);
                for (pos_a, &j) in active_cols.iter().enumerate() {
                    theta0[eq.coef_start + j] = beta[pos_a];
                }
                for &si in &main_sigma_idx {
                    theta0[sigma_start + si] = sd.max(1e-3).ln();
                }
                let mut v = vec![0.0; n_s];
                for (pos_r, &s) in rows_idx.iter().enumerate() {
                    v[s] = res[pos_r];
                }
                resids_init[ei] = Some(v);
            }
            ErmEqKind::TobitSelect => {
                let unc: Vec<usize> = rows_idx
                    .iter()
                    .copied()
                    .filter(|&s| cache.tobit_cens[s] == 0)
                    .collect();
                let xs_u: Vec<Vec<f64>> = unc
                    .iter()
                    .map(|&s| active_cols.iter().map(|&j| cache.x_mats[ei][s][j]).collect())
                    .collect();
                let ys_u: Vec<f64> = unc
                    .iter()
                    .map(|&s| cache.y_vals[ei][s] - cache.offsets[ei][s])
                    .collect();
                let (beta, _, sd) = fit_ols_init(&xs_u, &ys_u);
                for (pos_a, &j) in active_cols.iter().enumerate() {
                    theta0[eq.coef_start + j] = beta[pos_a];
                }
                if let Some(si) = aux_sigma_idx[ei] {
                    theta0[sigma_start + si] = sd.max(1e-3).ln();
                }
            }
            ErmEqKind::Probit => {
                let ys: Vec<usize> = rows_idx.iter().map(|&s| cache.y_cats[ei][s]).collect();
                let beta = fit_probit_init(&xs, &ys);
                for (pos_a, &j) in active_cols.iter().enumerate() {
                    theta0[eq.coef_start + j] = beta[pos_a];
                }
            }
            ErmEqKind::Oprobit => {
                let ys: Vec<usize> = rows_idx.iter().map(|&s| cache.y_cats[ei][s]).collect();
                let (beta, cut_raw) = fit_oprobit_init(&xs, &ys, eq.categories.len());
                for (pos_a, &j) in active_cols.iter().enumerate() {
                    theta0[eq.coef_start + j] = beta[pos_a];
                }
                let n_reg = if is_main && eq.cut_treat_col.is_some() {
                    eq.cut_treat_levels.len().max(1)
                } else {
                    1
                };
                for reg in 0..n_reg {
                    let mut cur = 0.0;
                    for (c, &cv) in cut_raw.iter().enumerate() {
                        if eq.direct_cuts {
                            cur = if c == 0 {
                                cv
                            } else {
                                cur + cv.clamp(-12.0, 12.0).exp()
                            };
                            theta0[eq.cut_start + reg * eq.n_cuts_per_regime + c] = cur;
                        } else {
                            theta0[eq.cut_start + reg * eq.n_cuts_per_regime + c] = cv;
                        }
                    }
                }
            }
        }
    }

    // Warm-start RE variances by splitting residual variance 50/50 for linear eqs, sd=0.5 for discrete.
    if q > 0 {
        for (ri, &ei) in re_eqs.iter().enumerate() {
            if let Some(si) = aux_sigma_idx[ei] {
                let sd = theta0[sigma_start + si].exp();
                theta0[re_sigma_start + ri] = (0.5 * sd).max(0.05).ln();
                theta0[sigma_start + si] = (0.85 * sd).max(0.05).ln();
            } else if ei == main_idx && main_sigma_idx[0] != usize::MAX {
                let sd = theta0[sigma_start + main_sigma_idx[0]].exp();
                theta0[re_sigma_start + ri] = (0.5 * sd).max(0.05).ln();
                for &mi in &main_sigma_idx {
                    theta0[sigma_start + mi] = (0.85 * sd).max(0.05).ln();
                }
            } else {
                theta0[re_sigma_start + ri] = 0.5_f64.ln();
            }
        }
    }

    // Quick empirical correlation warm-start for pairs of linear residuals
    let mut r_init = vec![vec![0.0; n_eq]; n_eq];
    for (i, row) in r_init.iter_mut().enumerate().take(n_eq) {
        row[i] = 1.0;
    }
    for i in 0..n_eq {
        for j in (i + 1)..n_eq {
            if let (Some(ri), Some(rj)) = (&resids_init[i], &resids_init[j]) {
                let mut num = 0.0;
                let mut d1 = 0.0;
                let mut d2 = 0.0;
                for s in 0..n_s {
                    if (i == main_idx || j == main_idx) && !cache.selected[s] {
                        continue;
                    }
                    num += ri[s] * rj[s];
                    d1 += ri[s] * ri[s];
                    d2 += rj[s] * rj[s];
                }
                if d1 > 0.0 && d2 > 0.0 {
                    let c = (num / (d1 * d2).sqrt()).clamp(-0.6, 0.6);
                    r_init[i][j] = c;
                    r_init[j][i] = c;
                }
            }
        }
    }
    let raw_c = raw_from_corr(&r_init);
    theta0[corr_start..corr_start + shared_corr_count]
        .copy_from_slice(&raw_c[..shared_corr_count]);
    for cr in 0..n_corr_regimes {
        for k in 0..main_corr_per_combo {
            theta0[corr_start + shared_corr_count + cr * main_corr_per_combo + k] =
                raw_c[shared_corr_count + k];
        }
    }

    // Build user metadata
    let mut user_meta = build_user_meta(
        &input.equations,
        &aux_sigma_idx,
        &main_sigma_idx,
        &input.po_factors,
        &input.po_var_combos,
        &input.po_corr_combos,
        &re_eqs,
        input.opts.panel_name.as_deref(),
        &input.value_label_maps,
    );
    let n_user = user_meta.len();
    for (ui, opt_ti) in user_to_theta_pre.iter().enumerate() {
        if let Some(ti) = opt_ti {
            if omitted_theta[*ti] && ui < n_user {
                user_meta[ui].is_omitted = true;
            }
        }
    }
    let slope_user_indices: Vec<usize> = user_meta
        .iter()
        .enumerate()
        .filter_map(|(i, m)| if m.is_slope && !m.is_omitted { Some(i) } else { None })
        .collect();

    // Handle general linear constraints and omitted-column zero-pins via Gauss-Jordan RREF
    // on `[C | d]` across regression coefficients and cutpoints.
    let has_omitted = omitted_theta.iter().any(|&o| o);
    let mut constr_t0 = vec![0.0; n_theta];
    let mut constr_basis: Option<Vec<Vec<f64>>> = None;
    let mut cns_mat: Option<(usize, usize, Vec<f64>)> = None;
    if !input.opts.constraints.is_empty() || has_omitted {
        let mut user_to_theta: Vec<Option<usize>> = vec![None; n_user];
        for (ui, &opt_ti) in user_to_theta_pre.iter().enumerate().take(n_user) {
            user_to_theta[ui] = opt_ti;
        }
        // Build user-space `Cns` matrix `[C | r]` (explicit user constraints only)
        // and theta-space augmented system `[A | d]` (user constraints + omitted zero-pins).
        let mut aug: Vec<Vec<f64>> = Vec::new();
        let mut cns_data: Vec<f64> = Vec::new();
        let mut cns_rows = 0usize;
        for c in &input.opts.constraints {
            let mut row_u = vec![0.0; n_user + 1];
            let mut row_t = vec![0.0; n_theta + 1];
            let mut has_any = false;
            for &(ui, cv) in &c.coeffs {
                if ui >= n_user || cv == 0.0 {
                    continue;
                }
                let ti = user_to_theta[ui].ok_or_else(|| {
                    rc_err(198, format!("constraint on parameter '{}' is not supported", user_meta[ui].coef_name))
                })?;
                row_u[ui] += cv;
                row_t[ti] += cv;
                has_any = true;
            }
            if has_any {
                row_u[n_user] = c.rhs;
                row_t[n_theta] = c.rhs;
                cns_data.extend_from_slice(&row_u);
                cns_rows += 1;
                aug.push(row_t);
            }
        }
        if cns_rows > 0 {
            cns_mat = Some((cns_rows, n_user + 1, cns_data));
        }
        for (ti, &is_om) in omitted_theta.iter().enumerate() {
            if is_om {
                let mut row_t = vec![0.0; n_theta + 1];
                row_t[ti] = 1.0;
                aug.push(row_t);
            }
        }
        // Gauss-Jordan RREF with partial pivoting on `aug`.
        let m_c = aug.len();
        let mut pivot_row = 0usize;
        let mut pivot_cols: Vec<usize> = Vec::new();
        for col in 0..n_theta {
            if pivot_row >= m_c {
                break;
            }
            let mut best_r = pivot_row;
            let mut best_abs = aug[pivot_row][col].abs();
            for (r, row_r) in aug.iter().enumerate().skip(pivot_row + 1) {
                let av = row_r[col].abs();
                if av > best_abs {
                    best_abs = av;
                    best_r = r;
                }
            }
            if best_abs < 1e-12 {
                continue;
            }
            aug.swap(pivot_row, best_r);
            let piv = aug[pivot_row][col];
            for cell in &mut aug[pivot_row][col..=n_theta] {
                *cell /= piv;
            }
            for r in 0..m_c {
                if r == pivot_row {
                    continue;
                }
                let fac = aug[r][col];
                if fac.abs() > 1e-15 {
                    let piv_slice = aug[pivot_row][col..=n_theta].to_vec();
                    for (dst, &pv) in aug[r][col..=n_theta].iter_mut().zip(piv_slice.iter()) {
                        *dst -= fac * pv;
                    }
                }
            }
            pivot_cols.push(col);
            pivot_row += 1;
        }
        // Check inconsistency on remaining zero rows.
        for row_r in aug.iter().skip(pivot_row) {
            if row_r[n_theta].abs() > 1e-10 {
                return Err(rc_err(412, "constraints are inconsistent"));
            }
        }
        if !pivot_cols.is_empty() {
            let free_cols: Vec<usize> = (0..n_theta).filter(|c| !pivot_cols.contains(c)).collect();
            let mut basis = vec![vec![0.0; free_cols.len()]; n_theta];
            for (fk, &fc) in free_cols.iter().enumerate() {
                basis[fc][fk] = 1.0;
            }
            for (ri, &pc) in pivot_cols.iter().enumerate() {
                constr_t0[pc] = aug[ri][n_theta];
                for (fk, &fc) in free_cols.iter().enumerate() {
                    let val = -aug[ri][fc];
                    if val.abs() > 1e-15 {
                        basis[pc][fk] = val;
                    }
                }
            }
            let reproject = |th: &mut [f64]| {
                for (ri, &pc) in pivot_cols.iter().enumerate() {
                    let mut val = aug[ri][n_theta];
                    for &fc in &free_cols {
                        val -= aug[ri][fc] * th[fc];
                    }
                    th[pc] = val;
                }
            };
            // Project theta0 cleanly via free coordinates (satisfies C * theta = d exactly).
            reproject(&mut theta0);
            // For equations using direct cutpoints, nudge free cutpoints into strict ascending
            // order and reject infeasible cutpoint constraints with r(412).
            for (ei, eq) in input.equations.iter().enumerate() {
                if !eq.direct_cuts || eq.n_cuts_per_regime < 2 {
                    continue;
                }
                let nc = eq.n_cuts_per_regime;
                let n_reg = if ei == main_idx && eq.cut_treat_col.is_some() {
                    eq.cut_treat_levels.len().max(1)
                } else {
                    1
                };
                for reg in 0..n_reg {
                    let start = eq.cut_start + reg * nc;
                    for _pass in 0..(2 * nc) {
                        let mut changed = false;
                        for k in 1..nc {
                            let lo = start + k - 1;
                            let hi = start + k;
                            let gap_before = theta0[hi] - theta0[lo];
                            if gap_before > 0.05 {
                                continue;
                            }
                            if !pivot_cols.contains(&hi) {
                                let old_hi = theta0[hi];
                                theta0[hi] = theta0[lo] + 0.5;
                                reproject(&mut theta0);
                                if theta0[hi] - theta0[lo] > gap_before + 1e-9 {
                                    changed = true;
                                } else {
                                    theta0[hi] = old_hi;
                                    reproject(&mut theta0);
                                }
                            } else if !pivot_cols.contains(&lo) {
                                let old_lo = theta0[lo];
                                theta0[lo] = theta0[hi] - 0.5;
                                reproject(&mut theta0);
                                if theta0[hi] - theta0[lo] > gap_before + 1e-9 {
                                    changed = true;
                                } else {
                                    theta0[lo] = old_lo;
                                    reproject(&mut theta0);
                                }
                            }
                        }
                        if !changed {
                            break;
                        }
                    }
                    for k in 1..nc {
                        let lo = start + k - 1;
                        let hi = start + k;
                        if theta0[hi] <= theta0[lo] + 1e-6 {
                            return Err(rc_err(
                                412,
                                "constrained cutpoints violate strict ascending order",
                            ));
                        }
                    }
                }
            }
            constr_basis = Some(basis);
        }
    }

    let expand_u = |u: &[f64]| -> Vec<f64> {
        if let Some(ref b) = constr_basis {
            let mut th = constr_t0.clone();
            for i in 0..n_theta {
                for (j, &uj) in u.iter().enumerate() {
                    th[i] += b[i][j] * uj;
                }
            }
            th
        } else {
            u.to_vec()
        }
    };
    let u_init: Vec<f64> = if let Some(ref b) = constr_basis {
        let nf = b[0].len();
        let mut ui = vec![0.0; nf];
        for (j, uv) in ui.iter_mut().enumerate().take(nf) {
            if let Some(fc) = (0..n_theta).find(|&i| {
                (b[i][j] - 1.0).abs() < 1e-12
                    && (0..nf).all(|k| k == j || b[i][k].abs() < 1e-12)
            }) {
                *uv = theta0[fc];
            }
        }
        ui
    } else {
        theta0.clone()
    };

    // Per-parameter coordinate scaling so poorly scaled terms (e.g. c.age#c.age)
    // become O(1) in optimizer and finite-difference space.
    let mut theta_scale = vec![1.0; n_theta];
    for (ei, eq) in input.equations.iter().enumerate() {
        let is_main = ei == main_idx;
        for j in 0..eq.coef_len {
            let mut sum_sq = 0.0;
            let mut cnt = 0usize;
            for s in 0..n_s {
                if is_main && !cache.selected[s] {
                    continue;
                }
                let val = cache.x_mats[ei][s][j];
                sum_sq += val * val;
                cnt += 1;
            }
            if cnt > 0 {
                let rms = (sum_sq / cnt as f64).sqrt();
                if rms > 1.0 && rms.is_finite() {
                    theta_scale[eq.coef_start + j] = 1.0 / rms;
                }
            }
        }
    }
    let nf = u_init.len();
    let u_scale: Vec<f64> = if let Some(ref b) = constr_basis {
        (0..nf)
            .map(|j| {
                let s = (0..n_theta)
                    .filter(|&i| b[i][j].abs() > 1e-12)
                    .map(|i| theta_scale[i] / b[i][j].abs())
                    .fold(f64::INFINITY, f64::min);
                if s.is_finite() && s > 0.0 {
                    s
                } else {
                    1.0
                }
            })
            .collect()
    } else {
        theta_scale.clone()
    };
    let expand_v = |v: &[f64]| -> Vec<f64> {
        let u: Vec<f64> = (0..nf).map(|k| v[k] * u_scale[k]).collect();
        expand_u(&u)
    };
    let v_init: Vec<f64> = (0..nf).map(|k| u_init[k] / u_scale[k]).collect();

    let use_threads = n_s >= 400 || !cache.panels.is_empty();
    let use_cached_modes = !cache.panels.is_empty() && !cache.all_linear_panel && cache.re_method_adaptive;
    let mut panel_modes: Option<PanelModeCache> = if use_cached_modes {
        Some(cache.compute_panel_modes(&expand_v(&v_init), None))
    } else {
        None
    };

    let mut ilog = Vec::new();
    let max_it = input.opts.max_iter;
    // Stage 1: BFGS optimization in scaled coordinates (re-centering MVAGH panel modes between 35-iter rounds)
    let (mut v_cur, mut ll_opt, mut ic) = if use_cached_modes {
        let mut vc = v_init.clone();
        let mut best_ll = f64::NEG_INFINITY;
        let mut total_ic = 0usize;
        let round_cap = 35usize;
        let max_rounds = max_it.min(120).div_ceil(round_cap);
        for round in 0..max_rounds {
            let pm_ref = panel_modes.as_ref();
            let obj_r_seq = |v: &[f64]| -> f64 {
                let th = expand_v(v);
                cache.eval_ll_modes(&th, pm_ref)
            };
            let obj_r_par = |v: &[f64]| -> f64 {
                let th = expand_v(v);
                cache.eval_ll_modes_par(&th, pm_ref)
            };
            let rem = max_it.min(120).saturating_sub(total_ic).min(round_cap);
            if rem == 0 {
                break;
            }
            let (v_next, ll_next, it_r) = bfgs_maximize(
                &vc,
                &obj_r_par,
                &obj_r_seq,
                rem,
                true,
                use_threads,
                input.opts.log,
                if round == 0 { Some(&mut ilog) } else { None },
            );
            total_ic += it_r;
            if round > 0 {
                ilog.push(ll_next);
                if input.opts.log {
                    println!("Iteration {total_ic}:  Log likelihood = {:>12.8}", ll_next);
                }
            }
            let delta = (ll_next - best_ll).abs();
            vc = v_next;
            best_ll = ll_next;
            panel_modes = Some(cache.compute_panel_modes(&expand_v(&vc), panel_modes.as_ref()));
            if it_r < rem && delta < 1e-7 * (1.0 + best_ll.abs()) {
                break;
            }
        }
        (vc, best_ll, total_ic)
    } else {
        let obj = |v: &[f64]| -> f64 {
            let th = expand_v(v);
            cache.eval_ll_modes(&th, None)
        };
        bfgs_maximize(&v_init, &obj, &obj, max_it.min(120), false, use_threads, input.opts.log, Some(&mut ilog))
    };

    // Stage 2: Polish with Newton-Raphson (up to 8 iterations) in scaled coordinates, caching final Hessian for VCE.
    let mut cached_nh: Option<Vec<Vec<f64>>> = None;
    let mut cached_g: Option<Vec<f64>> = None;
    if nf <= 60 {
        for _nr_it in 0..8 {
            let pm_ref = panel_modes.as_ref();
            let obj = |v: &[f64]| -> f64 {
                let th = expand_v(v);
                cache.eval_ll_modes(&th, pm_ref)
            };
            let g = numeric_grad(&obj, &v_cur, use_threads);
            let gnorm: f64 = g.iter().map(|val| val * val).sum::<f64>().sqrt();
            if gnorm < 1e-7 * (1.0 + ll_opt.abs()) {
                cached_g = Some(g);
                break;
            }
            let nh = numeric_neg_hess(&obj, &v_cur, use_threads);
            // Levenberg-Marquardt safeguard if negative Hessian not PD
            let mut nh_pd = nh.clone();
            let mut step_opt = None;
            for lam in [0.0, 1e-6, 1e-4, 1e-2, 0.1, 1.0, 10.0] {
                for (i, row) in nh_pd.iter_mut().enumerate().take(nf) {
                    row[i] = nh[i][i] + lam;
                }
                if cholesky_lower_mat(&nh_pd).is_some() {
                    if let Ok(s) = solve_linear_system(&nh_pd, &g) {
                        step_opt = Some(s);
                        break;
                    }
                }
            }
            let Some(step) = step_opt else {
                cached_nh = Some(nh);
                cached_g = Some(g);
                break;
            };
            let decr: f64 = step.iter().zip(g.iter()).map(|(s, gi)| s * gi).sum();
            if decr.is_finite() && (0.0..1e-12).contains(&decr) {
                cached_nh = Some(nh);
                cached_g = Some(g);
                break;
            }
            let mut alpha = 1.0;
            let mut improved = false;
            let mut best_v = v_cur.clone();
            let mut best_ll = ll_opt;
            for _ in 0..12 {
                let vn: Vec<f64> = (0..nf).map(|i| v_cur[i] + alpha * step[i]).collect();
                let ln = obj(&vn);
                if ln.is_finite() && ln > best_ll {
                    best_ll = ln;
                    best_v = vn;
                    improved = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !improved {
                cached_nh = Some(nh);
                cached_g = Some(g);
                break;
            }
            let df = (best_ll - ll_opt).abs();
            let dx: f64 = best_v.iter().zip(v_cur.iter()).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt();
            v_cur = best_v;
            ll_opt = best_ll;
            ic += 1;
            ilog.push(ll_opt);
            if input.opts.log {
                println!("Iteration {ic}:  Log likelihood = {:>12.8}", ll_opt);
            }
            if use_cached_modes && dx > 1e-3 {
                panel_modes = Some(cache.compute_panel_modes(&expand_v(&v_cur), panel_modes.as_ref()));
            }
            if df < 1e-12 * (1.0 + ll_opt.abs()) && dx < 1e-8 {
                if dx < 1e-3 {
                    cached_nh = Some(nh);
                }
                break;
            }
        }
    }

    let theta = expand_v(&v_cur);
    let pm_ref = panel_modes.as_ref();
    let obj_final = |v: &[f64]| -> f64 {
        let th = expand_v(v);
        cache.eval_ll_modes(&th, pm_ref)
    };
    let grad_v = cached_g.unwrap_or_else(|| numeric_grad(&obj_final, &v_cur, use_threads));
    let neg_h_v = cached_nh.unwrap_or_else(|| numeric_neg_hess(&obj_final, &v_cur, use_threads));
    let grad_u: Vec<f64> = (0..nf).map(|a| grad_v[a] / u_scale[a]).collect();
    let v_oim_v = invert_matrix(&neg_h_v).unwrap_or_else(|_| {
        // Fallback ridge inverse if near-singular
        let mut r = neg_h_v.clone();
        for (i, row) in r.iter_mut().enumerate().take(nf) {
            row[i] = row[i].abs().max(1e-6);
        }
        invert_matrix(&r).unwrap_or_else(|_| vec![vec![0.0; nf]; nf])
    });
    let mut v_oim_u = vec![vec![0.0; nf]; nf];
    for a in 0..nf {
        for c in 0..nf {
            v_oim_u[a][c] = u_scale[a] * v_oim_v[a][c] * u_scale[c];
        }
    }

    // Lift V_oim back to full n_theta x n_theta space
    let lift_v = |vu: &[Vec<f64>]| -> Vec<Vec<f64>> {
        if let Some(ref b) = constr_basis {
            let mut out = vec![vec![0.0; n_theta]; n_theta];
            for i in 0..n_theta {
                for j in 0..n_theta {
                    let mut s = 0.0;
                    for a in 0..nf {
                        if b[i][a] == 0.0 {
                            continue;
                        }
                        for c in 0..nf {
                            if b[j][c] == 0.0 {
                                continue;
                            }
                            s += b[i][a] * vu[a][c] * b[j][c];
                        }
                    }
                    out[i][j] = s;
                }
            }
            out
        } else {
            vu.to_vec()
        }
    };
    let v_oim_theta = lift_v(&v_oim_u);

    // Per-unit scores in full theta space (for robust/cluster/opg VCE & margins vce(unconditional))
    let unit_scores = numeric_unit_scores(&cache, &theta, &theta_scale, pm_ref);
    let n_units = unit_scores.len();

    // Determine clustering for VCE
    let mut eff_cluster_name = input.cluster_name.clone();
    if input.cmd.is_xt() && matches!(input.opts.vce, ErmVceSpec::Robust) {
        eff_cluster_name = input.opts.panel_name.clone();
    }

    let mut obs_cluster_ids: Option<Vec<usize>> = None;
    let mut n_clust: Option<usize> = None;
    let is_fweight = input
        .wtype
        .as_deref()
        .is_some_and(|w| w.eq_ignore_ascii_case("fweight"));
    let eff_n_obs: usize = if is_fweight {
        input.weights.iter().sum::<f64>().round() as usize
    } else {
        n_s
    };
    let eff_w_sum = |mask_fn: &dyn Fn(usize) -> bool| -> usize {
        if is_fweight {
            (0..n_s)
                .filter(|&s| mask_fn(s))
                .map(|s| input.weights[s])
                .sum::<f64>()
                .round() as usize
        } else {
            (0..n_s).filter(|&s| mask_fn(s)).count()
        }
    };
    let (v_theta, vce_name, vcetype_label) = match &input.opts.vce {
        ErmVceSpec::Oim => (v_oim_theta.clone(), "oim".to_string(), String::new()),
        ErmVceSpec::Opg => {
            // Project unit scores to u-space, form OPG meat, invert, lift back.
            // For fweight, unit_scores[s] = w_s * s_unw, so divide s_s s_s' by w_s to get sum w_s * s_unw * s_unw'.
            let mut opg = vec![vec![0.0; nf]; nf];
            for (u_idx, s) in unit_scores.iter().enumerate() {
                let w_div = if is_fweight && cache.panels.is_empty() {
                    input.weights[u_idx].max(1.0)
                } else {
                    1.0
                };
                let su: Vec<f64> = if let Some(ref b) = constr_basis {
                    (0..nf).map(|j| (0..n_theta).map(|i| b[i][j] * s[i]).sum()).collect()
                } else {
                    s.clone()
                };
                for a in 0..nf {
                    for c in 0..nf {
                        opg[a][c] += su[a] * su[c] / w_div;
                    }
                }
            }
            let v_opg_u = invert_matrix(&opg).unwrap_or_else(|_| v_oim_u.clone());
            (lift_v(&v_opg_u), "opg".to_string(), "OPG".to_string())
        }
        ErmVceSpec::Robust => {
            let mut meat = vec![vec![0.0; nf]; nf];
            let g_eff = if is_fweight && cache.panels.is_empty() {
                eff_n_obs
            } else {
                n_units
            };
            for (u_idx, s) in unit_scores.iter().enumerate() {
                let w_div = if is_fweight && cache.panels.is_empty() {
                    input.weights[u_idx].max(1.0)
                } else {
                    1.0
                };
                let su: Vec<f64> = if let Some(ref b) = constr_basis {
                    (0..nf).map(|j| (0..n_theta).map(|i| b[i][j] * s[i]).sum()).collect()
                } else {
                    s.clone()
                };
                for a in 0..nf {
                    for c in 0..nf {
                        meat[a][c] += su[a] * su[c] / w_div;
                    }
                }
            }
            let scale = if g_eff > 1 { g_eff as f64 / (g_eff - 1) as f64 } else { 1.0 };
            let v_u = crate::regression::sandwich_matrix(&v_oim_u, &meat, scale);
            if eff_cluster_name.is_some() {
                n_clust = Some(panels.len());
                (lift_v(&v_u), "cluster".to_string(), "Robust".to_string())
            } else {
                (lift_v(&v_u), "robust".to_string(), "Robust".to_string())
            }
        }
        ErmVceSpec::Cluster(cname) => {
            let ccol = input.cluster_col.ok_or_else(|| rc_err(111, format!("variable {cname} not found")))?;
            let mut cmap: HashMap<String, usize> = HashMap::new();
            let mut c_scores: Vec<Vec<f64>> = Vec::new();
            let mut cids = Vec::with_capacity(n_s);
            for (s_idx, &row) in input.sample_rows.iter().enumerate() {
                let key = crate::regression::cell_key_string(&ds.rows[row][ccol]);
                let cid = if let Some(&id) = cmap.get(&key) {
                    id
                } else {
                    let id = c_scores.len();
                    c_scores.push(vec![0.0; nf]);
                    cmap.insert(key, id);
                    id
                };
                cids.push(cid);
                let unit_i = if let Some(ref pids) = obs_panel_ids {
                    pids[s_idx]
                } else {
                    s_idx
                };
                if obs_panel_ids.is_none() || s_idx == panels[unit_i][0] {
                    let s = &unit_scores[unit_i];
                    let su: Vec<f64> = if let Some(ref b) = constr_basis {
                        (0..nf).map(|j| (0..n_theta).map(|i| b[i][j] * s[i]).sum()).collect()
                    } else {
                        s.clone()
                    };
                    for a in 0..nf {
                        c_scores[cid][a] += su[a];
                    }
                }
            }
            let g_eff = c_scores.len();
            n_clust = Some(g_eff);
            obs_cluster_ids = Some(cids);
            let mut meat = vec![vec![0.0; nf]; nf];
            for sc in &c_scores {
                for a in 0..nf {
                    for c in 0..nf {
                        meat[a][c] += sc[a] * sc[c];
                    }
                }
            }
            let scale = if g_eff > 1 { g_eff as f64 / (g_eff - 1) as f64 } else { 1.0 };
            let v_u = crate::regression::sandwich_matrix(&v_oim_u, &meat, scale);
            (lift_v(&v_u), "cluster".to_string(), "Robust".to_string())
        }
    };

    // Transform to Stata user-space b, V, V_modelbased via Jacobian J = db/dtheta
    let map_b = |th: &[f64]| -> Vec<f64> {
        theta_to_user_b(
            &input.equations,
            &aux_sigma_idx,
            &main_sigma_idx,
            sigma_start,
            corr_start,
            shared_corr_count,
            main_corr_per_combo,
            n_corr_regimes,
            n_var_regimes,
            &re_eqs,
            re_sigma_start,
            re_corr_start,
            th,
        )
    };
    let b = map_b(&theta);
    let mut jac = vec![vec![0.0; n_theta]; n_user];
    let mut tmp = theta.clone();
    for j in 0..n_theta {
        let h = 1e-6 * theta[j].abs().max(1.0);
        let orig = tmp[j];
        tmp[j] = orig + h;
        let bp = map_b(&tmp);
        tmp[j] = orig - h;
        let bm = map_b(&tmp);
        tmp[j] = orig;
        for i in 0..n_user {
            jac[i][j] = (bp[i] - bm[i]) / (2.0 * h);
        }
    }
    let mat_jvjt = |vth: &[Vec<f64>]| -> Vec<Vec<f64>> {
        let mut jt = vec![vec![0.0; n_theta]; n_user];
        for i in 0..n_user {
            for k in 0..n_theta {
                let mut s = 0.0;
                for m in 0..n_theta {
                    s += jac[i][m] * vth[m][k];
                }
                jt[i][k] = s;
            }
        }
        let mut out = vec![vec![0.0; n_user]; n_user];
        for i in 0..n_user {
            for j in 0..=i {
                let mut s = 0.0;
                for k in 0..n_theta {
                    s += jt[i][k] * jac[j][k];
                }
                out[i][j] = s;
                out[j][i] = s;
            }
        }
        out
    };
    let v = mat_jvjt(&v_theta);
    let v_modelbased = mat_jvjt(&v_oim_theta);

    // Model Wald chi2 test on full-rank free main equation slope parameters
    let mut free_slopes: Vec<usize> = Vec::new();
    for &ia in &slope_user_indices {
        if v[ia][ia] <= 1e-18 || !v[ia][ia].is_finite() {
            continue;
        }
        let mut cand_idx = free_slopes.clone();
        cand_idx.push(ia);
        let k_c = cand_idx.len();
        let mut cand = vec![vec![0.0; k_c]; k_c];
        for (a, &ra) in cand_idx.iter().enumerate() {
            for (c, &rc) in cand_idx.iter().enumerate() {
                cand[a][c] = v[ra][rc];
            }
        }
        if cholesky_lower_mat(&cand).is_some() {
            free_slopes.push(ia);
        }
    }
    let df_m = free_slopes.len();
    let chi2 = if df_m > 0 {
        let mut bs = Vec::with_capacity(df_m);
        let mut vs = vec![vec![0.0; df_m]; df_m];
        for (a, &ia) in free_slopes.iter().enumerate() {
            bs.push(b[ia]);
            for (c, &ic_) in free_slopes.iter().enumerate() {
                vs[a][c] = v[ia][ic_];
            }
        }
        if let Ok(sol) = solve_linear_system(&vs, &bs) {
            (0..df_m).map(|i| bs[i] * sol[i]).sum::<f64>().max(0.0)
        } else {
            0.0
        }
    } else {
        0.0
    };
    let p_model = if df_m > 0 {
        crate::regression::chi2_sf(chi2, df_m as f64)
    } else {
        f64::NAN
    };
    let (obs_scores_theta, panel_scores_theta) = if cache.panels.is_empty() {
        (unit_scores, Vec::new())
    } else {
        (Vec::new(), unit_scores)
    };
    let mut grad_theta_full = vec![0.0; n_theta];
    if let Some(ref b_mat) = constr_basis {
        for (i, row) in b_mat.iter().enumerate().take(n_theta) {
            for (j, &gj) in grad_u.iter().enumerate() {
                grad_theta_full[i] += row[j] * gj;
            }
        }
    } else {
        grad_theta_full.copy_from_slice(&grad_u);
    }
    let mut grad_user = vec![0.0; n_user];
    for (i, jrow) in jac.iter().enumerate().take(n_user) {
        let norm2: f64 = jrow.iter().map(|x| x * x).sum();
        if norm2 > 1e-24 {
            let dot: f64 = jrow.iter().zip(grad_theta_full.iter()).map(|(a, b)| a * b).sum();
            grad_user[i] = dot / norm2;
        }
    }

    let main_cond_aux: Vec<usize> = (0..main_idx)
        .filter(|&ei| {
            let dep = input.equations[ei].depvar_col;
            input.equations[main_idx].rhs_cols.contains(&dep)
                || input.equations[main_idx]
                    .terms
                    .iter()
                    .any(|t| t.references_col(dep))
                || matches!(
                    input.equations[ei].role,
                    ErmEqRole::Endogenous { nomain: false, .. }
                        | ErmEqRole::Entreat { nomain: false, .. }
                        | ErmEqRole::TobitSelect { main: true, .. }
                )
        })
        .collect();

    let (n_selected, n_nonselected) = if input.select_idx.is_some() {
        if is_fweight {
            (
                Some(eff_w_sum(&|s| cache.selected[s])),
                Some(eff_w_sum(&|s| !cache.selected[s])),
            )
        } else {
            (Some(n_sel_cnt), Some(n_non_cnt))
        }
    } else {
        (None, None)
    };
    let (opt_uncens, opt_left, opt_right, opt_int) = if input.cmd.is_intreg() {
        if is_fweight {
            (
                Some(eff_w_sum(&|s| cache.selected[s] && cache.main_cens[s] == 0)),
                Some(eff_w_sum(&|s| cache.selected[s] && cache.main_cens[s] == -1)),
                Some(eff_w_sum(&|s| cache.selected[s] && cache.main_cens[s] == 1)),
                Some(eff_w_sum(&|s| cache.selected[s] && cache.main_cens[s] == 2)),
            )
        } else {
            (Some(n_uncens), Some(n_left), Some(n_right), Some(n_int))
        }
    } else {
        (None, None, None, None)
    };

    let rank = {
        let mut r = 0usize;
        for (i, row) in v.iter().enumerate().take(n_user) {
            if row[i] > 1e-18 {
                r += 1;
            }
        }
        r
    };

    let mut var_col_names: HashMap<usize, String> = HashMap::new();
    let mut record_col = |c: usize| {
        if let Some(v) = ds.variables.get(c) {
            var_col_names.entry(c).or_insert_with(|| v.name.clone());
        }
    };
    for eq in &input.equations {
        record_col(eq.depvar_col);
        if let Some(uc) = eq.depvar_u_col {
            record_col(uc);
        }
        if let Some(oc) = eq.offset_col {
            record_col(oc);
        }
        if let Some(cc) = eq.cut_treat_col {
            record_col(cc);
        }
        for &rc in &eq.rhs_cols {
            record_col(rc);
        }
        let mut tcols = Vec::new();
        for t in &eq.terms {
            t.collect_cols(&mut tcols);
        }
        for tc in tcols {
            record_col(tc);
        }
        if let ErmEqRole::TobitSelect { ll, ul, .. } = &eq.role {
            if let Some(BoundSpec::Col(c, _)) = ll {
                record_col(*c);
            }
            if let Some(BoundSpec::Col(c, _)) = ul {
                record_col(*c);
            }
        }
    }
    if let Some(ref trt) = input.treatment {
        record_col(trt.col);
    }
    for pf in &input.po_factors {
        record_col(pf.col);
    }

    Ok(ErmFittedModel {
        cmd: input.cmd,
        cmdline: input.opts.cmdline,
        equations: input.equations,
        main_idx,
        treatment: input.treatment,
        po_factors: input.po_factors,
        po_var_combos: input.po_var_combos,
        po_corr_combos: input.po_corr_combos,
        re_eqs,
        theta,
        v_theta,
        v_oim_theta,
        b,
        v,
        v_modelbased,
        obs_scores_theta,
        panel_scores_theta,
        user_meta,
        sample_mask: input.sample_mask,
        sample_rows: input.sample_rows,
        panel_name: input.opts.panel_name,
        panels,
        cluster_name: eff_cluster_name,
        n_clust,
        n_obs: eff_n_obs,
        n_selected,
        n_nonselected,
        n_uncens: opt_uncens,
        n_left: opt_left,
        n_right: opt_right,
        n_int: opt_int,
        ll: ll_opt,
        chi2,
        df_m,
        p_model,
        rank,
        ic,
        converged: true,
        vce_name,
        vcetype_label,
        tri_pts: input.opts.tri_pts,
        int_pts: input.opts.int_pts,
        re_pts: input.opts.re_pts,
        re_method: input.opts.re_method,
        level: input.opts.level,
        tsel_ll: input.tsel_ll,
        tsel_ul: input.tsel_ul,
        sigma_start,
        corr_start,
        re_sigma_start,
        re_corr_start,
        aux_sigma_idx,
        main_sigma_idx,
        shared_corr_count,
        main_corr_per_combo,
        main_cond_aux,
        value_label_maps: input.value_label_maps,
        obs_cluster_ids,
        obs_panel_ids,
        obs_weights: input.weights,
        wtype: input.wtype,
        wexp: input.wexp,
        ilog,
        grad_user,
        cns_mat,
        var_col_names,
        collin_notes,
    })
}

// ---------------------------------------------------------------------------
// 8. General ERM prediction evaluator (ASF / fixedasf / xb / TE / TET / aux)
// ---------------------------------------------------------------------------

pub type ErmMarginItem = (f64, Vec<f64>, Vec<f64>, Vec<bool>);

#[derive(Debug, Clone, PartialEq)]
pub enum ErmPredStat {
    Default,
    Mean,
    Pr,
    Xb,
    ExpMean,
    Ystar { lo: Option<BoundSpec>, hi: Option<BoundSpec> },
    E { lo: Option<BoundSpec>, hi: Option<BoundSpec> },
    PrRange { lo: Option<BoundSpec>, hi: Option<BoundSpec> },
    PoMean,
    Te,
    Tet,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErmAsfMode {
    Asf,
    FixedAsf, // equivalent to noasf
}

#[derive(Debug, Clone)]
pub struct ErmPredictSpec {
    pub stat: ErmPredStat,
    pub asf: ErmAsfMode,
    pub eq_idx: usize,
    pub target_overrides: HashMap<usize, f64>,
    pub target_exprs: Vec<(usize, String)>, // per-row expression overrides (optional)
    pub base_overrides: HashMap<usize, f64>,
    pub base_exprs: Vec<(usize, String)>,
    pub fix_cols: Vec<usize>,
    pub tlevel: Option<f64>,
    pub outlevel: Option<f64>,
    pub nooffset: bool,
}

impl ErmFittedModel {
    /// Re-bind stored variable column indices against `ds` by name (used after `estimates use`).
    pub fn rebind_to_dataset(&self, ds: &Dataset) -> Result<ErmFittedModel, String> {
        if self.var_col_names.is_empty()
            || self.var_col_names.iter().all(|(&old_c, name)| {
                ds.variables
                    .get(old_c)
                    .is_some_and(|v| v.name.eq_ignore_ascii_case(name))
            })
        {
            return Ok(self.clone());
        }
        let mut required_cols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        for eq in &self.equations {
            let mut tcols = Vec::new();
            for t in &eq.terms {
                t.collect_cols(&mut tcols);
            }
            for tc in tcols {
                required_cols.insert(tc);
            }
            if let Some(oc) = eq.offset_col {
                required_cols.insert(oc);
            }
            if let Some(cc) = eq.cut_treat_col {
                required_cols.insert(cc);
            }
            if let ErmEqRole::TobitSelect { ll, ul, .. } = &eq.role {
                if let Some(BoundSpec::Col(c, _)) = ll {
                    required_cols.insert(*c);
                }
                if let Some(BoundSpec::Col(c, _)) = ul {
                    required_cols.insert(*c);
                }
            }
        }
        if let Some(ref trt) = self.treatment {
            required_cols.insert(trt.col);
        }
        for pf in &self.po_factors {
            required_cols.insert(pf.col);
        }
        let mut remap: HashMap<usize, usize> = HashMap::new();
        for (&old_c, name) in &self.var_col_names {
            if let Some(new_c) = ds.variable_index(name) {
                remap.insert(old_c, new_c);
            } else if !required_cols.contains(&old_c) {
                remap.insert(old_c, usize::MAX);
            } else {
                return Err(rc_err(111, format!("variable {name} not found")));
            }
        }
        let mut out = self.clone();
        for eq in &mut out.equations {
            if let Some(&nc) = remap.get(&eq.depvar_col) {
                eq.depvar_col = nc;
            }
            if let Some(ref mut uc) = eq.depvar_u_col {
                if let Some(&nc) = remap.get(uc) {
                    *uc = nc;
                }
            }
            if let Some(ref mut oc) = eq.offset_col {
                if let Some(&nc) = remap.get(oc) {
                    *oc = nc;
                }
            }
            if let Some(ref mut cc) = eq.cut_treat_col {
                if let Some(&nc) = remap.get(cc) {
                    *cc = nc;
                }
            }
            for rc in &mut eq.rhs_cols {
                if let Some(&nc) = remap.get(rc) {
                    *rc = nc;
                }
            }
            for t in &mut eq.terms {
                t.remap_cols(&remap);
            }
            if let ErmEqRole::TobitSelect { ll, ul, .. } = &mut eq.role {
                if let Some(b) = ll.as_mut() {
                    b.remap_cols(&remap);
                }
                if let Some(b) = ul.as_mut() {
                    b.remap_cols(&remap);
                }
            }
        }
        if let Some(ref mut trt) = out.treatment {
            if let Some(&nc) = remap.get(&trt.col) {
                trt.col = nc;
            }
        }
        for pf in &mut out.po_factors {
            if let Some(&nc) = remap.get(&pf.col) {
                pf.col = nc;
            }
        }
        out.var_col_names = self
            .var_col_names
            .iter()
            .filter_map(|(&old_c, name)| {
                let &nc = remap.get(&old_c)?;
                if nc == usize::MAX {
                    None
                } else {
                    Some((nc, name.clone()))
                }
            })
            .collect();
        Ok(out)
    }

    pub fn cutpoints_from_theta(&self, eq_i: usize, regime: usize, theta: &[f64]) -> Vec<f64> {
        let eq = &self.equations[eq_i];
        let nc = eq.n_cuts_per_regime;
        let mut cuts = Vec::with_capacity(nc);
        if nc == 0 {
            return cuts;
        }
        let start = eq.cut_start + regime * nc;
        if eq.direct_cuts {
            cuts.extend_from_slice(&theta[start..start + nc]);
            return cuts;
        }
        let mut cur = theta[start];
        cuts.push(cur);
        for k in 1..nc {
            cur += theta[start + k].clamp(-12.0, 12.0).exp();
            cuts.push(cur);
        }
        cuts
    }

    pub fn eval_eq_xb(
        &self,
        eq_i: usize,
        ds: &Dataset,
        row: usize,
        overrides: Option<&HashMap<usize, f64>>,
        nooffset: bool,
        theta: &[f64],
    ) -> Option<f64> {
        let eq = &self.equations[eq_i];
        let mut mu = if nooffset {
            0.0
        } else if let Some(c) = eq.offset_col {
            overrides
                .and_then(|m| m.get(&c).copied())
                .or_else(|| ds.rows.get(row)?.get(c)?.as_number())?
        } else {
            0.0
        };
        for (j, term) in eq.terms.iter().enumerate() {
            let x = term.eval(ds, row, overrides)?;
            mu += x * theta[eq.coef_start + j];
        }
        Some(mu)
    }

    pub fn total_sigma_for_row(
        &self,
        ds: &Dataset,
        row: usize,
        overrides: Option<&HashMap<usize, f64>>,
        theta: &[f64],
    ) -> Option<Vec<Vec<f64>>> {
        let n_var_regimes = self.po_var_combos.len().max(1);
        let n_corr_regimes = self.po_corr_combos.len().max(1);
        let po_var_facs: Vec<&ErmPoFactor> = self.po_factors.iter().filter(|f| f.varies_var).collect();
        let po_corr_facs: Vec<&ErmPoFactor> = self.po_factors.iter().filter(|f| f.varies_corr).collect();
        let mut vr = 0;
        if n_var_regimes > 1 && !po_var_facs.is_empty() {
            let mut vals = Vec::with_capacity(po_var_facs.len());
            for f in &po_var_facs {
                let v = overrides
                    .and_then(|m| m.get(&f.col).copied())
                    .or_else(|| ds.rows.get(row)?.get(f.col)?.as_number())?;
                vals.push(v);
            }
            vr = self.po_var_combos.iter().position(|c| {
                c.len() == vals.len() && c.iter().zip(vals.iter()).all(|(a, b)| (a - b).abs() < 1e-9)
            })?;
        }
        let mut cr = 0;
        if n_corr_regimes > 1 && !po_corr_facs.is_empty() {
            let mut vals = Vec::with_capacity(po_corr_facs.len());
            for f in &po_corr_facs {
                let v = overrides
                    .and_then(|m| m.get(&f.col).copied())
                    .or_else(|| ds.rows.get(row)?.get(f.col)?.as_number())?;
                vals.push(v);
            }
            cr = self.po_corr_combos.iter().position(|c| {
                c.len() == vals.len() && c.iter().zip(vals.iter()).all(|(a, b)| (a - b).abs() < 1e-9)
            })?;
        }
        let mut cov = build_sigma_for_regime(
            self.equations.len(),
            &self.aux_sigma_idx,
            &self.main_sigma_idx,
            self.sigma_start,
            self.corr_start,
            self.shared_corr_count,
            self.main_corr_per_combo,
            theta,
            vr,
            cr,
        );
        // Panel models collapse random effects into observation error: Sigma_tot = Sigma + Sigma_u.
        if !self.re_eqs.is_empty() {
            let cov_u = build_re_sigma(self.re_eqs.len(), self.re_sigma_start, self.re_corr_start, theta);
            for (ri, &ei) in self.re_eqs.iter().enumerate() {
                for (rj, &ej) in self.re_eqs.iter().enumerate() {
                    cov[ei][ej] += cov_u[ri][rj];
                }
            }
        }
        Some(cov)
    }

    fn cut_regime_for_row(
        &self,
        eq_i: usize,
        ds: &Dataset,
        row: usize,
        overrides: Option<&HashMap<usize, f64>>,
    ) -> Option<usize> {
        let eq = &self.equations[eq_i];
        if eq_i == self.main_idx {
            if let Some(tcol) = eq.cut_treat_col {
                let tv = overrides
                    .and_then(|m| m.get(&tcol).copied())
                    .or_else(|| ds.rows.get(row)?.get(tcol)?.as_number())?;
                return eq.cut_treat_levels.iter().position(|&lv| (lv - tv).abs() < 1e-9);
            }
        }
        Some(0)
    }

    /// Core ASF / fixedasf / xb single-row evaluation for a specific equation and override map.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_single_pred(
        &self,
        ds: &Dataset,
        row: usize,
        eq_i: usize,
        stat: &ErmPredStat,
        asf: ErmAsfMode,
        target_ov: &HashMap<usize, f64>,
        base_ov: &HashMap<usize, f64>,
        fix_cols: &[usize],
        outlevel: Option<f64>,
        nooffset: bool,
        theta: &[f64],
    ) -> Option<f64> {
        let eq = &self.equations[eq_i];
        let is_main = eq_i == self.main_idx;
        let xb = self.eval_eq_xb(eq_i, ds, row, Some(target_ov), nooffset, theta)?;
        if matches!(stat, ErmPredStat::Xb) {
            return Some(xb);
        }
        let cov = self.total_sigma_for_row(ds, row, Some(target_ov), theta)?;

        // Determine conditioning auxiliary equations (only for main eq under ASF).
        let mut c_idx = Vec::new();
        let mut c_res = Vec::new();
        let mut d_idx = Vec::new();
        let mut d_lo = Vec::new();
        let mut d_hi = Vec::new();

        if is_main && asf == ErmAsfMode::Asf {
            for &ae in &self.main_cond_aux {
                let aeq = &self.equations[ae];
                if fix_cols.contains(&aeq.depvar_col) {
                    continue;
                }
                let amu = self.eval_eq_xb(ae, ds, row, Some(base_ov), nooffset, theta)?;
                let aval = base_ov
                    .get(&aeq.depvar_col)
                    .copied()
                    .or_else(|| ds.rows.get(row)?.get(aeq.depvar_col)?.as_number())?;
                match aeq.kind {
                    ErmEqKind::Linear => {
                        c_idx.push(ae);
                        c_res.push(aval - amu);
                    }
                    ErmEqKind::TobitSelect => {
                        if let ErmEqRole::TobitSelect { ll, ul, .. } = &aeq.role {
                            let ll_v = ll.as_ref().and_then(|b| b.eval(ds, row, Some(base_ov)));
                            let ul_v = ul.as_ref().and_then(|b| b.eval(ds, row, Some(base_ov)));
                            if let Some(lv) = ll_v.filter(|&lv| aval <= lv + 1e-12) {
                                d_idx.push(ae);
                                d_lo.push(-INF_BOUND);
                                d_hi.push(lv - amu);
                            } else if let Some(uv) = ul_v.filter(|&uv| aval >= uv - 1e-12) {
                                d_idx.push(ae);
                                d_lo.push(uv - amu);
                                d_hi.push(INF_BOUND);
                            } else {
                                c_idx.push(ae);
                                c_res.push(aval - amu);
                            }
                        } else {
                            c_idx.push(ae);
                            c_res.push(aval - amu);
                        }
                    }
                    ErmEqKind::Probit => {
                        let cat = aeq.categories.iter().position(|&c| (c - aval).abs() < 1e-9)?;
                        d_idx.push(ae);
                        if cat == 0 {
                            d_lo.push(-INF_BOUND);
                            d_hi.push(-amu);
                        } else {
                            d_lo.push(-amu);
                            d_hi.push(INF_BOUND);
                        }
                    }
                    ErmEqKind::Oprobit => {
                        let cat = aeq.categories.iter().position(|&c| (c - aval).abs() < 1e-9)?;
                        let cuts = self.cutpoints_from_theta(ae, 0, theta);
                        let nc = cuts.len();
                        let lo = if cat == 0 { -INF_BOUND } else { cuts[cat - 1] - amu };
                        let hi = if cat >= nc { INF_BOUND } else { cuts[cat] - amu };
                        d_idx.push(ae);
                        d_lo.push(lo);
                        d_hi.push(hi);
                    }
                    ErmEqKind::Interval => {}
                }
            }
        }

        // Condition `eq_i` and `D` on `C`.
        let mut mu_m = xb;
        let mut var_m = cov[eq_i][eq_i].max(1e-16);
        let nd = d_idx.len();
        let mut lo_d = d_lo.clone();
        let mut hi_d = d_hi.clone();
        let mut cov_d = vec![vec![0.0; nd]; nd];
        let mut cov_md = vec![0.0; nd];
        for i in 0..nd {
            cov_md[i] = cov[eq_i][d_idx[i]];
            for j in 0..nd {
                cov_d[i][j] = cov[d_idx[i]][d_idx[j]];
            }
        }
        let nc = c_idx.len();
        if nc > 0 {
            let mut c_cov = vec![vec![0.0; nc]; nc];
            for i in 0..nc {
                for j in 0..nc {
                    c_cov[i][j] = cov[c_idx[i]][c_idx[j]];
                }
            }
            let c_inv = invert_matrix(&c_cov).ok()?;
            let mut alpha = vec![0.0; nc];
            for i in 0..nc {
                for j in 0..nc {
                    alpha[i] += c_inv[i][j] * c_res[j];
                }
            }
            for i in 0..nc {
                mu_m += cov[eq_i][c_idx[i]] * alpha[i];
            }
            for i in 0..nc {
                for j in 0..nc {
                    var_m -= cov[eq_i][c_idx[i]] * c_inv[i][j] * cov[c_idx[j]][eq_i];
                }
            }
            var_m = var_m.max(1e-14);
            for i in 0..nd {
                let di = d_idx[i];
                let mut mu_dc = 0.0;
                for j in 0..nc {
                    mu_dc += cov[di][c_idx[j]] * alpha[j];
                }
                if lo_d[i] > -INF_BOUND * 0.5 {
                    lo_d[i] -= mu_dc;
                }
                if hi_d[i] < INF_BOUND * 0.5 {
                    hi_d[i] -= mu_dc;
                }
                for a in 0..nc {
                    for b in 0..nc {
                        cov_md[i] -= cov[eq_i][c_idx[a]] * c_inv[a][b] * cov[c_idx[b]][di];
                    }
                }
                for j in 0..nd {
                    let dj = d_idx[j];
                    for a in 0..nc {
                        for b in 0..nc {
                            cov_d[i][j] -= cov[di][c_idx[a]] * c_inv[a][b] * cov[c_idx[b]][dj];
                        }
                    }
                    if i == j && cov_d[i][j] < 1e-12 {
                        cov_d[i][j] = 1e-12;
                    }
                }
            }
        }
        let sd_m = var_m.sqrt();

        // Helper: probability that `a <= e_m + mu_m <= b` conditional on `D`
        let cond_prob_interval = |a_raw: f64, b_raw: f64| -> Option<f64> {
            let lm = if a_raw <= -INF_BOUND * 0.5 { -INF_BOUND } else { a_raw - mu_m };
            let hm = if b_raw >= INF_BOUND * 0.5 { INF_BOUND } else { b_raw - mu_m };
            if nd == 0 {
                let la = if lm <= -INF_BOUND * 0.5 { -INF_BOUND } else { lm / sd_m };
                let ha = if hm >= INF_BOUND * 0.5 { INF_BOUND } else { hm / sd_m };
                return Some(normal_rect(la, ha));
            }
            let p_d = mvnormal_rect(&lo_d, &hi_d, &cov_d, self.tri_pts, self.int_pts);
            if p_d <= 1e-300 {
                return Some(0.0);
            }
            let mut l_all = Vec::with_capacity(nd + 1);
            let mut u_all = Vec::with_capacity(nd + 1);
            let mut v_all = vec![vec![0.0; nd + 1]; nd + 1];
            l_all.push(lm);
            u_all.push(hm);
            v_all[0][0] = var_m;
            for i in 0..nd {
                l_all.push(lo_d[i]);
                u_all.push(hi_d[i]);
                v_all[0][i + 1] = cov_md[i];
                v_all[i + 1][0] = cov_md[i];
                for j in 0..nd {
                    v_all[i + 1][j + 1] = cov_d[i][j];
                }
            }
            let p_all = mvnormal_rect(&l_all, &u_all, &v_all, self.tri_pts, self.int_pts);
            Some((p_all / p_d).clamp(0.0, 1.0))
        };

        // Helper: E[e_m + mu_m | D]
        let cond_mean_unbounded = || -> Option<f64> {
            if nd == 0 {
                return Some(mu_m);
            }
            let (_, e_d) = truncated_mvn_mean(&lo_d, &hi_d, &cov_d, self.tri_pts, self.int_pts);
            let inv_d = invert_matrix(&cov_d).ok()?;
            let mut shift = 0.0;
            for i in 0..nd {
                for j in 0..nd {
                    shift += cov_md[i] * inv_d[i][j] * e_d[j];
                }
            }
            Some(mu_m + shift)
        };

        // Helper: E[y | a < y < b, D]
        let cond_mean_interval = |a_raw: f64, b_raw: f64| -> Option<f64> {
            let lm = if a_raw <= -INF_BOUND * 0.5 { -INF_BOUND } else { a_raw - mu_m };
            let hm = if b_raw >= INF_BOUND * 0.5 { INF_BOUND } else { b_raw - mu_m };
            if nd == 0 {
                let (_, em) = truncated_mvn_mean(&[lm], &[hm], &[vec![var_m]], self.tri_pts, self.int_pts);
                return Some(mu_m + em[0]);
            }
            let mut l_all = Vec::with_capacity(nd + 1);
            let mut u_all = Vec::with_capacity(nd + 1);
            let mut v_all = vec![vec![0.0; nd + 1]; nd + 1];
            l_all.push(lm);
            u_all.push(hm);
            v_all[0][0] = var_m;
            for i in 0..nd {
                l_all.push(lo_d[i]);
                u_all.push(hi_d[i]);
                v_all[0][i + 1] = cov_md[i];
                v_all[i + 1][0] = cov_md[i];
                for j in 0..nd {
                    v_all[i + 1][j + 1] = cov_d[i][j];
                }
            }
            let (_, em) = truncated_mvn_mean(&l_all, &u_all, &v_all, self.tri_pts, self.int_pts);
            Some(mu_m + em[0])
        };

        match (eq.kind, stat) {
            (ErmEqKind::Linear | ErmEqKind::Interval | ErmEqKind::TobitSelect, ErmPredStat::Default | ErmPredStat::Mean) => {
                cond_mean_unbounded()
            }
            (ErmEqKind::Linear | ErmEqKind::Interval | ErmEqKind::TobitSelect, ErmPredStat::ExpMean) => {
                let base_e = (mu_m + 0.5 * var_m).exp();
                if nd == 0 {
                    return Some(base_e);
                }
                let p_d = mvnormal_rect(&lo_d, &hi_d, &cov_d, self.tri_pts, self.int_pts);
                if p_d <= 1e-300 {
                    return Some(base_e);
                }
                let l_s: Vec<f64> = (0..nd)
                    .map(|i| if lo_d[i] <= -INF_BOUND * 0.5 { -INF_BOUND } else { lo_d[i] - cov_md[i] })
                    .collect();
                let u_s: Vec<f64> = (0..nd)
                    .map(|i| if hi_d[i] >= INF_BOUND * 0.5 { INF_BOUND } else { hi_d[i] - cov_md[i] })
                    .collect();
                let p_s = mvnormal_rect(&l_s, &u_s, &cov_d, self.tri_pts, self.int_pts);
                Some(base_e * (p_s / p_d))
            }
            (ErmEqKind::Linear | ErmEqKind::Interval | ErmEqKind::TobitSelect, ErmPredStat::PrRange { lo, hi }) => {
                let a = lo.as_ref().and_then(|b| b.eval(ds, row, Some(target_ov))).unwrap_or(-INF_BOUND);
                let b = hi.as_ref().and_then(|b| b.eval(ds, row, Some(target_ov))).unwrap_or(INF_BOUND);
                cond_prob_interval(a, b)
            }
            (ErmEqKind::Linear | ErmEqKind::Interval | ErmEqKind::TobitSelect, ErmPredStat::E { lo, hi }) => {
                let a = lo.as_ref().and_then(|b| b.eval(ds, row, Some(target_ov))).unwrap_or(-INF_BOUND);
                let b = hi.as_ref().and_then(|b| b.eval(ds, row, Some(target_ov))).unwrap_or(INF_BOUND);
                cond_mean_interval(a, b)
            }
            (ErmEqKind::Linear | ErmEqKind::Interval | ErmEqKind::TobitSelect, ErmPredStat::Ystar { lo, hi }) => {
                let a_opt = lo.as_ref().and_then(|b| b.eval(ds, row, Some(target_ov)));
                let b_opt = hi.as_ref().and_then(|b| b.eval(ds, row, Some(target_ov)));
                let a = a_opt.unwrap_or(-INF_BOUND);
                let b = b_opt.unwrap_or(INF_BOUND);
                let p_mid = cond_prob_interval(a, b)?;
                let e_mid = if p_mid > 1e-12 { cond_mean_interval(a, b)? } else { 0.0 };
                let mut val = p_mid * e_mid;
                if let Some(av) = a_opt {
                    val += av * cond_prob_interval(-INF_BOUND, av)?;
                }
                if let Some(bv) = b_opt {
                    val += bv * cond_prob_interval(bv, INF_BOUND)?;
                }
                Some(val)
            }
            (ErmEqKind::Probit, ErmPredStat::Default | ErmPredStat::Pr | ErmPredStat::Mean) => {
                cond_prob_interval(0.0, INF_BOUND)
            }
            (ErmEqKind::Oprobit, ErmPredStat::Default | ErmPredStat::Pr) => {
                let reg = self.cut_regime_for_row(eq_i, ds, row, Some(target_ov))?;
                let cuts = self.cutpoints_from_theta(eq_i, reg, theta);
                let nc = cuts.len();
                let target_cat = if let Some(ov) = outlevel {
                    eq.categories.iter().position(|&c| (c - ov).abs() < 1e-9)?
                } else {
                    0
                };
                let lo_c = if target_cat == 0 { -INF_BOUND } else { cuts[target_cat - 1] };
                let hi_c = if target_cat >= nc { INF_BOUND } else { cuts[target_cat] };
                cond_prob_interval(lo_c, hi_c)
            }
            (ErmEqKind::Oprobit, ErmPredStat::Mean) => {
                let reg = self.cut_regime_for_row(eq_i, ds, row, Some(target_ov))?;
                let cuts = self.cutpoints_from_theta(eq_i, reg, theta);
                let nc = cuts.len();
                let mut exp_v = 0.0;
                for (ci, &cv) in eq.categories.iter().enumerate() {
                    let lo_c = if ci == 0 { -INF_BOUND } else { cuts[ci - 1] };
                    let hi_c = if ci >= nc { INF_BOUND } else { cuts[ci] };
                    exp_v += cv * cond_prob_interval(lo_c, hi_c)?;
                }
                Some(exp_v)
            }
            _ => cond_mean_unbounded(),
        }
    }

    /// Evaluate any ERM prediction (including `pomean`, `te`, `tet`) for a single row and `theta`.
    pub fn eval_pred_for_row(
        &self,
        ds: &Dataset,
        row: usize,
        spec: &ErmPredictSpec,
        theta: &[f64],
    ) -> Option<f64> {
        match spec.stat {
            ErmPredStat::PoMean | ErmPredStat::Te | ErmPredStat::Tet => {
                let trt = self.treatment.as_ref()?;
                let base_lv = trt.levels[0];
                let t_lv = spec.tlevel.unwrap_or_else(|| {
                    if !matches!(spec.stat, ErmPredStat::PoMean) && trt.levels.len() > 1 {
                        trt.levels[1]
                    } else {
                        base_lv
                    }
                });
                let sub_stat = if self.cmd.is_oprobit() || self.cmd.is_probit() {
                    ErmPredStat::Pr
                } else {
                    ErmPredStat::Mean
                };
                // For POmean / TE: fix treatment error (exogenous counterfactual).
                // For TET: keep treatment error conditioned on observed treatment!
                let mut fix_cols = spec.fix_cols.clone();
                if matches!(spec.stat, ErmPredStat::PoMean | ErmPredStat::Te)
                    && !fix_cols.contains(&trt.col)
                {
                    fix_cols.push(trt.col);
                }
                let mut ov_t = spec.target_overrides.clone();
                ov_t.insert(trt.col, t_lv);
                let p_t = self.eval_single_pred(
                    ds,
                    row,
                    self.main_idx,
                    &sub_stat,
                    spec.asf,
                    &ov_t,
                    &spec.base_overrides,
                    &fix_cols,
                    spec.outlevel,
                    spec.nooffset,
                    theta,
                )?;
                if matches!(spec.stat, ErmPredStat::PoMean) {
                    return Some(p_t);
                }
                let mut ov_0 = spec.target_overrides.clone();
                ov_0.insert(trt.col, base_lv);
                let p_0 = self.eval_single_pred(
                    ds,
                    row,
                    self.main_idx,
                    &sub_stat,
                    spec.asf,
                    &ov_0,
                    &spec.base_overrides,
                    &fix_cols,
                    spec.outlevel,
                    spec.nooffset,
                    theta,
                )?;
                Some(p_t - p_0)
            }
            _ => self.eval_single_pred(
                ds,
                row,
                spec.eq_idx,
                &spec.stat,
                spec.asf,
                &spec.target_overrides,
                &spec.base_overrides,
                &spec.fix_cols,
                spec.outlevel,
                spec.nooffset,
                theta,
            ),
        }
    }

    /// Compute joint VCE (delta-method or unconditional influence-function) for a vector of
    /// ERM margins/effects.
    /// Each item is `(mean, grad_theta, per_sample_preds_aligned_with_self_sample_rows, subpop_mask_aligned_with_self_sample_rows)`.
    pub fn compute_margins_vce(
        &self,
        items: &[ErmMarginItem],
        unconditional: bool,
    ) -> Vec<Vec<f64>> {
        let m = items.len();
        let p = self.theta.len();
        // Delta-method covariance: G * V_theta * G'
        let mut gv = vec![vec![0.0; p]; m];
        for i in 0..m {
            for (k, slot) in gv[i].iter_mut().enumerate().take(p) {
                let mut s = 0.0;
                for j in 0..p {
                    s += items[i].1[j] * self.v_theta[j][k];
                }
                *slot = s;
            }
        }
        if !unconditional {
            let mut v = vec![vec![0.0; m]; m];
            for i in 0..m {
                for j in 0..=i {
                    let mut s = 0.0;
                    for (gv_ik, &g_jk) in gv[i].iter().zip(items[j].1.iter()).take(p) {
                        s += gv_ik * g_jk;
                    }
                    v[i][j] = s;
                    v[j][i] = s;
                }
            }
            return v;
        }
        // Unconditional variance (Stata [R] margins / estat teffects):
        // Influence function per unit u (observation or panel/cluster):
        //   psi_{u,i} = sum_{s in u} (I_{s,i}/N_sub_i) * (f_{s,i} - f_bar_i) + (g_i' V_oim) * s_u
        let mut g_voim = vec![vec![0.0; p]; m];
        for i in 0..m {
            for (k, slot) in g_voim[i].iter_mut().enumerate().take(p) {
                let mut s = 0.0;
                for j in 0..p {
                    s += items[i].1[j] * self.v_oim_theta[j][k];
                }
                *slot = s;
            }
        }
        let n_sub: Vec<f64> = items
            .iter()
            .map(|it| {
                let ws: f64 = it
                    .3
                    .iter()
                    .enumerate()
                    .filter(|&(_, &b)| b)
                    .map(|(si, _)| self.obs_weights.get(si).copied().unwrap_or(1.0))
                    .sum();
                if ws > 0.0 { ws } else { 1.0 }
            })
            .collect();
        let n_s = self.sample_rows.len();
        let (n_clusters, unit_of_s, score_of_cluster): (usize, Vec<usize>, Vec<Vec<f64>>) =
            if let Some(ref cids) = self.obs_cluster_ids {
                let g = self.n_clust.unwrap_or(1);
                let mut cs = vec![vec![0.0; p]; g];
                if self.obs_panel_ids.is_some() {
                    for p_idx in 0..self.panels.len() {
                        let cid = cids[self.panels[p_idx][0]];
                        for (dst, &src) in cs[cid].iter_mut().zip(self.panel_scores_theta[p_idx].iter()).take(p) {
                            *dst += src;
                        }
                    }
                } else {
                    for (s_idx, &cid) in cids.iter().enumerate().take(n_s) {
                        for (dst, &src) in cs[cid].iter_mut().zip(self.obs_scores_theta[s_idx].iter()).take(p) {
                            *dst += src;
                        }
                    }
                }
                (g, cids.clone(), cs)
            } else if let Some(ref pids) = self.obs_panel_ids {
                (self.panels.len(), pids.clone(), self.panel_scores_theta.clone())
            } else {
                (n_s, (0..n_s).collect(), self.obs_scores_theta.clone())
            };

        let mut psi = vec![vec![0.0; m]; n_clusters];
        for (s_idx, &cid) in unit_of_s.iter().enumerate().take(n_s) {
            let ws = self.obs_weights.get(s_idx).copied().unwrap_or(1.0);
            for i in 0..m {
                if items[i].3[s_idx] {
                    let fv = items[i].2[s_idx];
                    if fv.is_finite() {
                        psi[cid][i] += ws * (fv - items[i].0) / n_sub[i];
                    }
                }
            }
        }
        for cid in 0..n_clusters {
            let sc = &score_of_cluster[cid];
            for i in 0..m {
                let mut dot = 0.0;
                for k in 0..p {
                    dot += g_voim[i][k] * sc[k];
                }
                psi[cid][i] += dot;
            }
        }
        let is_unclustered_fw = self
            .wtype
            .as_deref()
            .is_some_and(|w| w.eq_ignore_ascii_case("fweight"))
            && self.obs_cluster_ids.is_none()
            && self.obs_panel_ids.is_none();
        let scale = if is_unclustered_fw {
            let g_eff: usize = self.obs_weights.iter().take(n_s).sum::<f64>().round() as usize;
            if g_eff > 1 {
                g_eff as f64 / (g_eff - 1) as f64
            } else {
                1.0
            }
        } else if n_clusters > 1 {
            n_clusters as f64 / (n_clusters - 1) as f64
        } else {
            1.0
        };
        let mut v = vec![vec![0.0; m]; m];
        for (cid, psi_c) in psi.iter().enumerate().take(n_clusters) {
            let w_div = if is_unclustered_fw {
                self.obs_weights.get(cid).copied().unwrap_or(1.0).max(1.0)
            } else {
                1.0
            };
            for (i, row_v) in v.iter_mut().enumerate().take(m) {
                for (j, cell) in row_v.iter_mut().enumerate().take(i + 1) {
                    *cell += psi_c[i] * psi_c[j] / w_div;
                }
            }
        }
        for i in 0..m {
            let (left, right) = v.split_at_mut(i);
            let row_i = &mut right[0];
            for (j, row_j) in left.iter_mut().enumerate() {
                let val = row_i[j] * scale;
                row_i[j] = val;
                row_j[i] = val;
            }
            row_i[i] *= scale;
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binormal_and_tvnormal_match_exact_identities() {
        // Exact Sheppard identity: binormal(0, 0, rho) = 1/4 + asin(rho)/(2*pi)
        for rho in [-0.95_f64, -0.5, 0.0, 0.3, 0.5, 0.85, 0.98] {
            let expected = 0.25 + rho.asin() / (2.0 * std::f64::consts::PI);
            let got = binormal_cdf(0.0, 0.0, rho);
            assert!(
                (got - expected).abs() < 1e-8,
                "rho={rho}: got={got}, expected={expected}"
            );
        }
        // Trivariate orthant exact identity (Schlafli): P(Z1<=0,Z2<=0,Z3<=0) = 1/8 + (asin r12 + asin r13 + asin r23)/(4*pi)
        let corr = [[1.0, 0.3, -0.2], [0.3, 1.0, 0.4], [-0.2, 0.4, 1.0]];
        let expected3 =
            0.125 + (0.3_f64.asin() + (-0.2_f64).asin() + 0.4_f64.asin()) / (4.0 * std::f64::consts::PI);
        let got3 = tvnormal_rect(&[-40.0; 3], &[0.0; 3], &corr, 16);
        assert!(
            (got3 - expected3).abs() < 1e-6,
            "tvnormal got={got3}, expected={expected3}"
        );
        // 4D independent check
        let id4 = vec![
            vec![1.0, 0.0, 0.0, 0.0],
            vec![0.0, 1.0, 0.0, 0.0],
            vec![0.0, 0.0, 1.0, 0.0],
            vec![0.0, 0.0, 0.0, 1.0],
        ];
        let got4 = mvnormal_rect(&[-1.0; 4], &[1.0; 4], &id4, 10, 256);
        let p1 = normal_rect(-1.0, 1.0);
        assert!(
            (got4 - p1.powi(4)).abs() < 5e-3,
            "mvnormal got={got4}, expected={}",
            p1.powi(4)
        );
    }

    #[test]
    fn triangularization_accepts_recursive_and_rejects_cycles() {
        // Recursive: z1 -> w1 -> {w2, w3} -> y
        let ok = triangularize_equations(
            &[1, 2, 3, 4], // w1, w2, w3, z1
            &[
                vec![4, 10],     // w1 = z1, x
                vec![1, 4, 11],  // w2 = w1, z1, x
                vec![1, 12],     // w3 = w1, x
                vec![13],        // z1 = x
            ],
            &[0],
        );
        assert!(ok.is_ok());
        assert_eq!(ok.unwrap()[0], 3); // z1 first

        // Mutual cycle w1 <-> w2
        let cyc = triangularize_equations(
            &[1, 2],
            &[vec![2], vec![1]],
            &[0],
        );
        assert!(cyc.is_err());
        assert!(cyc.unwrap_err().contains("459"));

        // Main outcome in aux equation (including eintreg upper bound)
        let main_cyc = triangularize_equations(&[1], &[vec![0]], &[0]);
        assert!(main_cyc.is_err());
        assert!(main_cyc.unwrap_err().contains("459"));
        let int_cyc = triangularize_equations(&[2], &[vec![1]], &[0, 1]);
        assert!(int_cyc.is_err());
        assert!(int_cyc.unwrap_err().contains("459"));
        let aux_is_main = triangularize_equations(&[1], &[vec![5]], &[0, 1]);
        assert!(aux_is_main.is_err());
        assert!(aux_is_main.unwrap_err().contains("459"));
        // Duplicate auxiliary depvar
        let dup = triangularize_equations(&[1, 1], &[vec![5], vec![6]], &[0]);
        assert!(dup.is_err());
    }

    #[test]
    fn ster_erm_roundtrips_toml_with_none_and_nan() {
        let mut vl = HashMap::new();
        let mut m = HashMap::new();
        m.insert(0_i64, "No".to_string());
        m.insert(1_i64, "Yes".to_string());
        vl.insert("treat".to_string(), m);
        let model = ErmFittedModel {
            cmd: ErmCmdKind::Eregress,
            cmdline: "eregress y x".to_string(),
            equations: Vec::new(),
            main_idx: 0,
            treatment: None,
            po_factors: Vec::new(),
            po_var_combos: vec![vec![]],
            po_corr_combos: vec![vec![]],
            re_eqs: Vec::new(),
            theta: vec![1.0],
            v_theta: vec![vec![0.1]],
            v_oim_theta: vec![vec![0.1]],
            b: vec![1.0],
            v: vec![vec![0.1]],
            v_modelbased: vec![vec![0.1]],
            obs_scores_theta: vec![vec![0.0]],
            panel_scores_theta: Vec::new(),
            user_meta: Vec::new(),
            sample_mask: vec![true],
            sample_rows: vec![0],
            panel_name: None,
            panels: Vec::new(),
            cluster_name: None,
            n_clust: None,
            n_obs: 1,
            n_selected: None,
            n_nonselected: None,
            n_uncens: None,
            n_left: None,
            n_right: None,
            n_int: None,
            ll: -1.5,
            chi2: 0.0,
            df_m: 0,
            p_model: f64::NAN,
            rank: 1,
            ic: 1,
            converged: true,
            vce_name: "oim".to_string(),
            vcetype_label: String::new(),
            tri_pts: 10,
            int_pts: 128,
            re_pts: 7,
            re_method: "mvaghermite".to_string(),
            level: 95.0,
            tsel_ll: None,
            tsel_ul: None,
            sigma_start: 0,
            corr_start: 0,
            re_sigma_start: 0,
            re_corr_start: 0,
            aux_sigma_idx: vec![None, Some(0)],
            main_sigma_idx: vec![usize::MAX],
            shared_corr_count: 0,
            main_corr_per_combo: 0,
            main_cond_aux: Vec::new(),
            value_label_maps: vl,
            obs_cluster_ids: None,
            obs_panel_ids: None,
            obs_weights: vec![1.0],
            wtype: None,
            wexp: None,
            ilog: vec![-2.0, -1.5],
            grad_user: vec![0.0],
            cns_mat: Some((1, 2, vec![1.0, 0.5])),
            var_col_names: HashMap::from([(0, "y".to_string()), (1, "x".to_string())]),
            collin_notes: Vec::new(),
        };
        let ster = SterErm::from(&model);
        let txt = toml::to_string(&ster).expect("serialize SterErm");
        let back: SterErm = toml::from_str(&txt).expect("deserialize SterErm");
        let restored: ErmFittedModel = back.into();
        assert_eq!(restored.aux_sigma_idx, vec![None, Some(0)]);
        assert_eq!(restored.main_sigma_idx, vec![usize::MAX]);
        assert!(restored.p_model.is_nan());
        assert_eq!(restored.sample_mask.len(), 0);
        assert_eq!(restored.sample_rows.len(), 0);
        assert_eq!(restored.obs_scores_theta.len(), 0);
        assert_eq!(restored.obs_weights.len(), 0);
        assert_eq!(restored.value_label_maps["treat"][&1], "Yes");
        assert_eq!(restored.cns_mat, Some((1, 2, vec![1.0, 0.5])));

        // Verify rebind_to_dataset remaps column indices after reordering columns
        let mut with_eq = restored.clone();
        with_eq.equations.push(ErmEqSpec {
            name: "y".to_string(),
            depvar_col: 0,
            depvar_u_col: None,
            depvar_u_name: None,
            kind: ErmEqKind::Probit,
            role: ErmEqRole::Main,
            terms: vec![ErmTerm::Var(1), ErmTerm::Const],
            term_displays: Vec::new(),
            offset_col: None,
            offset_name: None,
            has_re: false,
            categories: vec![0.0, 1.0],
            cut_treat_col: None,
            cut_treat_levels: Vec::new(),
            cut_treat_name: None,
            coef_start: 0,
            coef_len: 2,
            cut_start: 2,
            cut_len: 0,
            n_cuts_per_regime: 0,
            rhs_cols: vec![1],
            direct_cuts: false,
        });
        let mut ds = Dataset {
            release: dta::stata::dta::release::Release::V118,
            byte_order: dta::stata::dta::byte_order::ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: Vec::new(),
            rows: vec![vec![]],
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        ds.add_variable(
            "x".to_string(),
            dta::stata::dta::variable_type::VariableType::Double,
            vec![crate::dataset::Cell::Number(2.0)],
        )
        .unwrap();
        let rebound = with_eq.rebind_to_dataset(&ds).expect("rebind without unused depvar");
        assert_eq!(rebound.equations[0].depvar_col, usize::MAX);
        assert!(matches!(rebound.equations[0].terms[0], ErmTerm::Var(0)));
        assert_eq!(rebound.equations[0].rhs_cols, vec![0]);
    }

    #[test]
    fn corr_raw_roundtrip_is_pd_and_exact() {
        let r = vec![
            vec![1.0, 0.4, -0.3],
            vec![0.4, 1.0, 0.25],
            vec![-0.3, 0.25, 1.0],
        ];
        let raw = raw_from_corr(&r);
        let r2 = corr_from_raw(3, &raw);
        for i in 0..3 {
            for j in 0..3 {
                assert!((r[i][j] - r2[i][j]).abs() < 1e-10);
            }
        }
    }
}
