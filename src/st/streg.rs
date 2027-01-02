#![allow(clippy::needless_range_loop)]
//! Tier C `[ST]` parametric survival regression (`streg`) and postestimation.

use std::collections::BTreeMap;

use crate::regression::{chi2_sf, invert_matrix, ln_gamma, solve_linear_system};
use crate::st::{eval_dist, StDist};

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StregMeta {
    pub dist: StDist,
    pub aft: bool,
    pub term_names: Vec<String>,
    pub anc1_names: Vec<String>,
    pub anc2_names: Vec<String>,
    pub strata_vars: Vec<String>,
    pub frailty: Option<String>,
    pub shared_var: Option<String>,
    pub offset_var: Option<String>,
    pub has_const: bool,
    pub params: Vec<f64>,
    pub param_names: Vec<String>,
    pub v_mat: Vec<Vec<f64>>,
    pub n_obs: usize,
    pub n_fail: usize,
    pub n_sub: usize,
    pub n_groups: Option<usize>,
    pub risk: f64,
    pub log_lik: f64,
    pub ll_0: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub is_wald: bool,
    pub theta: Option<f64>,
    pub theta_se: Option<f64>,
    pub ll_nonfrailty: Option<f64>,
    pub nohr: bool,
    pub sample_mask: Vec<bool>,
    pub mean_x: Vec<f64>,
    pub mean_a1: Vec<f64>,
    pub mean_a2: Vec<f64>,
    pub t_min: f64,
    pub t_max: f64,
    pub k_main: usize,
    pub k_anc1: usize,
    pub k_anc2: usize,
}

#[derive(Debug, Clone)]
pub struct StregObs {
    #[allow(dead_code)]
    pub row_idx: usize,
    #[allow(dead_code)]
    pub id_key: String,
    pub cluster_key: String,
    pub shared_idx: Option<usize>,
    pub t0: f64,
    pub t: f64,
    pub d: bool,
    pub w: f64,
    pub x: Vec<f64>,
    pub a1: Vec<f64>,
    pub a2: Vec<f64>,
    pub offset: f64,
}

pub struct StregFitOutput {
    pub params: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub ll: f64,
    pub ll_0: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub is_wald: bool,
    pub theta: Option<f64>,
    pub theta_se: Option<f64>,
    pub ll_nonfrailty: Option<f64>,
}

/// Evaluate inverse-Gaussian frailty marginal log-likelihood and log-derivative of Laplace transform.
/// For inverse-Gaussian with mean 1 and variance `theta`:
///   `L(H) = exp((1 - sqrt(1 + 2*theta*H)) / theta)`
///   `ln L(H) = (1 - s) / theta`, where `s = sqrt(1 + 2*theta*H)`.
///   For group with `D` failures and sum of log-hazards `sum_d_lnh` and cumulative hazard `H`
///   (and delayed entry `H0`):
///   We use exact recurrence for `(-1)^D L^{(D)}(H) / L(H)`:
///     `c_0 = 1`, `c_1 = 1/s`, and `c_d = (1/s) * (c_{d-1} + ...)` via exact modified Bessel polynomial:
///     `b_0(s) = 1, b_1(s) = 1`, `(-1)^D L^{(D)}(H) = L(H) * s^{-D} * sum_{k=0}^{D-1} ((D-1+k)! / (k! (D-1-k)!)) * (theta / (2s))^k`.
fn invgauss_log_deriv(d: usize, h: f64, theta: f64) -> f64 {
    let t = theta.max(1e-12);
    let s = (1.0 + 2.0 * t * h.max(0.0)).sqrt();
    let ln_lap = (1.0 - s) / t;
    if d == 0 {
        return ln_lap;
    }
    if d == 1 {
        return ln_lap - s.ln();
    }
    // Log-sum-exp over k = 0..=(d-1) of ln((d-1+k)!) - ln(k!) - ln((d-1-k)!) + k * ln(t / (2s))
    let dm1 = d - 1;
    let ln_ratio = (t / (2.0 * s)).ln();
    let mut terms = Vec::with_capacity(d);
    let mut max_v = f64::NEG_INFINITY;
    for k in 0..=dm1 {
        let v = ln_gamma((dm1 + k + 1) as f64)
            - ln_gamma((k + 1) as f64)
            - ln_gamma((dm1 - k + 1) as f64)
            + (k as f64) * ln_ratio;
        if v > max_v {
            max_v = v;
        }
        terms.push(v);
    }
    let lse = max_v + terms.iter().map(|v| (v - max_v).exp()).sum::<f64>().ln();
    ln_lap - (d as f64) * s.ln() + lse
}

/// Evaluate exact `streg` log-likelihood (supports unshared & shared gamma/invgaussian frailty).
#[allow(clippy::too_many_arguments)]
pub fn streg_loglik(
    obs: &[StregObs],
    dist: StDist,
    aft: bool,
    k_main: usize,
    k_anc1: usize,
    k_anc2: usize,
    frailty: Option<&str>,
    shared_n_groups: Option<usize>,
    params: &[f64],
) -> f64 {
    let dot = |v: &[f64], p: &[f64]| -> f64 {
        v.iter().zip(p.iter()).map(|(a, b)| a * b).sum()
    };
    let beta = &params[..k_main];
    let a1_p = &params[k_main..k_main + k_anc1];
    let a2_p = &params[k_main + k_anc1..k_main + k_anc1 + k_anc2];
    let has_f = frailty.is_some();
    let theta = if has_f {
        params[k_main + k_anc1 + k_anc2].clamp(-18.0, 6.0).exp()
    } else {
        0.0
    };

    if let (Some(fr), Some(ng)) = (frailty, shared_n_groups) {
        let mut d_g = vec![0usize; ng];
        let mut h_g = vec![0.0_f64; ng];
        let mut h0_g = vec![0.0_f64; ng];
        let mut ll = 0.0_f64;
        for o in obs {
            let eta = dot(&o.x, beta) + o.offset;
            let a1 = if k_anc1 > 0 { dot(&o.a1, a1_p) } else { 0.0 };
            let a2 = if k_anc2 > 0 { dot(&o.a2, a2_p) } else { 0.0 };
            let (ln_h, h_t, ln_s_t) = eval_dist(dist, aft, o.t, eta, a1, a2);
            let h_val = if h_t.is_finite() { h_t.max(0.0) } else { -ln_s_t.min(0.0) };
            let h0_val = if o.t0 > 0.0 {
                let (_, ht0, lns0) = eval_dist(dist, aft, o.t0, eta, a1, a2);
                if ht0.is_finite() { ht0.max(0.0) } else { -lns0.min(0.0) }
            } else {
                0.0
            };
            let g = o.shared_idx.unwrap_or(0);
            if o.d {
                ll += o.w * (ln_h + o.t.max(1e-30).ln());
                d_g[g] += o.w.round().max(1.0) as usize;
            }
            h_g[g] += o.w * h_val;
            h0_g[g] += o.w * h0_val;
        }
        for g in 0..ng {
            let d = d_g[g];
            if fr == "gamma" {
                let nu = 1.0 / theta.max(1e-12);
                let l_num = if d > 0 {
                    ln_gamma(nu + d as f64) - ln_gamma(nu) + (d as f64) * theta.ln()
                } else {
                    0.0
                };
                ll += l_num - (nu + d as f64) * (1.0 + theta * h_g[g]).ln()
                    + nu * (1.0 + theta * h0_g[g]).ln();
            } else {
                // inverse-Gaussian
                ll += invgauss_log_deriv(d, h_g[g], theta) - invgauss_log_deriv(0, h0_g[g], theta);
            }
        }
        return if ll.is_finite() { ll } else { -1e30 };
    }

    let mut ll = 0.0_f64;
    for o in obs {
        let eta = dot(&o.x, beta) + o.offset;
        let a1 = if k_anc1 > 0 { dot(&o.a1, a1_p) } else { 0.0 };
        let a2 = if k_anc2 > 0 { dot(&o.a2, a2_p) } else { 0.0 };
        let (ln_h, h_t, ln_s_t) = eval_dist(dist, aft, o.t, eta, a1, a2);
        let h_val = if h_t.is_finite() { h_t.max(0.0) } else { -ln_s_t.min(0.0) };
        let h0_val = if o.t0 > 0.0 {
            let (_, ht0, lns0) = eval_dist(dist, aft, o.t0, eta, a1, a2);
            if ht0.is_finite() { ht0.max(0.0) } else { -lns0.min(0.0) }
        } else {
            0.0
        };
        let contrib = if let Some(fr) = frailty {
            let d = if o.d { 1usize } else { 0usize };
            let base = if o.d { ln_h + o.t.max(1e-30).ln() } else { 0.0 };
            if fr == "gamma" {
                let nu = 1.0 / theta.max(1e-12);
                base - (nu + d as f64) * (1.0 + theta * h_val).ln()
                    + nu * (1.0 + theta * h0_val).ln()
            } else {
                base + invgauss_log_deriv(d, h_val, theta) - invgauss_log_deriv(0, h0_val, theta)
            }
        } else {
            let base = if o.d { ln_h + o.t.max(1e-30).ln() } else { 0.0 };
            base - (h_val - h0_val)
        };
        ll += o.w * contrib;
    }
    if ll.is_finite() { ll } else { -1e30 }
}

/// Optimize `streg` log-likelihood using BFGS with central finite-difference gradient + backtracking.
fn optimize_bfgs(f: impl Fn(&[f64]) -> f64, init: &[f64], max_iter: usize) -> (Vec<f64>, f64) {
    let p = init.len();
    if p == 0 {
        return (Vec::new(), f(init));
    }
    let grad = |x: &[f64]| -> Vec<f64> {
        let mut g = vec![0.0_f64; p];
        let mut xp = x.to_vec();
        let mut xm = x.to_vec();
        for j in 0..p {
            let h = (1e-6_f64 * x[j].abs().max(1.0)).min(1e-5);
            xp[j] = x[j] + h;
            xm[j] = x[j] - h;
            g[j] = (f(&xp) - f(&xm)) / (2.0 * h);
            xp[j] = x[j];
            xm[j] = x[j];
        }
        g
    };

    let mut x = init.to_vec();
    let mut fx = f(&x);
    let mut g = grad(&x);
    // Inverse Hessian approximation (for minimization of -f)
    let mut inv_h = vec![vec![0.0_f64; p]; p];
    for j in 0..p {
        inv_h[j][j] = 1.0;
    }

    for _ in 0..max_iter {
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-9 {
            break;
        }
        // Ascent direction d = inv_h * g
        let mut d = vec![0.0_f64; p];
        for j in 0..p {
            for k in 0..p {
                d[j] += inv_h[j][k] * g[k];
            }
        }
        let dir_d: f64 = g.iter().zip(d.iter()).map(|(a, b)| a * b).sum();
        if dir_d <= 0.0 || !dir_d.is_finite() {
            inv_h = vec![vec![0.0_f64; p]; p];
            for j in 0..p {
                inv_h[j][j] = 1.0;
            }
            d = g.clone();
        }
        // Cap max step size
        let max_d = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let scale0 = if max_d > 5.0 { 5.0 / max_d } else { 1.0 };
        let mut alpha = scale0;
        let mut x_new = x.clone();
        let mut f_new = fx;
        let mut ok = false;
        for _ in 0..30 {
            for j in 0..p {
                x_new[j] = (x[j] + alpha * d[j]).clamp(-80.0, 80.0);
            }
            f_new = f(&x_new);
            if f_new.is_finite() && f_new > fx + 1e-12 * alpha * dir_d.max(0.0) {
                ok = true;
                break;
            }
            alpha *= 0.5;
        }
        if !ok {
            if max_d < 1e-7 {
                break;
            }
            // One small gradient step attempt
            let mut best = false;
            let mut a2 = 1e-3 / gnorm.max(1.0);
            for _ in 0..10 {
                for j in 0..p {
                    x_new[j] = (x[j] + a2 * g[j]).clamp(-80.0, 80.0);
                }
                f_new = f(&x_new);
                if f_new.is_finite() && f_new > fx {
                    best = true;
                    break;
                }
                a2 *= 0.3;
            }
            if !best {
                break;
            }
        }
        let g_new = grad(&x_new);
        let s: Vec<f64> = x_new.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = g.iter().zip(g_new.iter()).map(|(a, b)| a - b).collect(); // gradient of -f
        let sy: f64 = s.iter().zip(y.iter()).map(|(a, b)| a * b).sum();
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            // BFGS update: H_{k+1} = (I - rho s y^T) H (I - rho y s^T) + rho s s^T
            let mut hy = vec![0.0_f64; p];
            for j in 0..p {
                for k in 0..p {
                    hy[j] += inv_h[j][k] * y[k];
                }
            }
            let yhy: f64 = y.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            for j in 0..p {
                for k in 0..p {
                    inv_h[j][k] +=
                        rho * (1.0 + rho * yhy) * s[j] * s[k] - rho * (hy[j] * s[k] + s[j] * hy[k]);
                }
            }
        }
        let step_norm = s.iter().map(|v| v * v).sum::<f64>().sqrt();
        let df = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        g = g_new;
        if step_norm < 1e-8 && df < 1e-8 {
            break;
        }
    }
    (x, fx)
}

/// Finite-difference negative Hessian at `x` with Richardson extrapolation (O(h^4)).
fn neg_hessian(f: impl Fn(&[f64]) -> f64, x: &[f64]) -> Vec<Vec<f64>> {
    let p = x.len();
    let f0 = f(x);
    let mut h_mat = vec![vec![0.0_f64; p]; p];
    let step: Vec<f64> = x
        .iter()
        .map(|&v| 1e-4_f64 * v.abs().max(1.0))
        .collect();
    for j in 0..p {
        let h = step[j];
        let h2 = 0.5 * h;
        let mut xp = x.to_vec();
        let mut xm = x.to_vec();
        xp[j] += h;
        xm[j] -= h;
        let d1 = -(f(&xp) - 2.0 * f0 + f(&xm)) / (h * h);
        xp[j] = x[j] + h2;
        xm[j] = x[j] - h2;
        let d2 = -(f(&xp) - 2.0 * f0 + f(&xm)) / (h2 * h2);
        h_mat[j][j] = (4.0 * d2 - d1) / 3.0;
        for k in (j + 1)..p {
            let hj = step[j];
            let hk = step[k];
            let hj2 = 0.5 * hj;
            let hk2 = 0.5 * hk;
            let eval_mixed = |sj: f64, sk: f64| -> f64 {
                let mut xpp = x.to_vec();
                let mut xpm = x.to_vec();
                let mut xmp = x.to_vec();
                let mut xmm = x.to_vec();
                xpp[j] += sj;
                xpp[k] += sk;
                xpm[j] += sj;
                xpm[k] -= sk;
                xmp[j] -= sj;
                xmp[k] += sk;
                xmm[j] -= sj;
                xmm[k] -= sk;
                -(f(&xpp) - f(&xpm) - f(&xmp) + f(&xmm)) / (4.0 * sj * sk)
            };
            let m1 = eval_mixed(hj, hk);
            let m2 = eval_mixed(hj2, hk2);
            let v = (4.0 * m2 - m1) / 3.0;
            h_mat[j][k] = v;
            h_mat[k][j] = v;
        }
    }
    h_mat
}

/// Short damped Newton-Raphson polish for full double precision after BFGS.
fn polish_nr(f: impl Fn(&[f64]) -> f64, init: &[f64], max_iter: usize) -> (Vec<f64>, f64) {
    let p = init.len();
    if p == 0 {
        return (Vec::new(), f(init));
    }
    let mut x = init.to_vec();
    let mut fx = f(&x);
    for _ in 0..max_iter {
        let mut g = vec![0.0_f64; p];
        let mut xp = x.clone();
        let mut xm = x.clone();
        for j in 0..p {
            let h = (1e-6_f64 * x[j].abs().max(1.0)).min(1e-5);
            xp[j] = x[j] + h;
            xm[j] = x[j] - h;
            g[j] = (f(&xp) - f(&xm)) / (2.0 * h);
            xp[j] = x[j];
            xm[j] = x[j];
        }
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-10 {
            break;
        }
        let mut hm = neg_hessian(&f, &x);
        for j in 0..p {
            if !hm[j][j].is_finite() || hm[j][j] < 1e-10 {
                hm[j][j] = 1e-8;
            }
        }
        let Ok(step) = solve_linear_system(&hm, &g) else {
            break;
        };
        let dir: f64 = g.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
        if dir <= 0.0 || !dir.is_finite() {
            break;
        }
        let mut alpha = 1.0_f64;
        let mut improved = false;
        let mut x_best = x.clone();
        let mut f_best = fx;
        for _ in 0..16 {
            let cand: Vec<f64> = x
                .iter()
                .zip(step.iter())
                .map(|(a, s)| (a + alpha * s).clamp(-80.0, 80.0))
                .collect();
            let fc = f(&cand);
            if fc.is_finite() && fc > fx {
                x_best = cand;
                f_best = fc;
                improved = true;
                break;
            }
            alpha *= 0.5;
        }
        if !improved {
            break;
        }
        let sn = x_best
            .iter()
            .zip(x.iter())
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt();
        x = x_best;
        fx = f_best;
        if sn < 1e-11 {
            break;
        }
    }
    (x, fx)
}

/// Exact analytical negative Hessian for Weibull/Exponential (non-frailty).
fn exact_weib_exp_neg_hess(
    obs: &[StregObs],
    dist: StDist,
    aft: bool,
    k_main: usize,
    k_anc1: usize,
    params: &[f64],
) -> Vec<Vec<f64>> {
    let np = k_main + k_anc1;
    let mut hm = vec![vec![0.0_f64; np]; np];
    let beta = &params[..k_main];
    let a1_p = &params[k_main..np];
    let is_weib = dist == StDist::Weibull;
    for o in obs {
        let eta: f64 = o.x.iter().zip(beta.iter()).map(|(a, b)| a * b).sum::<f64>() + o.offset;
        let a1: f64 = if is_weib && k_anc1 > 0 {
            o.a1.iter().zip(a1_p.iter()).map(|(a, b)| a * b).sum()
        } else {
            0.0
        };
        let p = if is_weib { a1.clamp(-20.0, 20.0).exp() } else { 1.0 };
        let lnt = o.t.max(1e-30).ln();
        let has_t0 = o.t0 > 0.0;
        let lnt0 = if has_t0 { o.t0.ln() } else { 0.0 };
        let wd = if o.d { o.w } else { 0.0 };
        let (h_ee, h_ea, h_aa) = if aft {
            let u = lnt - eta;
            let ct = o.w * (p * u).clamp(-500.0, 500.0).exp();
            let (u0, c0) = if has_t0 {
                let uu = lnt0 - eta;
                (uu, o.w * (p * uu).clamp(-500.0, 500.0).exp())
            } else {
                (0.0, 0.0)
            };
            let ee = p * p * (ct - c0);
            let ea = wd * p - p * (ct * (1.0 + p * u) - c0 * (1.0 + p * u0));
            let aa = -wd * p * u + p * (ct * u * (1.0 + p * u) - c0 * u0 * (1.0 + p * u0));
            (ee, ea, aa)
        } else {
            let ct = o.w * (eta + p * lnt).clamp(-500.0, 500.0).exp();
            let c0 = if has_t0 {
                o.w * (eta + p * lnt0).clamp(-500.0, 500.0).exp()
            } else {
                0.0
            };
            let ee = ct - c0;
            let ea = p * (ct * lnt - c0 * lnt0);
            let aa = -wd * p * lnt + p * (ct * lnt * (1.0 + p * lnt) - c0 * lnt0 * (1.0 + p * lnt0));
            (ee, ea, aa)
        };
        for j in 0..k_main {
            for k in j..k_main {
                let v = h_ee * o.x[j] * o.x[k];
                hm[j][k] += v;
                if k != j {
                    hm[k][j] += v;
                }
            }
            if is_weib && k_anc1 > 0 {
                for k in 0..k_anc1 {
                    let v = h_ea * o.x[j] * o.a1[k];
                    hm[j][k_main + k] += v;
                    hm[k_main + k][j] += v;
                }
            }
        }
        if is_weib && k_anc1 > 0 {
            for j in 0..k_anc1 {
                for k in j..k_anc1 {
                    let v = h_aa * o.a1[j] * o.a1[k];
                    hm[k_main + j][k_main + k] += v;
                    if k != j {
                        hm[k_main + k][k_main + j] += v;
                    }
                }
            }
        }
    }
    hm
}

/// Fit parametric survival regression (`streg`) with optional ancillary params, frailty, robust/cluster VCE.
#[allow(clippy::too_many_arguments)]
pub fn fit_streg(
    obs: &[StregObs],
    dist: StDist,
    aft: bool,
    k_main: usize,
    k_anc1: usize,
    k_anc2: usize,
    has_cons: bool,
    frailty: Option<&str>,
    shared_n_groups: Option<usize>,
    vce_kind: &str,
) -> Result<StregFitOutput, String> {
    let total_d: f64 = obs.iter().filter(|o| o.d).map(|o| o.w).sum();
    let total_t: f64 = obs.iter().map(|o| (o.t - o.t0).max(0.0) * o.w).sum();
    let mean_rate = (total_d / total_t.max(1e-12)).max(1e-6);
    let has_f = frailty.is_some();
    let n_params = k_main + k_anc1 + k_anc2 + if has_f { 1 } else { 0 };

    // Build sensible starting point
    let mut init = vec![0.0_f64; n_params];
    if has_cons && k_main > 0 {
        init[k_main - 1] = if aft {
            (-mean_rate.ln()).clamp(-10.0, 10.0)
        } else {
            mean_rate.ln().clamp(-10.0, 10.0)
        };
    }
    if k_anc2 > 0 {
        init[k_main + k_anc1 + k_anc2 - 1] = 0.5; // kappa init for ggamma
    }

    // Always fit non-frailty model first (gives exact ll_0 / warm start / chibar2 test!)
    let n_nf = k_main + k_anc1 + k_anc2;
    let nf_ll_fn = |p: &[f64]| streg_loglik(obs, dist, aft, k_main, k_anc1, k_anc2, None, None, p);
    let (p_nf_1, _) = optimize_bfgs(nf_ll_fn, &init[..n_nf], 180);
    let (p_nf_2, _) = optimize_bfgs(nf_ll_fn, &p_nf_1, 180);
    let (p_nf, ll_nf) = polish_nr(nf_ll_fn, &p_nf_2, 15);

    // Null model (constant-only) for LR chi2 — seeded fresh, never from full-model params!
    let k_slope = if has_cons && k_main > 0 { k_main - 1 } else { k_main };
    let null_fn = |q: &[f64]| -> f64 {
        let mut full = vec![0.0_f64; n_nf];
        let mut qi = 0usize;
        if has_cons && k_main > 0 {
            full[k_main - 1] = q[qi];
            qi += 1;
        }
        for j in 0..k_anc1 {
            full[k_main + j] = q[qi];
            qi += 1;
        }
        for j in 0..k_anc2 {
            full[k_main + k_anc1 + j] = q[qi];
            qi += 1;
        }
        nf_ll_fn(&full)
    };
    let mut q_init = Vec::new();
    if has_cons && k_main > 0 {
        q_init.push(init[k_main - 1]);
    }
    q_init.extend(std::iter::repeat_n(0.0, k_anc1));
    q_init.extend(std::iter::repeat_n(0.5, k_anc2));
    let (q_nf1, _) = optimize_bfgs(null_fn, &q_init, 150);
    let (_, ll_0_nf) = polish_nr(null_fn, &q_nf1, 10);

    let (params, ll, ll_0, ll_nonfrailty) = if has_f {
        let mut f_init = p_nf.clone();
        f_init.push(-0.5); // theta ~ 0.6
        let f_ll_fn =
            |p: &[f64]| streg_loglik(obs, dist, aft, k_main, k_anc1, k_anc2, frailty, shared_n_groups, p);
        let (p1, l1) = optimize_bfgs(f_ll_fn, &f_init, 200);
        // Check if boundary theta -> 0 is better
        let mut f_init2 = p_nf.clone();
        f_init2.push(-12.0);
        let (p2, l2) = optimize_bfgs(f_ll_fn, &f_init2, 120);
        let (best_p, _best_ll) = if l2 > l1 + 1e-6 { (p2, l2) } else { (p1, l1) };
        let (best_p, best_ll) = if best_p[n_params - 1] > -10.0 {
            let (bp, _) = optimize_bfgs(f_ll_fn, &best_p, 200);
            polish_nr(f_ll_fn, &bp, 15)
        } else {
            // Keep non-frailty optimum when frailty hits boundary theta -> 0
            let mut bp = p_nf.clone();
            bp.push(-15.0);
            let bl = f_ll_fn(&bp);
            (bp, bl.max(ll_nf))
        };
        // Null frailty model for LR chi2 — seeded fresh with two lntheta starts!
        let null_f_fn = |q: &[f64]| -> f64 {
            let mut full = vec![0.0_f64; n_params];
            let mut qi = 0usize;
            if has_cons && k_main > 0 {
                full[k_main - 1] = q[qi];
                qi += 1;
            }
            for j in 0..k_anc1 + k_anc2 {
                full[k_main + j] = q[qi];
                qi += 1;
            }
            full[n_params - 1] = q[qi];
            f_ll_fn(&full)
        };
        let mut qf1_init = q_init.clone();
        qf1_init.push(-0.5);
        let (qf1, lqf1) = optimize_bfgs(null_f_fn, &qf1_init, 150);
        let mut qf2_init = q_init.clone();
        qf2_init.push(-5.0);
        let (qf2, lqf2) = optimize_bfgs(null_f_fn, &qf2_init, 150);
        let qf_best = if lqf2 > lqf1 { qf2 } else { qf1 };
        let (_, ll_0_f) = polish_nr(null_f_fn, &qf_best, 10);
        (best_p, best_ll, ll_0_f.max(ll_0_nf), Some(ll_nf))
    } else {
        (p_nf, ll_nf, ll_0_nf, None)
    };

    let f_ll_fn =
        |p: &[f64]| streg_loglik(obs, dist, aft, k_main, k_anc1, k_anc2, frailty, shared_n_groups, p);
    let use_exact_nf = matches!(dist, StDist::Exponential | StDist::Weibull);
    let v_oim = if has_f && params[n_params - 1] <= -10.0 {
        // Boundary theta -> 0: invert only the non-frailty n_nf x n_nf Hessian block
        let p_sub = &params[..n_nf];
        let mut h_sub = if use_exact_nf {
            exact_weib_exp_neg_hess(obs, dist, aft, k_main, k_anc1, p_sub)
        } else {
            neg_hessian(nf_ll_fn, p_sub)
        };
        for j in 0..n_nf {
            if !h_sub[j][j].is_finite() || h_sub[j][j] < 1e-10 {
                h_sub[j][j] = 1e-8;
            }
        }
        let v_sub = invert_matrix(&h_sub).unwrap_or_else(|_| vec![vec![0.0; n_nf]; n_nf]);
        let mut v_full = vec![vec![0.0_f64; n_params]; n_params];
        for j in 0..n_nf {
            for k in 0..n_nf {
                v_full[j][k] = v_sub[j][k];
            }
        }
        v_full
    } else {
        let mut h_mat = if !has_f && use_exact_nf {
            exact_weib_exp_neg_hess(obs, dist, aft, k_main, k_anc1, &params)
        } else {
            neg_hessian(f_ll_fn, &params)
        };
        for j in 0..n_params {
            if !h_mat[j][j].is_finite() || h_mat[j][j] < 1e-10 {
                h_mat[j][j] = 1e-8;
            }
        }
        invert_matrix(&h_mat).unwrap_or_else(|_| vec![vec![0.0; n_params]; n_params])
    };

    let (v_mat, is_wald) = if vce_kind == "robust" || vce_kind == "cluster" {
        let mut by_cl: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
        let eps = 1e-5_f64;
        for o in obs {
            let entry = by_cl
                .entry(o.cluster_key.as_str())
                .or_insert_with(|| vec![0.0_f64; n_params]);
            let single = std::slice::from_ref(o);
            let mut pp = params.clone();
            let mut pm = params.clone();
            for j in 0..n_params {
                let h = (eps * params[j].abs().max(1.0)).min(1e-4);
                pp[j] = params[j] + h;
                pm[j] = params[j] - h;
                let lp = streg_loglik(single, dist, aft, k_main, k_anc1, k_anc2, frailty, None, &pp);
                let lm = streg_loglik(single, dist, aft, k_main, k_anc1, k_anc2, frailty, None, &pm);
                entry[j] += (lp - lm) / (2.0 * h);
                pp[j] = params[j];
                pm[j] = params[j];
            }
        }
        let mut meat = vec![vec![0.0_f64; n_params]; n_params];
        for sv in by_cl.values() {
            for j in 0..n_params {
                for k in 0..n_params {
                    meat[j][k] += sv[j] * sv[k];
                }
            }
        }
        let g = by_cl.len();
        let scale = if g > 1 { g as f64 / (g - 1) as f64 } else { 1.0 };
        (crate::regression::sandwich_matrix(&v_oim, &meat, scale), true)
    } else {
        (v_oim, false)
    };

    let (theta, theta_se) = if has_f {
        let lnt = params[n_params - 1];
        let th = lnt.clamp(-18.0, 6.0).exp();
        let se_lnt = v_mat[n_params - 1][n_params - 1].max(0.0).sqrt();
        (Some(th), Some(th * se_lnt))
    } else {
        (None, None)
    };

    let chi2 = if k_slope == 0 {
        0.0
    } else if is_wald {
        let b_s = &params[..k_slope];
        let mut v_s = vec![vec![0.0_f64; k_slope]; k_slope];
        for j in 0..k_slope {
            for k in 0..k_slope {
                v_s[j][k] = v_mat[j][k];
            }
        }
        solve_linear_system(&v_s, b_s)
            .map(|vb| b_s.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
            .unwrap_or(0.0)
    } else {
        (2.0 * (ll - ll_0)).max(0.0)
    };
    let p_chi2 = if k_slope > 0 {
        chi2_sf(chi2, k_slope as f64)
    } else {
        f64::NAN
    };

    Ok(StregFitOutput {
        params,
        v_mat,
        ll,
        ll_0,
        chi2,
        p_chi2,
        is_wald,
        theta,
        theta_se,
        ll_nonfrailty,
    })
}
