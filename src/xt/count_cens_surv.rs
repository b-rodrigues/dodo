#![allow(clippy::needless_range_loop)]
//! Pure numerical engines for Wave 6 Stata 19 `[XT]` panel estimators:
//! - `xtnbreg` (Beta RE, conditional HHG FE, pooled NB1 comparison)
//! - `xtpoisson, re normal` (1D Gaussian RE Poisson via `mvaghermite` / `ghermite`)
//! - `xttobit` and `xtintreg` (unified 1D Gaussian RE censored / interval regression)
//! - `xtstreg` (1D Gaussian RE parametric survival: exponential, weibull, lognormal, loglogistic, gamma)
//! - `xtheckman` (2D Gaussian RE Heckman sample selection via Naylor-Smith `mvaghermite`)


use crate::bma::ln_gamma;
use crate::regression::{
    chi2_sf, digamma, invert_matrix, normal_cdf, sandwich_matrix, solve_linear_system,
};
use crate::xt::gee_binary::{normal_log_cdf_and_mills, normal_log_pdf};
use crate::xt::mlogit::try_build_nd_gh_grid;
use crate::xt::{gh_rule, log_sum_exp, GhRule, IntMethod};

// ---------------------------------------------------------------------------
// Shared optimization & matrix helpers
// ---------------------------------------------------------------------------

fn safe_invert_sym(m: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    if let Ok(inv) = invert_matrix(m) {
        return Ok(inv);
    }
    let p = m.len();
    let base = (0..p).map(|i| m[i][i].abs()).fold(1.0_f64, f64::max);
    let mut lam = 1e-10 * base;
    for _ in 0..12 {
        let mut mr = m.to_vec();
        for (i, row) in mr.iter_mut().enumerate().take(p) {
            row[i] += lam;
        }
        if let Ok(inv) = invert_matrix(&mr) {
            return Ok(inv);
        }
        lam *= 10.0;
    }
    Err("singular information matrix".to_string())
}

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

fn cluster_sandwich(
    oim_v: &[Vec<f64>],
    panel_scores: &[Vec<f64>],
    cluster_ids: &[usize],
    n_clust: usize,
) -> Vec<Vec<f64>> {
    let p = oim_v.len();
    let mut cl_scores = vec![vec![0.0_f64; p]; n_clust];
    for (pi, ps) in panel_scores.iter().enumerate() {
        let cid = cluster_ids[pi];
        for j in 0..p {
            cl_scores[cid][j] += ps[j];
        }
    }
    let mut meat = vec![vec![0.0_f64; p]; p];
    for cs in &cl_scores {
        for i in 0..p {
            for j in 0..p {
                meat[i][j] += cs[i] * cs[j];
            }
        }
    }
    let scale = if n_clust > 1 {
        n_clust as f64 / (n_clust as f64 - 1.0)
    } else {
        1.0
    };
    sandwich_matrix(oim_v, &meat, scale)
}

fn col_rms_scales(x_mat: &[Vec<f64>]) -> Vec<f64> {
    let n = x_mat.len().max(1) as f64;
    let p = x_mat.first().map_or(0, |r| r.len());
    (0..p)
        .map(|j| {
            let s2: f64 = x_mat.iter().map(|r| r[j] * r[j]).sum();
            (s2 / n).sqrt().max(1.0)
        })
        .collect()
}

fn fd_grad_scaled<F: Fn(&[f64]) -> f64>(f: &F, theta: &[f64], scales: &[f64]) -> Vec<f64> {
    let p = theta.len();
    let mut g = vec![0.0_f64; p];
    let mut t = theta.to_vec();
    for i in 0..p {
        let sc = scales.get(i).copied().unwrap_or(1.0).max(1.0);
        let h = 1e-6 / sc;
        let o = t[i];
        t[i] = o + h;
        let fp = f(&t);
        t[i] = o - h;
        let fm = f(&t);
        t[i] = o;
        g[i] = (fp - fm) / (2.0 * h);
    }
    g
}

fn fd_grad<F: Fn(&[f64]) -> f64>(f: &F, theta: &[f64]) -> Vec<f64> {
    let p = theta.len();
    let mut g = vec![0.0_f64; p];
    let mut t = theta.to_vec();
    for i in 0..p {
        let h = 1e-6 * (1.0 + t[i].abs());
        let o = t[i];
        t[i] = o + h;
        let fp = f(&t);
        t[i] = o - h;
        let fm = f(&t);
        t[i] = o;
        g[i] = (fp - fm) / (2.0 * h);
    }
    g
}

fn fd_neg_hess_scaled<F: Fn(&[f64]) -> f64>(
    f: &F,
    theta: &[f64],
    scales: &[f64],
    step_base: f64,
) -> Vec<Vec<f64>> {
    let p = theta.len();
    let f0 = f(theta);
    let mut h = vec![0.0_f64; p];
    for i in 0..p {
        let sc = scales.get(i).copied().unwrap_or(1.0).max(1.0);
        h[i] = step_base / sc;
    }
    let mut nh = vec![vec![0.0_f64; p]; p];
    let mut t = theta.to_vec();
    for i in 0..p {
        t[i] = theta[i] + h[i];
        let fp = f(&t);
        t[i] = theta[i] - h[i];
        let fm = f(&t);
        t[i] = theta[i];
        nh[i][i] = -(fp - 2.0 * f0 + fm) / (h[i] * h[i]);
    }
    for i in 0..p {
        for j in (i + 1)..p {
            t[i] = theta[i] + h[i];
            t[j] = theta[j] + h[j];
            let fpp = f(&t);
            t[j] = theta[j] - h[j];
            let fpm = f(&t);
            t[i] = theta[i] - h[i];
            let fmm = f(&t);
            t[j] = theta[j] + h[j];
            let fmp = f(&t);
            t[i] = theta[i];
            t[j] = theta[j];
            let hij = -(fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j]);
            nh[i][j] = hij;
            nh[j][i] = hij;
        }
    }
    nh
}

/// Compute symmetric negative Hessian `H = -d^2 ll / d theta d theta'` from an
/// analytical gradient function using only `2p` central-difference evaluations.
fn hess_from_grad<G: Fn(&[f64]) -> Vec<f64>>(
    grad_fn: &G,
    theta: &[f64],
    scales: &[f64],
) -> Vec<Vec<f64>> {
    let p = theta.len();
    let mut nh = vec![vec![0.0_f64; p]; p];
    let mut t = theta.to_vec();
    for j in 0..p {
        let sc = scales.get(j).copied().unwrap_or(1.0).max(1.0);
        let h = 1e-6 / sc;
        let o = t[j];
        t[j] = o + h;
        let gp = grad_fn(&t);
        t[j] = o - h;
        let gm = grad_fn(&t);
        t[j] = o;
        for i in 0..p {
            nh[i][j] = -(gp[i] - gm[i]) / (2.0 * h);
        }
    }
    for i in 0..p {
        for j in (i + 1)..p {
            let avg = 0.5 * (nh[i][j] + nh[j][i]);
            nh[i][j] = avg;
            nh[j][i] = avg;
        }
    }
    nh
}

/// Maximize a smooth scalar function `ll_fn` using an analytical gradient `grad_fn`
/// in scaled coordinates `u_j = theta_j * scales[j]` via BFGS + optional damped Newton polish.
fn maximize_bfgs_grad<F, G>(
    ll_fn: &F,
    grad_fn: &G,
    init: &[f64],
    scales: &[f64],
    max_it: usize,
    newton_polish: usize,
) -> (Vec<f64>, f64, bool)
where
    F: Fn(&[f64]) -> f64,
    G: Fn(&[f64]) -> Vec<f64>,
{
    let p = init.len();
    let sc: Vec<f64> = (0..p)
        .map(|i| scales.get(i).copied().unwrap_or(1.0).max(1.0))
        .collect();
    let unit = vec![1.0_f64; p];
    let eval_g_u = |u: &[f64]| -> Vec<f64> {
        let th: Vec<f64> = u.iter().zip(sc.iter()).map(|(ui, si)| ui / si).collect();
        grad_fn(&th).iter().zip(sc.iter()).map(|(gi, si)| gi / si).collect()
    };
    let eval_ll_u = |u: &[f64]| -> f64 {
        let th: Vec<f64> = u.iter().zip(sc.iter()).map(|(ui, si)| ui / si).collect();
        ll_fn(&th)
    };
    let mut u: Vec<f64> = init.iter().zip(sc.iter()).map(|(ti, si)| ti * si).collect();
    let mut ll = eval_ll_u(&u);
    let mut grad = eval_g_u(&u);
    let mut inv_h = vec![vec![0.0_f64; p]; p];
    for (i, row) in inv_h.iter_mut().enumerate().take(p) {
        row[i] = 1.0;
    }
    let mut converged = false;
    for _ in 0..max_it {
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-6 {
            converged = true;
            break;
        }
        let mut dir = vec![0.0_f64; p];
        for i in 0..p {
            let mut s = 0.0;
            for j in 0..p {
                s += inv_h[i][j] * grad[j];
            }
            dir[i] = s;
        }
        let gdot: f64 = dir.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        if !gdot.is_finite() || gdot <= 0.0 {
            for (i, row) in inv_h.iter_mut().enumerate().take(p) {
                for (j, v) in row.iter_mut().enumerate().take(p) {
                    *v = if i == j { 1.0 } else { 0.0 };
                }
            }
            dir.copy_from_slice(&grad);
        }
        let max_step = dir.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = if max_step > 3.0 { 3.0 / max_step } else { 1.0 };
        let mut accepted = false;
        let mut next_u = u.clone();
        let mut next_ll = ll;
        for _ in 0..30 {
            for j in 0..p {
                next_u[j] = u[j] + alpha * dir[j];
            }
            let cll = eval_ll_u(&next_u);
            if cll.is_finite() && cll > ll + 1e-13 {
                next_ll = cll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            if gnorm < 1e-3 {
                converged = true;
            }
            break;
        }
        let next_g = eval_g_u(&next_u);
        if next_g.iter().any(|v| !v.is_finite()) {
            u = next_u;
            ll = next_ll;
            break;
        }
        let s_vec: Vec<f64> = (0..p).map(|j| next_u[j] - u[j]).collect();
        let y_vec: Vec<f64> = (0..p).map(|j| grad[j] - next_g[j]).collect();
        let sy: f64 = s_vec.iter().zip(y_vec.iter()).map(|(a, b)| a * b).sum();
        if sy > 1e-14 && sy.is_finite() {
            let rho = 1.0 / sy;
            let mut hy = vec![0.0_f64; p];
            for i in 0..p {
                for j in 0..p {
                    hy[i] += inv_h[i][j] * y_vec[j];
                }
            }
            let yhy: f64 = y_vec.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            let c1 = (sy + yhy) * rho * rho;
            for i in 0..p {
                for j in 0..p {
                    inv_h[i][j] += c1 * s_vec[i] * s_vec[j]
                        - rho * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                }
            }
        }
        let rel_dl = (next_ll - ll).abs() / (ll.abs() + 1.0);
        u = next_u;
        ll = next_ll;
        grad = next_g;
        if rel_dl < 1e-12 && max_step * alpha < 1e-7 {
            converged = true;
            break;
        }
    }
    for _ in 0..newton_polish {
        let g = eval_g_u(&u);
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-7 {
            converged = true;
            break;
        }
        let nh = hess_from_grad(&eval_g_u, &u, &unit);
        let Ok(step) = solve_linear_system(&nh, &g) else {
            break;
        };
        if !step.iter().all(|v| v.is_finite()) {
            break;
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        while alpha > 1e-6 {
            let cand: Vec<f64> = u.iter().zip(step.iter()).map(|(a, b)| a + alpha * b).collect();
            let cll = eval_ll_u(&cand);
            if cll.is_finite() && cll >= ll - 1e-12 {
                let d_ll = (cll - ll).abs();
                u = cand;
                ll = cll;
                accepted = true;
                if d_ll < 1e-12 && step.iter().all(|s| (alpha * s).abs() < 1e-8) {
                    converged = true;
                }
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            if gnorm < 1e-3 {
                converged = true;
            }
            break;
        }
        if converged {
            break;
        }
    }
    if !converged {
        let gnorm = eval_g_u(&u).iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-4 {
            converged = true;
        }
    }
    let theta: Vec<f64> = u.iter().zip(sc.iter()).map(|(ui, si)| ui / si).collect();
    (theta, ll, converged)
}

/// Maximize a smooth scalar function `f` in scaled coordinates `u_j = theta_j * scales[j]`
/// via BFGS with optional damped Newton polish.
fn maximize_bfgs_scaled<F: Fn(&[f64]) -> f64>(
    f: &F,
    init: &[f64],
    scales: &[f64],
    max_it: usize,
    newton_polish_steps: usize,
) -> (Vec<f64>, f64, bool) {
    let p = init.len();
    let sc: Vec<f64> = (0..p)
        .map(|i| scales.get(i).copied().unwrap_or(1.0).max(1.0))
        .collect();
    let unit_scales = vec![1.0_f64; p];
    let f_u = |u: &[f64]| -> f64 {
        let th: Vec<f64> = u.iter().zip(sc.iter()).map(|(ui, si)| ui / si).collect();
        f(&th)
    };
    let mut u: Vec<f64> = init.iter().zip(sc.iter()).map(|(ti, si)| ti * si).collect();
    let mut ll = f_u(&u);
    let mut grad = fd_grad_scaled(&f_u, &u, &unit_scales);
    let mut inv_h = vec![vec![0.0_f64; p]; p];
    for (i, row) in inv_h.iter_mut().enumerate().take(p) {
        row[i] = 1.0;
    }
    let mut converged = false;
    for _ in 0..max_it {
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-5 {
            converged = true;
            break;
        }
        let mut dir = vec![0.0_f64; p];
        for i in 0..p {
            let mut s = 0.0;
            for j in 0..p {
                s += inv_h[i][j] * grad[j];
            }
            dir[i] = s;
        }
        let gdot: f64 = dir.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        if !gdot.is_finite() || gdot <= 0.0 {
            for (i, row) in inv_h.iter_mut().enumerate().take(p) {
                for (j, v) in row.iter_mut().enumerate().take(p) {
                    *v = if i == j { 1.0 } else { 0.0 };
                }
            }
            dir.copy_from_slice(&grad);
        }
        let max_step = dir.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = if max_step > 3.0 { 3.0 / max_step } else { 1.0 };
        let mut accepted = false;
        let mut next_u = u.clone();
        let mut next_ll = ll;
        for _ in 0..30 {
            for j in 0..p {
                next_u[j] = u[j] + alpha * dir[j];
            }
            let cll = f_u(&next_u);
            if cll.is_finite() && cll > ll + 1e-13 {
                next_ll = cll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            if gnorm < 1e-3 {
                converged = true;
            }
            break;
        }
        let next_g = fd_grad_scaled(&f_u, &next_u, &unit_scales);
        if next_g.iter().any(|v| !v.is_finite()) {
            u = next_u;
            ll = next_ll;
            break;
        }
        let s_vec: Vec<f64> = (0..p).map(|j| next_u[j] - u[j]).collect();
        let y_vec: Vec<f64> = (0..p).map(|j| grad[j] - next_g[j]).collect();
        let sy: f64 = s_vec.iter().zip(y_vec.iter()).map(|(a, b)| a * b).sum();
        if sy > 1e-14 && sy.is_finite() {
            let rho = 1.0 / sy;
            let mut hy = vec![0.0_f64; p];
            for i in 0..p {
                for j in 0..p {
                    hy[i] += inv_h[i][j] * y_vec[j];
                }
            }
            let yhy: f64 = y_vec.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            let c1 = (sy + yhy) * rho * rho;
            for i in 0..p {
                for j in 0..p {
                    inv_h[i][j] += c1 * s_vec[i] * s_vec[j]
                        - rho * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                }
            }
        }
        let rel_dl = (next_ll - ll).abs() / (ll.abs() + 1.0);
        u = next_u;
        ll = next_ll;
        grad = next_g;
        if rel_dl < 1e-10 && max_step * alpha < 1e-6 {
            converged = true;
            break;
        }
    }
    // Optional damped Newton polish in scaled coordinates for high-precision MLE
    for _ in 0..newton_polish_steps {
        let g = fd_grad_scaled(&f_u, &u, &unit_scales);
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-5 {
            converged = true;
            break;
        }
        let nh = fd_neg_hess_scaled(&f_u, &u, &unit_scales, 1e-4);
        let Ok(step) = solve_linear_system(&nh, &g) else {
            break;
        };
        if !step.iter().all(|v| v.is_finite()) {
            break;
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        while alpha > 1e-6 {
            let cand: Vec<f64> = u.iter().zip(step.iter()).map(|(a, b)| a + alpha * b).collect();
            let cll = f_u(&cand);
            if cll.is_finite() && cll >= ll - 1e-12 {
                let d_ll = (cll - ll).abs();
                u = cand;
                ll = cll;
                accepted = true;
                if d_ll < 1e-11 && step.iter().all(|s| (alpha * s).abs() < 1e-7) {
                    converged = true;
                }
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            if gnorm < 1e-3 {
                converged = true;
            }
            break;
        }
        if converged {
            break;
        }
    }
    if !converged {
        let gnorm = fd_grad_scaled(&f_u, &u, &unit_scales)
            .iter()
            .map(|v| v * v)
            .sum::<f64>()
            .sqrt();
        if gnorm < 1e-4 {
            converged = true;
        }
    }
    let theta: Vec<f64> = u.iter().zip(sc.iter()).map(|(ui, si)| ui / si).collect();
    (theta, ll, converged)
}

fn maximize_bfgs_newton<F: Fn(&[f64]) -> f64>(
    f: &F,
    init: &[f64],
    max_it: usize,
) -> (Vec<f64>, f64, bool) {
    let unit = vec![1.0_f64; init.len()];
    maximize_bfgs_scaled(f, init, &unit, max_it, 4)
}

/// Transform VCE from raw `theta` to natural scale via central-difference Jacobian.
fn delta_vcov<F: Fn(&[f64]) -> Vec<f64>>(raw_v: &[Vec<f64>], raw_theta: &[f64], map: F) -> Vec<Vec<f64>> {
    let p = raw_theta.len();
    let y0 = map(raw_theta);
    let m = y0.len();
    let mut jac = vec![vec![0.0_f64; p]; m];
    let mut t = raw_theta.to_vec();
    for j in 0..p {
        let h = 1e-6 * (1.0 + t[j].abs());
        let o = t[j];
        t[j] = o + h;
        let yp = map(&t);
        t[j] = o - h;
        let ym = map(&t);
        t[j] = o;
        for a in 0..m {
            jac[a][j] = (yp[a] - ym[a]) / (2.0 * h);
        }
    }
    let mut tmp = vec![vec![0.0_f64; p]; m];
    for a in 0..m {
        for j in 0..p {
            let mut s = 0.0;
            for i in 0..p {
                s += jac[a][i] * raw_v[i][j];
            }
            tmp[a][j] = s;
        }
    }
    let mut out = vec![vec![0.0_f64; m]; m];
    for a in 0..m {
        for b in 0..m {
            let mut s = 0.0;
            for j in 0..p {
                s += tmp[a][j] * jac[b][j];
            }
            out[a][b] = s;
        }
    }
    out
}

/// Generic 1D Naylor-Smith adaptive / nonadaptive GHQ integrator for panel log-likelihood.
/// `obs_ll_fn(u)` computes `sum_{t in panel} log f(y_{it} | xb_{it} + u)`.
#[derive(Clone, Copy)]
struct Adapt1D {
    mu: f64,
    tau: f64,
}

fn adapt_panels_1d<F>(
    adapt_scale: bool,
    n_panels: usize,
    rule: &GhRule,
    adapts: &mut [Adapt1D],
    max_iter: usize,
    panel_ll_fn: F,
) where
    F: Fn(usize, f64) -> f64,
{
    let q = rule.z.len();
    let mut lterms = vec![0.0_f64; q];
    let mut us = vec![0.0_f64; q];
    for (pi, ad) in adapts.iter_mut().enumerate().take(n_panels) {
        let mut mu = ad.mu;
        let mut tau = ad.tau;
        for _ in 0..max_iter {
            let ltau = tau.ln();
            for m in 0..q {
                let am = rule.z[m];
                let u = mu + tau * am;
                us[m] = u;
                lterms[m] = ltau + rule.log_w[m] + 0.5 * am * am - 0.5 * u * u + panel_ll_fn(pi, u);
            }
            let ll_i = log_sum_exp(&lterms);
            if !ll_i.is_finite() {
                break;
            }
            let mut m1 = 0.0;
            for m in 0..q {
                m1 += (lterms[m] - ll_i).exp() * us[m];
            }
            let mut v = 0.0;
            for m in 0..q {
                let d = us[m] - m1;
                v += (lterms[m] - ll_i).exp() * d * d;
            }
            let t_new = if adapt_scale { v.clamp(1e-8, 25.0).sqrt() } else { 1.0 };
            let chg = (m1 - mu).abs() + (t_new - tau).abs();
            mu = m1;
            tau = t_new;
            if chg < 1e-11 {
                break;
            }
        }
        ad.mu = mu;
        ad.tau = tau;
    }
}

fn eval_panels_1d_ll<F>(
    n_panels: usize,
    rule: &GhRule,
    method: IntMethod,
    adapts: &[Adapt1D],
    panel_ll_fn: F,
) -> f64
where
    F: Fn(usize, f64) -> f64,
{
    let q = rule.z.len();
    let is_adapt = matches!(method, IntMethod::Mvaghermite | IntMethod::Aghermite);
    let mut lterms = vec![0.0_f64; q];
    let mut total = 0.0_f64;
    for pi in 0..n_panels {
        if is_adapt {
            let ad = adapts[pi];
            let ltau = ad.tau.ln();
            for m in 0..q {
                let am = rule.z[m];
                let u = ad.mu + ad.tau * am;
                lterms[m] = ltau + rule.log_w[m] + 0.5 * am * am - 0.5 * u * u + panel_ll_fn(pi, u);
            }
        } else {
            for m in 0..q {
                lterms[m] = rule.log_w[m] + panel_ll_fn(pi, rule.z[m]);
            }
        }
        total += log_sum_exp(&lterms);
    }
    total
}

/// Optimize a 1D-quadrature RE model with Naylor-Smith adaptation & re-adapted OIM Hessian.
#[allow(clippy::too_many_arguments)]
fn optimize_1d_re<F, P, C>(
    n_panels: usize,
    init: &[f64],
    scales: &[f64],
    rule: &GhRule,
    method: IntMethod,
    precompute: P,
    panel_ll_fn: F,
) -> (Vec<f64>, Vec<Vec<f64>>, f64, Vec<Adapt1D>, bool)
where
    P: Fn(&[f64]) -> C,
    F: Fn(&C, &[f64], usize, f64) -> f64,
{
    let is_adapt = matches!(method, IntMethod::Mvaghermite | IntMethod::Aghermite);
    let adapt_scale = method == IntMethod::Mvaghermite;
    let mut adapts = vec![Adapt1D { mu: 0.0, tau: 1.0 }; n_panels];
    let mut theta = init.to_vec();
    if is_adapt {
        let ctx = precompute(&theta);
        adapt_panels_1d(adapt_scale, n_panels, rule, &mut adapts, 25, |pi, u| panel_ll_fn(&ctx, &theta, pi, u));
    }
    let ctx0 = precompute(&theta);
    let mut ll = eval_panels_1d_ll(n_panels, rule, method, &adapts, |pi, u| panel_ll_fn(&ctx0, &theta, pi, u));

    // Outer adaptation + scaled BFGS loop (skip Newton polish on intermediate passes)
    let mut fixed = !is_adapt;
    let mut converged = false;
    for outer in 0..8 {
        let ads_snap = adapts.clone();
        let polish = if fixed { 2 } else { 0 };
        let (cand, cll, conv) = maximize_bfgs_scaled(
            &|th| {
                let ctx = precompute(th);
                eval_panels_1d_ll(n_panels, rule, method, &ads_snap, |pi, u| panel_ll_fn(&ctx, th, pi, u))
            },
            &theta,
            scales,
            if outer == 0 { 80 } else { 40 },
            polish,
        );
        let rel_dl = (cll - ll).abs() / (ll.abs() + 1.0);
        theta = cand;
        ll = cll;
        if fixed {
            converged = conv || rel_dl < 1e-10;
            break;
        }
        let ctx = precompute(&theta);
        adapt_panels_1d(adapt_scale, n_panels, rule, &mut adapts, 25, |pi, u| panel_ll_fn(&ctx, &theta, pi, u));
        let new_ll = eval_panels_1d_ll(n_panels, rule, method, &adapts, |pi, u| panel_ll_fn(&ctx, &theta, pi, u));
        let adapt_dl = (new_ll - ll).abs() / (ll.abs() + 1.0);
        ll = new_ll;
        if rel_dl < 1e-7 && adapt_dl < 1e-7 {
            fixed = true;
        }
    }
    if !fixed {
        let ctx = precompute(&theta);
        adapt_panels_1d(adapt_scale, n_panels, rule, &mut adapts, 30, |pi, u| panel_ll_fn(&ctx, &theta, pi, u));
        let ads_snap = adapts.clone();
        let (cand, cll, conv) = maximize_bfgs_scaled(
            &|th| {
                let ctx_i = precompute(th);
                eval_panels_1d_ll(n_panels, rule, method, &ads_snap, |pi, u| panel_ll_fn(&ctx_i, th, pi, u))
            },
            &theta,
            scales,
            40,
            2,
        );
        theta = cand;
        ll = cll;
        converged = conv;
        if is_adapt {
            let ctx = precompute(&theta);
            adapt_panels_1d(adapt_scale, n_panels, rule, &mut adapts, 20, |pi, u| panel_ll_fn(&ctx, &theta, pi, u));
        }
    }
    let ads_snap = adapts.clone();
    let nh = fd_neg_hess_scaled(
        &|th| {
            let ctx = precompute(th);
            eval_panels_1d_ll(n_panels, rule, method, &ads_snap, |pi, u| {
                panel_ll_fn(&ctx, th, pi, u)
            })
        },
        &theta,
        scales,
        1e-4,
    );
    (theta, nh, ll, adapts, converged)
}

/// Tail-safe `ln(Phi(b) - Phi(a))` for interval censoring.
pub fn normal_log_diff_cdf(a: f64, b: f64) -> f64 {
    if b <= a {
        return -1e30;
    }
    if a > 0.0 {
        // Flip signs: Phi(b) - Phi(a) = Phi(-a) - Phi(-b)
        let (la, _) = normal_log_cdf_and_mills(-a);
        let (lb, _) = normal_log_cdf_and_mills(-b);
        let diff = (lb - la).min(-1e-16);
        la + (-diff.exp_m1()).max(1e-300).ln()
    } else if b < 0.0 {
        let (lb, _) = normal_log_cdf_and_mills(b);
        let (la, _) = normal_log_cdf_and_mills(a);
        let diff = (la - lb).min(-1e-16);
        lb + (-diff.exp_m1()).max(1e-300).ln()
    } else {
        let p = (normal_cdf(b) - normal_cdf(a)).max(1e-300);
        p.ln()
    }
}

/// Ordinary least squares starting values `(beta, sigma)` for continuous outcomes.
fn ols_init(x_mat: &[Vec<f64>], y: &[f64]) -> (Vec<f64>, f64) {
    let n = x_mat.len();
    let p = x_mat[0].len();
    let mut xtx = vec![vec![0.0_f64; p]; p];
    let mut xty = vec![0.0_f64; p];
    for i in 0..n {
        for a in 0..p {
            xty[a] += x_mat[i][a] * y[i];
            for b in a..p {
                xtx[a][b] += x_mat[i][a] * x_mat[i][b];
            }
        }
    }
    for i in 0..p {
        for j in (i + 1)..p {
            xtx[j][i] = xtx[i][j];
        }
        xtx[i][i] += 1e-8;
    }
    let beta = solve_linear_system(&xtx, &xty).unwrap_or_else(|_| vec![0.0; p]);
    let mut rss = 0.0;
    for i in 0..n {
        let pred: f64 = x_mat[i].iter().zip(beta.iter()).map(|(a, b)| a * b).sum();
        let e = y[i] - pred;
        rss += e * e;
    }
    let sig = (rss / (n.saturating_sub(p).max(1) as f64)).sqrt().max(0.05);
    (beta, sig)
}

// ---------------------------------------------------------------------------
// 1. Negative binomial panel models (`xtnbreg, re` and `xtnbreg, fe`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct XtnbregResult {
    pub beta: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub ses: Vec<f64>,
    pub ln_r: f64,
    pub ln_s: f64,
    pub r: f64,
    pub s: f64,
    pub ll: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub converged: bool,
}

fn nb_re_panel_ll(
    panels: &[Vec<usize>],
    y: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    theta: &[f64],
    p_x: usize,
) -> f64 {
    let ln_r = theta[p_x].clamp(-12.0, 12.0);
    let ln_s = theta[p_x + 1].clamp(-12.0, 12.0);
    let r = ln_r.exp();
    let s = ln_s.exp();
    let lgr = ln_gamma(r);
    let lgs = ln_gamma(s);
    let lgrs = ln_gamma(r + s);
    let mut tot = 0.0_f64;
    for grp in panels {
        let mut l_sum = 0.0_f64;
        let mut y_sum = 0.0_f64;
        let mut inner = 0.0_f64;
        for &row in grp {
            let x = &x_mat[row];
            let mut eta = off[row];
            for j in 0..p_x {
                eta += x[j] * theta[j];
            }
            let lam = eta.clamp(-25.0, 25.0).exp();
            let yi = y[row];
            l_sum += lam;
            y_sum += yi;
            inner += ln_gamma(lam + yi) - ln_gamma(lam) - ln_gamma(yi + 1.0);
        }
        tot += lgrs + ln_gamma(r + l_sum) + ln_gamma(s + y_sum)
            - lgr
            - lgs
            - ln_gamma(r + s + l_sum + y_sum)
            + inner;
    }
    tot
}

fn nb_pooled_nb1_ll(y: &[f64], x_mat: &[Vec<f64>], off: &[f64], theta: &[f64], p_x: usize) -> f64 {
    let delta = theta[p_x].clamp(-12.0, 12.0).exp();
    let log_p = -(1.0 + delta).ln();
    let log_q = delta.ln() - (1.0 + delta).ln();
    let mut tot = 0.0_f64;
    for row in 0..y.len() {
        let x = &x_mat[row];
        let mut eta = off[row];
        for j in 0..p_x {
            eta += x[j] * theta[j];
        }
        let lam = eta.clamp(-25.0, 25.0).exp();
        let yi = y[row];
        tot += ln_gamma(lam + yi) - ln_gamma(lam) - ln_gamma(yi + 1.0) + lam * log_p + yi * log_q;
    }
    tot
}

pub fn fit_xtnbreg_re(
    panels: &[Vec<usize>],
    y: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    has_cons: bool,
    cluster_ids: Option<&[usize]>,
    n_clust: usize,
) -> Result<XtnbregResult, String> {
    let p_x = x_mat[0].len();
    // Initial intercept from log(mean(y / exp(off)))
    let mut sy = 0.0;
    let mut se = 0.0;
    for i in 0..y.len() {
        sy += y[i];
        se += off[i].clamp(-25.0, 25.0).exp();
    }
    let b0_init = (sy.max(0.5) / se.max(1e-6)).ln();
    let mut init_pool = vec![0.0_f64; p_x + 1];
    if has_cons {
        init_pool[p_x - 1] = b0_init;
    }
    init_pool[p_x] = 0.5;
    let (pool_th, ll_c, _) = maximize_bfgs_newton(
        &|th| nb_pooled_nb1_ll(y, x_mat, off, th, p_x),
        &init_pool,
        80,
    );

    let mut scales_re = col_rms_scales(x_mat);
    scales_re.push(1.0);
    scales_re.push(1.0);
    let mut init = vec![0.0_f64; p_x + 2];
    init[..p_x].copy_from_slice(&pool_th[..p_x]);
    init[p_x] = 2.0; // ln_r
    init[p_x + 1] = 2.0; // ln_s
fn nb_re_panel_grad(
    panels: &[Vec<usize>],
    y: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    theta: &[f64],
    p_x: usize,
) -> Vec<f64> {
    let r = theta[p_x].clamp(-12.0, 12.0).exp();
    let s = theta[p_x + 1].clamp(-12.0, 12.0).exp();
    let pr = digamma(r);
    let ps = digamma(s);
    let prs = digamma(r + s);
    let mut g = vec![0.0_f64; p_x + 2];
    for grp in panels {
        let mut l_sum = 0.0_f64;
        let mut y_sum = 0.0_f64;
        for &row in grp {
            let x = &x_mat[row];
            let mut eta = off[row];
            for j in 0..p_x {
                eta += x[j] * theta[j];
            }
            l_sum += eta.clamp(-25.0, 25.0).exp();
            y_sum += y[row];
        }
        let p_r_lsum = digamma(r + l_sum);
        let p_rs_all = digamma(r + s + l_sum + y_sum);
        let common = p_r_lsum - p_rs_all;
        for &row in grp {
            let x = &x_mat[row];
            let mut eta = off[row];
            for j in 0..p_x {
                eta += x[j] * theta[j];
            }
            let lam = eta.clamp(-25.0, 25.0).exp();
            let yi = y[row];
            let d_lam = (common + digamma(lam + yi) - digamma(lam)) * lam;
            for j in 0..p_x {
                g[j] += x[j] * d_lam;
            }
        }
        g[p_x] += r * (prs + p_r_lsum - pr - p_rs_all);
        g[p_x + 1] += s * (prs + digamma(s + y_sum) - ps - p_rs_all);
    }
    g
}

    let (mut theta, mut ll, mut conv) = maximize_bfgs_grad(
        &|th| nb_re_panel_ll(panels, y, x_mat, off, th, p_x),
        &|th| nb_re_panel_grad(panels, y, x_mat, off, th, p_x),
        &init,
        &scales_re,
        120,
        6,
    );
    // Try higher r/s starting point if needed (airacc has r=120.9, s=26.3)
    let mut init2 = init;
    init2[p_x] = 4.5;
    init2[p_x + 1] = 3.0;
    let (t2, ll2, c2) = maximize_bfgs_grad(
        &|th| nb_re_panel_ll(panels, y, x_mat, off, th, p_x),
        &|th| nb_re_panel_grad(panels, y, x_mat, off, th, p_x),
        &init2,
        &scales_re,
        120,
        6,
    );
    if ll2.is_finite() && ll2 > ll {
        theta = t2;
        ll = ll2;
        conv = c2;
    }

    let nh = hess_from_grad(
        &|th| nb_re_panel_grad(panels, y, x_mat, off, th, p_x),
        &theta,
        &scales_re,
    );
    let oim_v = safe_invert_sym(&nh)?;
    let vcov = if let Some(cids) = cluster_ids {
        let mut pscores = Vec::with_capacity(panels.len());
        for grp in panels {
            let one = vec![grp.clone()];
            pscores.push(fd_grad(&|th| nb_re_panel_ll(&one, y, x_mat, off, th, p_x), &theta));
        }
        cluster_sandwich(&oim_v, &pscores, cids, n_clust)
    } else {
        oim_v
    };
    let ses: Vec<f64> = (0..theta.len()).map(|i| vcov[i][i].max(0.0).sqrt()).collect();
    let p_slope = if has_cons { p_x.saturating_sub(1) } else { p_x };
    let slope_idx: Vec<usize> = (0..p_slope).collect();
    let (chi2, df_m) = wald_chi2_subset(&theta, &vcov, &slope_idx);
    let p_val = chi2_sf(chi2, df_m as f64);
    let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
    let p_c = if chi2_c > 0.0 { 0.5 * chi2_sf(chi2_c, 1.0) } else { 1.0 };
    let ln_r = theta[p_x];
    let ln_s = theta[p_x + 1];
    Ok(XtnbregResult {
        beta: theta,
        vcov,
        ses,
        ln_r,
        ln_s,
        r: ln_r.exp(),
        s: ln_s.exp(),
        ll,
        ll_c,
        chi2,
        df_m,
        p_val,
        chi2_c,
        p_c,
        converged: conv,
    })
}

fn nb_fe_panel_ll(
    panels: &[Vec<usize>],
    y: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    theta: &[f64],
    p_x: usize,
) -> f64 {
    let mut tot = 0.0_f64;
    for grp in panels {
        let mut l_sum = 0.0_f64;
        let mut y_sum = 0.0_f64;
        let mut inner = 0.0_f64;
        for &row in grp {
            let x = &x_mat[row];
            let mut eta = off[row];
            for j in 0..p_x {
                eta += x[j] * theta[j];
            }
            let lam = eta.clamp(-25.0, 25.0).exp();
            let yi = y[row];
            l_sum += lam;
            y_sum += yi;
            inner += ln_gamma(lam + yi) - ln_gamma(lam) - ln_gamma(yi + 1.0);
        }
        tot += ln_gamma(l_sum) + ln_gamma(y_sum + 1.0) - ln_gamma(l_sum + y_sum) + inner;
    }
    tot
}

fn nb_fe_panel_grad(
    panels: &[Vec<usize>],
    y: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    theta: &[f64],
    p_x: usize,
) -> Vec<f64> {
    let mut g = vec![0.0_f64; p_x];
    for grp in panels {
        let mut l_sum = 0.0_f64;
        let mut y_sum = 0.0_f64;
        for &row in grp {
            let x = &x_mat[row];
            let mut eta = off[row];
            for j in 0..p_x {
                eta += x[j] * theta[j];
            }
            l_sum += eta.clamp(-25.0, 25.0).exp();
            y_sum += y[row];
        }
        let common = digamma(l_sum) - digamma(l_sum + y_sum);
        for &row in grp {
            let x = &x_mat[row];
            let mut eta = off[row];
            for j in 0..p_x {
                eta += x[j] * theta[j];
            }
            let lam = eta.clamp(-25.0, 25.0).exp();
            let yi = y[row];
            let d_lam = (common + digamma(lam + yi) - digamma(lam)) * lam;
            for j in 0..p_x {
                g[j] += x[j] * d_lam;
            }
        }
    }
    g
}

pub fn fit_xtnbreg_fe(
    panels: &[Vec<usize>],
    y: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    has_cons: bool,
    cluster_ids: Option<&[usize]>,
    n_clust: usize,
) -> Result<XtnbregResult, String> {
    let p_x = x_mat[0].len();
    let mut sy = 0.0;
    let mut se = 0.0;
    for i in 0..y.len() {
        sy += y[i];
        se += off[i].clamp(-25.0, 25.0).exp();
    }
    let scales_fe = col_rms_scales(x_mat);
    let mut init = vec![0.0_f64; p_x];
    if has_cons {
        init[p_x - 1] = (sy.max(0.5) / se.max(1e-6)).ln();
    }
    let (theta, ll, conv) = maximize_bfgs_grad(
        &|th| nb_fe_panel_ll(panels, y, x_mat, off, th, p_x),
        &|th| nb_fe_panel_grad(panels, y, x_mat, off, th, p_x),
        &init,
        &scales_fe,
        120,
        6,
    );
    let nh = hess_from_grad(
        &|th| nb_fe_panel_grad(panels, y, x_mat, off, th, p_x),
        &theta,
        &scales_fe,
    );
    let oim_v = safe_invert_sym(&nh)?;
    let vcov = if let Some(cids) = cluster_ids {
        let mut pscores = Vec::with_capacity(panels.len());
        for grp in panels {
            let one = vec![grp.clone()];
            pscores.push(fd_grad(&|th| nb_fe_panel_ll(&one, y, x_mat, off, th, p_x), &theta));
        }
        cluster_sandwich(&oim_v, &pscores, cids, n_clust)
    } else {
        oim_v
    };
    let ses: Vec<f64> = (0..p_x).map(|i| vcov[i][i].max(0.0).sqrt()).collect();
    let p_slope = if has_cons { p_x.saturating_sub(1) } else { p_x };
    let slope_idx: Vec<usize> = (0..p_slope).collect();
    let (chi2, df_m) = wald_chi2_subset(&theta, &vcov, &slope_idx);
    let p_val = chi2_sf(chi2, df_m as f64);
    Ok(XtnbregResult {
        beta: theta,
        vcov,
        ses,
        ln_r: f64::NAN,
        ln_s: f64::NAN,
        r: f64::NAN,
        s: f64::NAN,
        ll,
        ll_c: f64::NAN,
        chi2,
        df_m,
        p_val,
        chi2_c: f64::NAN,
        p_c: f64::NAN,
        converged: conv,
    })
}

// ---------------------------------------------------------------------------
// 2. Gaussian RE Poisson (`xtpoisson, re normal`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct XtpoissonNormalResult {
    pub theta: Vec<f64>, // [beta..., lnsig2u]
    pub vcov: Vec<Vec<f64>>,
    pub ses: Vec<f64>,
    pub lnsig2u: f64,
    pub sigma_u: f64,
    pub ll: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub converged: bool,
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtpoisson_re_normal(
    panels: &[Vec<usize>],
    y: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    has_cons: bool,
    method: IntMethod,
    n_quad: usize,
    cluster_ids: Option<&[usize]>,
    n_clust: usize,
    init_theta: Option<&[f64]>,
) -> Result<XtpoissonNormalResult, String> {
    let p_x = x_mat[0].len();
    let pool_ll = |b: &[f64]| -> f64 {
        let mut s = 0.0;
        for row in 0..y.len() {
            let mut eta = off[row];
            for j in 0..p_x {
                eta += x_mat[row][j] * b[j];
            }
            let ec = eta.clamp(-30.0, 30.0);
            s += y[row] * ec - ec.exp() - ln_gamma(y[row] + 1.0);
        }
        s
    };
    let mut sy = 0.0;
    let mut se = 0.0;
    for i in 0..y.len() {
        sy += y[i];
        se += off[i].clamp(-25.0, 25.0).exp();
    }
    let mut init_p = vec![0.0; p_x];
    if has_cons {
        init_p[p_x - 1] = (sy.max(0.5) / se.max(1e-6)).ln();
    }
    let (pool_b, ll_c, _) = maximize_bfgs_newton(&pool_ll, &init_p, 80);

    let rule = gh_rule(n_quad);
    let mut scales_p = col_rms_scales(x_mat);
    scales_p.push(1.0);
    let mut init = if let Some(ov) = init_theta.filter(|s| s.len() == p_x + 1 && s.iter().all(|v| v.is_finite())) {
        ov.to_vec()
    } else {
        let mut v = pool_b;
        v.push(-2.0); // lnsig2u
        v
    };
    let _ = &mut init;
    let (theta, nh, ll, ads, conv) = optimize_1d_re(
        panels.len(),
        &init,
        &scales_p,
        &rule,
        method,
        |th| -> Vec<f64> {
            (0..y.len())
                .map(|row| {
                    let mut eta = off[row];
                    for j in 0..p_x { eta += x_mat[row][j] * th[j]; }
                    eta
                })
                .collect()
        },
        |xb, th, pi, u| {
            let su = (0.5 * th[p_x].clamp(-20.0, 10.0)).exp();
            let u_val = su * u;
            let mut s = 0.0;
            for &row in &panels[pi] {
                let ec = (xb[row] + u_val).clamp(-30.0, 30.0);
                s += y[row] * ec - ec.exp() - ln_gamma(y[row] + 1.0);
            }
            s
        },
    );
    let oim_v = safe_invert_sym(&nh)?;
    let vcov = if let Some(cids) = cluster_ids {
        let mut pscores = Vec::with_capacity(panels.len());
        for pi in 0..panels.len() {
            let ad_one = [ads[pi]];
            pscores.push(fd_grad(
                &|th| {
                    let su = (0.5 * th[p_x].clamp(-20.0, 10.0)).exp();
                    eval_panels_1d_ll(1, &rule, method, &ad_one, |_, u| {
                        let u_val = su * u;
                        panels[pi]
                            .iter()
                            .map(|&row| {
                                let eta: f64 = off[row]
                                    + (0..p_x).map(|j| x_mat[row][j] * th[j]).sum::<f64>();
                                let ec = (eta + u_val).clamp(-30.0, 30.0);
                                y[row] * ec - ec.exp() - ln_gamma(y[row] + 1.0)
                            })
                            .sum()
                    })
                },
                &theta,
            ));
        }
        cluster_sandwich(&oim_v, &pscores, cids, n_clust)
    } else {
        oim_v
    };
    let ses: Vec<f64> = (0..theta.len()).map(|i| vcov[i][i].max(0.0).sqrt()).collect();
    let p_slope = if has_cons { p_x.saturating_sub(1) } else { p_x };
    let slope_idx: Vec<usize> = (0..p_slope).collect();
    let (chi2, df_m) = wald_chi2_subset(&theta, &vcov, &slope_idx);
    let p_val = chi2_sf(chi2, df_m as f64);
    let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
    let p_c = if chi2_c > 0.0 { 0.5 * chi2_sf(chi2_c, 1.0) } else { 1.0 };
    let lnsig2u = theta[p_x];
    Ok(XtpoissonNormalResult {
        theta,
        vcov,
        ses,
        lnsig2u,
        sigma_u: (0.5 * lnsig2u).exp(),
        ll,
        ll_c,
        chi2,
        df_m,
        p_val,
        chi2_c,
        p_c,
        converged: conv,
    })
}

// ---------------------------------------------------------------------------
// 3. Unified Gaussian RE censored / interval regression (`xttobit`, `xtintreg`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy)]
pub enum ObsCens {
    Uncensored(f64),
    Left(f64),
    Right(f64),
    Interval(f64, f64),
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtIntregResult {
    pub theta_full: Vec<f64>,     // [beta..., sigma_u, sigma_e]
    pub vcov_full: Vec<Vec<f64>>,
    pub ses_full: Vec<f64>,
    pub raw_theta: Vec<f64>,      // [beta..., ln_su, ln_se]
    pub sigma_u: f64,
    pub sigma_u_se: f64,
    pub sigma_e: f64,
    pub sigma_e_se: f64,
    pub rho: f64,
    pub rho_se: f64,
    pub ll: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub n_unc: usize,
    pub n_lc: usize,
    pub n_rc: usize,
    pub n_int: usize,
    pub converged: bool,
}

fn obs_cens_ll_d1(cens: ObsCens, delta: f64, sigma_e: f64) -> (f64, f64, f64) {
    let lse = sigma_e.ln();
    match cens {
        ObsCens::Uncensored(y) => {
            let z = (y - delta) / sigma_e;
            (normal_log_pdf(z) - lse, z / sigma_e, z * z - 1.0)
        }
        ObsCens::Left(u) => {
            let z = (u - delta) / sigma_e;
            let (lc, mills) = normal_log_cdf_and_mills(z);
            (lc, -mills / sigma_e, -mills * z)
        }
        ObsCens::Right(l) => {
            let z = -(l - delta) / sigma_e;
            let (lc, mills) = normal_log_cdf_and_mills(z);
            (lc, mills / sigma_e, -mills * z)
        }
        ObsCens::Interval(l, u) => {
            let za = (l - delta) / sigma_e;
            let zb = (u - delta) / sigma_e;
            let ld = normal_log_diff_cdf(za, zb);
            let ra = (normal_log_pdf(za) - ld).exp();
            let rb = (normal_log_pdf(zb) - ld).exp();
            (ld, -(rb - ra) / sigma_e, -(rb * zb - ra * za))
        }
    }
}

fn obs_cens_ll(cens: ObsCens, delta: f64, sigma_e: f64) -> f64 {
    obs_cens_ll_d1(cens, delta, sigma_e).0
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xt_re_intreg(
    panels: &[Vec<usize>],
    cens: &[ObsCens],
    x_mat: &[Vec<f64>],
    off: &[f64],
    has_cons: bool,
    method: IntMethod,
    n_quad: usize,
    init_theta: Option<&[f64]>,
) -> Result<XtIntregResult, String> {
    let p_x = x_mat[0].len();
    let mut n_unc = 0usize;
    let mut n_lc = 0usize;
    let mut n_rc = 0usize;
    let mut n_int = 0usize;
    let mut y_mid = Vec::with_capacity(cens.len());
    for &c in cens {
        match c {
            ObsCens::Uncensored(y) => { n_unc += 1; y_mid.push(y); }
            ObsCens::Left(u) => { n_lc += 1; y_mid.push(u); }
            ObsCens::Right(l) => { n_rc += 1; y_mid.push(l); }
            ObsCens::Interval(l, u) => { n_int += 1; y_mid.push(0.5 * (l + u)); }
        }
    }
    let y_adj: Vec<f64> = y_mid.iter().zip(off.iter()).map(|(y, o)| y - o).collect();
    let (b_ols, s_ols) = ols_init(x_mat, &y_adj);

    // Pooled comparison model (tobit / intreg)
    let mut init_pool = b_ols;
    init_pool.push(s_ols.ln());
    let (pool_th, ll_c, _) = maximize_bfgs_newton(
        &|th| {
            let se = th[p_x].clamp(-12.0, 12.0).exp();
            let mut tot = 0.0;
            for row in 0..cens.len() {
                let mut d = off[row];
                for j in 0..p_x {
                    d += x_mat[row][j] * th[j];
                }
                tot += obs_cens_ll(cens[row], d, se);
            }
            tot
        },
        &init_pool,
        80,
    );

    // RE model parameterized by [beta..., ln(sigma_u), ln(sigma_e)]
    let rule = gh_rule(n_quad);
    let mut scales_i = col_rms_scales(x_mat);
    scales_i.push(1.0);
    scales_i.push(1.0);
    let mut init = if let Some(ov) = init_theta.filter(|s| s.len() == p_x + 2 && s.iter().all(|v| v.is_finite())) {
        ov.to_vec()
    } else {
        let mut v = pool_th[..p_x].to_vec();
        let s_pool = pool_th[p_x].exp();
        v.push((0.6 * s_pool).max(0.05).ln());
        v.push((0.8 * s_pool).max(0.05).ln());
        v
    };
    let _ = &mut init;

    let n_obs = cens.len();
    let is_adapt = matches!(method, IntMethod::Mvaghermite | IntMethod::Aghermite);
    let adapt_scale = method == IntMethod::Mvaghermite;
    let mut adapts = vec![Adapt1D { mu: 0.0, tau: 1.0 }; panels.len()];
    let q = rule.z.len();
    let eval_intreg_ll_grad = |th: &[f64], ads: &[Adapt1D]| -> (f64, Vec<f64>) {
        let su = th[p_x].clamp(-12.0, 12.0).exp();
        let se = th[p_x + 1].clamp(-12.0, 12.0).exp();
        let mut xb = vec![0.0_f64; n_obs];
        for row in 0..n_obs {
            let mut d = off[row];
            for j in 0..p_x {
                d += x_mat[row][j] * th[j];
            }
            xb[row] = d;
        }
        let mut lt = vec![0.0_f64; q];
        let mut g_q = vec![vec![0.0_f64; p_x + 2]; q];
        let mut total_ll = 0.0_f64;
        let mut total_g = vec![0.0_f64; p_x + 2];
        for (pi, rows) in panels.iter().enumerate() {
            let ad = ads[pi];
            let ltau = ad.tau.ln();
            for m in 0..q {
                let am = rule.z[m];
                let u = if is_adapt { ad.mu + ad.tau * am } else { am };
                let u_val = su * u;
                let mut pll = 0.0_f64;
                let gm = &mut g_q[m];
                gm.fill(0.0);
                for &row in rows {
                    let (oll, d_delta, d_lnse) = obs_cens_ll_d1(cens[row], xb[row] + u_val, se);
                    pll += oll;
                    let xr = &x_mat[row];
                    for j in 0..p_x {
                        gm[j] += d_delta * xr[j];
                    }
                    gm[p_x] += d_delta * u_val;
                    gm[p_x + 1] += d_lnse;
                }
                lt[m] = if is_adapt {
                    ltau + rule.log_w[m] + 0.5 * am * am - 0.5 * u * u + pll
                } else {
                    rule.log_w[m] + pll
                };
            }
            let li = log_sum_exp(&lt);
            total_ll += li;
            for m in 0..q {
                let wm = (lt[m] - li).exp();
                let gm = &g_q[m];
                for j in 0..(p_x + 2) {
                    total_g[j] += wm * gm[j];
                }
            }
        }
        (total_ll, total_g)
    };
    let panel_ll_intreg = |xb: &[f64], th: &[f64], pi: usize, u: f64| -> f64 {
        let su = th[p_x].clamp(-12.0, 12.0).exp();
        let se = th[p_x + 1].clamp(-12.0, 12.0).exp();
        let u_val = su * u;
        let mut s = 0.0;
        for &row in &panels[pi] {
            s += obs_cens_ll(cens[row], xb[row] + u_val, se);
        }
        s
    };
    let make_xb = |th: &[f64]| -> Vec<f64> {
        (0..n_obs)
            .map(|row| {
                let mut d = off[row];
                for j in 0..p_x {
                    d += x_mat[row][j] * th[j];
                }
                d
            })
            .collect()
    };

    let mut raw_theta = init;
    if is_adapt {
        let xb = make_xb(&raw_theta);
        adapt_panels_1d(adapt_scale, panels.len(), &rule, &mut adapts, 25, |pi, u| {
            panel_ll_intreg(&xb, &raw_theta, pi, u)
        });
    }
    let mut ll = eval_intreg_ll_grad(&raw_theta, &adapts).0;
    let mut fixed = !is_adapt;
    let mut conv = false;
    for outer in 0..8 {
        let ads_snap = adapts.clone();
        let polish = if fixed { 2 } else { 0 };
        let (cand, cll, c_ok) = maximize_bfgs_grad(
            &|th| eval_intreg_ll_grad(th, &ads_snap).0,
            &|th| eval_intreg_ll_grad(th, &ads_snap).1,
            &raw_theta,
            &scales_i,
            if outer == 0 { 80 } else { 40 },
            polish,
        );
        let rel_dl = (cll - ll).abs() / (ll.abs() + 1.0);
        raw_theta = cand;
        ll = cll;
        if fixed {
            conv = c_ok || rel_dl < 1e-10;
            break;
        }
        let xb = make_xb(&raw_theta);
        adapt_panels_1d(adapt_scale, panels.len(), &rule, &mut adapts, 25, |pi, u| {
            panel_ll_intreg(&xb, &raw_theta, pi, u)
        });
        let new_ll = eval_intreg_ll_grad(&raw_theta, &adapts).0;
        let adl = (new_ll - ll).abs() / (ll.abs() + 1.0);
        ll = new_ll;
        if rel_dl < 1e-7 && adl < 1e-7 {
            fixed = true;
        }
    }
    if !fixed {
        let xb = make_xb(&raw_theta);
        adapt_panels_1d(adapt_scale, panels.len(), &rule, &mut adapts, 30, |pi, u| {
            panel_ll_intreg(&xb, &raw_theta, pi, u)
        });
        let ads_snap = adapts.clone();
        let (cand, cll, c_ok) = maximize_bfgs_grad(
            &|th| eval_intreg_ll_grad(th, &ads_snap).0,
            &|th| eval_intreg_ll_grad(th, &ads_snap).1,
            &raw_theta,
            &scales_i,
            40,
            2,
        );
        raw_theta = cand;
        ll = cll;
        conv = c_ok;
        if is_adapt {
            let xb2 = make_xb(&raw_theta);
            adapt_panels_1d(adapt_scale, panels.len(), &rule, &mut adapts, 25, |pi, u| {
                panel_ll_intreg(&xb2, &raw_theta, pi, u)
            });
            ll = eval_intreg_ll_grad(&raw_theta, &adapts).0;
        }
    }
    let ads_snap = adapts.clone();
    let nh = hess_from_grad(
        &|th| eval_intreg_ll_grad(th, &ads_snap).1,
        &raw_theta,
        &scales_i,
    );
    let raw_v = safe_invert_sym(&nh)?;
    let map_nat = |th: &[f64]| -> Vec<f64> {
        let mut out = th[..p_x].to_vec();
        out.push(th[p_x].exp());
        out.push(th[p_x + 1].exp());
        out
    };
    let theta_full = map_nat(&raw_theta);
    let vcov_full = delta_vcov(&raw_v, &raw_theta, map_nat);
    let ses_full: Vec<f64> = (0..theta_full.len()).map(|i| vcov_full[i][i].max(0.0).sqrt()).collect();

    let sigma_u = theta_full[p_x];
    let sigma_u_se = ses_full[p_x];
    let sigma_e = theta_full[p_x + 1];
    let sigma_e_se = ses_full[p_x + 1];
    let denom = sigma_u * sigma_u + sigma_e * sigma_e;
    let rho = (sigma_u * sigma_u) / denom;
    let lsu = raw_theta[p_x];
    let lse = raw_theta[p_x + 1];
    // d(rho)/d(lsu) = 2*rho*(1-rho), d(rho)/d(lse) = -2*rho*(1-rho)
    let dr = 2.0 * rho * (1.0 - rho);
    let v_rho = dr * dr * (raw_v[p_x][p_x] + raw_v[p_x + 1][p_x + 1] - 2.0 * raw_v[p_x][p_x + 1]);
    let _ = (lsu, lse);
    let rho_se = v_rho.max(0.0).sqrt();

    let p_slope = if has_cons { p_x.saturating_sub(1) } else { p_x };
    let slope_idx: Vec<usize> = (0..p_slope).collect();
    let (chi2, df_m) = wald_chi2_subset(&theta_full, &vcov_full, &slope_idx);
    let p_val = chi2_sf(chi2, df_m as f64);
    let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
    let p_c = if chi2_c > 0.0 { 0.5 * chi2_sf(chi2_c, 1.0) } else { 1.0 };

    Ok(XtIntregResult {
        theta_full,
        vcov_full,
        ses_full,
        raw_theta,
        sigma_u,
        sigma_u_se,
        sigma_e,
        sigma_e_se,
        rho,
        rho_se,
        ll,
        ll_c,
        chi2,
        df_m,
        p_val,
        chi2_c,
        p_c,
        n_unc,
        n_lc,
        n_rc,
        n_int,
        converged: conv,
    })
}

// ---------------------------------------------------------------------------
// 4. Random-effects parametric survival models (`xtstreg`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum SurvDist {
    Exponential,
    Weibull,
    Lognormal,
    Loglogistic,
}

impl SurvDist {
    pub fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "exponential" | "exp" | "e" => Ok(Self::Exponential),
            "weibull" | "weib" | "wei" | "w" => Ok(Self::Weibull),
            "lognormal" | "lnorm" | "ln" => Ok(Self::Lognormal),
            "loglogistic" | "llogistic" | "llog" => Ok(Self::Loglogistic),
            other => Err(crate::errors::rc_err(198, format!("invalid distribution({other})"))),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Exponential => "exponential",
            Self::Weibull => "weibull",
            Self::Lognormal => "lognormal",
            Self::Loglogistic => "loglogistic",
        }
    }

    pub fn display_name(self) -> &'static str {
        match self {
            Self::Exponential => "Exponential",
            Self::Weibull => "Weibull",
            Self::Lognormal => "Lognormal",
            Self::Loglogistic => "Loglogistic",
        }
    }
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtstregResult {
    pub theta_full: Vec<f64>,     // [beta..., (aux: ln_p/lnsigma/lngamma), sigma2_u]
    pub vcov_full: Vec<Vec<f64>>,
    pub ses_full: Vec<f64>,
    pub raw_theta: Vec<f64>,
    pub aux_name: Option<String>,
    pub aux_val: Option<f64>,
    pub sigma2_u: f64,
    pub sigma2_u_se: f64,
    pub sigma_u: f64,
    pub ll: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub converged: bool,
}

fn surv_obs_ll(dist: SurvDist, aft: bool, t0: f64, t: f64, d: f64, eta: f64, aux: f64) -> f64 {
    let mut ll = surv_obs_ll_core(dist, aft, t, d, eta, aux);
    if t0 > 0.0 {
        ll -= surv_log_s(dist, aft, t0, eta, aux);
    }
    ll
}

/// Log survival function `ln S(t)` for each supported distribution.
fn surv_log_s(dist: SurvDist, aft: bool, t: f64, eta: f64, aux: f64) -> f64 {
    surv_obs_ll_core(dist, aft, t, 0.0, eta, aux)
}

fn surv_obs_ll_core(dist: SurvDist, aft: bool, t: f64, d: f64, eta: f64, aux: f64) -> f64 {
    let lt = t.max(1e-30).ln();
    match (dist, aft) {
        (SurvDist::Exponential, false) => {
            let e = eta.clamp(-30.0, 30.0);
            d * e - e.exp() * t
        }
        (SurvDist::Exponential, true) => {
            let e = (-eta).clamp(-30.0, 30.0);
            d * e - e.exp() * t
        }
        (SurvDist::Weibull, false) => {
            let lp = aux.clamp(-5.0, 5.0);
            let p = lp.exp();
            let e = eta.clamp(-30.0, 30.0);
            let h_cum = (e + p * lt).clamp(-50.0, 50.0).exp();
            d * (lp + (p - 1.0) * lt + e) - h_cum
        }
        (SurvDist::Weibull, true) => {
            let lp = aux.clamp(-5.0, 5.0);
            let p = lp.exp();
            let e = (-p * eta).clamp(-30.0, 30.0);
            let h_cum = (e + p * lt).clamp(-50.0, 50.0).exp();
            d * (lp + (p - 1.0) * lt + e) - h_cum
        }
        (SurvDist::Lognormal, _) => {
            let sig = aux.clamp(-6.0, 6.0).exp();
            let z = (lt - eta) / sig;
            if d > 0.5 {
                normal_log_pdf(z) - aux - lt
            } else {
                normal_log_cdf_and_mills(-z).0
            }
        }
        (SurvDist::Loglogistic, _) => {
            let gam = aux.clamp(-6.0, 6.0).exp();
            let z = (lt - eta) / gam;
            let l1p = if z >= 0.0 { z + (-z).exp().ln_1p() } else { z.exp().ln_1p() };
            if d > 0.5 {
                z - aux - lt - 2.0 * l1p
            } else {
                -l1p
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtstreg(
    panels: &[Vec<usize>],
    t0_vec: &[f64],
    t_vec: &[f64],
    d_vec: &[f64],
    x_mat: &[Vec<f64>],
    off: &[f64],
    has_cons: bool,
    dist: SurvDist,
    aft: bool,
    method: IntMethod,
    n_quad: usize,
    cluster_ids: Option<&[usize]>,
    n_clust: usize,
) -> Result<XtstregResult, String> {
    let p_x = x_mat[0].len();
    let has_aux = dist != SurvDist::Exponential;
    let aux_name = match dist {
        SurvDist::Exponential => None,
        SurvDist::Weibull => Some("/ln_p".to_string()),
        SurvDist::Lognormal => Some("/ln_sig".to_string()),
        SurvDist::Loglogistic => Some("/ln_gam".to_string()),
    };

    // Pooled comparison model
    let total_d: f64 = d_vec.iter().sum();
    let total_t: f64 = t_vec.iter().sum();
    let mut init_pool = vec![0.0_f64; p_x + usize::from(has_aux)];
    if has_cons {
        let rate = (total_d.max(1.0) / total_t.max(1.0)).ln();
        init_pool[p_x - 1] = if aft { -rate } else { rate };
    }
    let (pool_th, ll_c, _) = maximize_bfgs_newton(
        &|th| {
            let aux = if has_aux { th[p_x] } else { 0.0 };
            let mut tot = 0.0;
            for row in 0..t_vec.len() {
                let mut eta = off[row];
                for j in 0..p_x {
                    eta += x_mat[row][j] * th[j];
                }
                tot += surv_obs_ll(dist, aft, t0_vec[row], t_vec[row], d_vec[row], eta, aux);
            }
            tot
        },
        &init_pool,
        100,
    );

    // RE model: [beta..., (aux), ln(sigma2_u)]
    let ls2_idx = p_x + usize::from(has_aux);
    let mut init = pool_th;
    init.push(-0.5); // sigma2_u ~ 0.61
    let rule = gh_rule(n_quad);
    let mut scales_s = col_rms_scales(x_mat);
    if has_aux {
        scales_s.push(1.0);
    }
    scales_s.push(1.0);
    let (raw_theta, nh, ll, adapts, conv) = optimize_1d_re(
        panels.len(),
        &init,
        &scales_s,
        &rule,
        method,
        |th| -> Vec<f64> {
            (0..t_vec.len())
                .map(|row| {
                    let mut eta = off[row];
                    for j in 0..p_x { eta += x_mat[row][j] * th[j]; }
                    eta
                })
                .collect()
        },
        |xb, th, pi, u| {
            let aux = if has_aux { th[p_x] } else { 0.0 };
            let su = (0.5 * th[ls2_idx].clamp(-12.0, 10.0)).exp();
            let u_val = su * u;
            let mut s = 0.0;
            for &row in &panels[pi] {
                s += surv_obs_ll(dist, aft, t0_vec[row], t_vec[row], d_vec[row], xb[row] + u_val, aux);
            }
            s
        },
    );
    let oim_raw_v = safe_invert_sym(&nh)?;
    let raw_v = if let Some(cids) = cluster_ids {
        if n_clust < 2 {
            return Err(crate::errors::rc_err(
                498,
                "insufficient clusters to compute robust variance",
            ));
        }
        let mut pscores = Vec::with_capacity(panels.len());
        for pi in 0..panels.len() {
            let ad_one = [adapts[pi]];
            pscores.push(fd_grad(
                &|th| {
                    let aux = if has_aux { th[p_x] } else { 0.0 };
                    let su = (0.5 * th[ls2_idx].clamp(-12.0, 10.0)).exp();
                    eval_panels_1d_ll(1, &rule, method, &ad_one, |_, u| {
                        let u_val = su * u;
                        panels[pi]
                            .iter()
                            .map(|&row| {
                                let eta: f64 = off[row]
                                    + (0..p_x).map(|j| x_mat[row][j] * th[j]).sum::<f64>();
                                surv_obs_ll(dist, aft, t0_vec[row], t_vec[row], d_vec[row], eta + u_val, aux)
                            })
                            .sum()
                    })
                },
                &raw_theta,
            ));
        }
        cluster_sandwich(&oim_raw_v, &pscores, cids, n_clust)
    } else {
        oim_raw_v
    };
    let map_nat = |th: &[f64]| -> Vec<f64> {
        let mut out = th[..ls2_idx].to_vec();
        out.push(th[ls2_idx].exp());
        out
    };
    let theta_full = map_nat(&raw_theta);
    let vcov_full = delta_vcov(&raw_v, &raw_theta, map_nat);
    let ses_full: Vec<f64> = (0..theta_full.len()).map(|i| vcov_full[i][i].max(0.0).sqrt()).collect();

    let p_slope = if has_cons { p_x.saturating_sub(1) } else { p_x };
    let slope_idx: Vec<usize> = (0..p_slope).collect();
    let (chi2, df_m) = wald_chi2_subset(&theta_full, &vcov_full, &slope_idx);
    let p_val = chi2_sf(chi2, df_m as f64);
    let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
    let p_c = if chi2_c > 0.0 { 0.5 * chi2_sf(chi2_c, 1.0) } else { 1.0 };
    let sigma2_u = theta_full[ls2_idx];
    let sigma2_u_se = ses_full[ls2_idx];
    let aux_val = if has_aux { Some(theta_full[p_x]) } else { None };
    Ok(XtstregResult {
        theta_full,
        vcov_full,
        ses_full,
        raw_theta,
        aux_name,
        aux_val,
        sigma2_u,
        sigma2_u_se,
        sigma_u: sigma2_u.max(0.0).sqrt(),
        ll,
        ll_c,
        chi2,
        df_m,
        p_val,
        chi2_c,
        p_c,
        converged: conv,
    })
}

// ---------------------------------------------------------------------------
// 5. Random-effects Heckman sample selection (`xtheckman`)
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtheckmanResult {
    pub theta_full: Vec<f64>,     // [beta..., alpha..., var_e, corr_e, var_u1, var_u2, (corr_u)]
    pub vcov_full: Vec<Vec<f64>>,
    pub ses_full: Vec<f64>,
    pub raw_theta: Vec<f64>,
    pub obs_scores: Vec<Vec<f64>>, // [n_obs][p_w + p_s]
    pub var_e: f64,
    pub corr_e: f64,
    pub var_u1: f64,
    pub var_u2: f64,
    pub corr_u: f64,
    pub ll: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub converged: bool,
}

#[allow(clippy::too_many_arguments)]
fn heckman_obs_ll(
    y: Option<f64>,
    s: bool,
    xb: f64,
    zb: f64,
    nu1: f64,
    nu2: f64,
    sig1: f64,
    rho: f64,
) -> f64 {
    if s {
        let e1 = (y.unwrap_or(0.0) - xb - nu1) / sig1;
        let sr = (1.0 - rho * rho).max(1e-10).sqrt();
        let arg = (zb + nu2 + rho * e1) / sr;
        normal_log_pdf(e1) - sig1.ln() + normal_log_cdf_and_mills(arg).0
    } else {
        normal_log_cdf_and_mills(-(zb + nu2)).0
    }
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_xtheckman(
    panels: &[Vec<usize>],
    y: &[Option<f64>],
    sel: &[bool],
    x_mat: &[Vec<f64>],
    z_mat: &[Vec<f64>],
    has_cons_w: bool,
    has_cons_s: bool,
    norecorr: bool,
    method: IntMethod,
    n_quad: usize,
    cluster_ids: Option<&[usize]>,
    n_clust: usize,
) -> Result<XtheckmanResult, String> {
    let n_obs = y.len();
    let p_w = x_mat[0].len();
    let p_s = z_mat[0].len();
    let aux_off = p_w + p_s;
    let k_aux = if norecorr { 4 } else { 5 };
    let total_p = aux_off + k_aux;

    // 1. Initialize outcome via OLS on selected rows, selection via probit
    let mut xs_sel = Vec::new();
    let mut ys_sel = Vec::new();
    for i in 0..n_obs {
        if sel[i] {
            if let Some(yv) = y[i] {
                xs_sel.push(x_mat[i].clone());
                ys_sel.push(yv);
            }
        }
    }
    if ys_sel.is_empty() {
        return Err(crate::errors::rc_err(2000, "no observations"));
    }
    let (beta_init, sig_init) = ols_init(&xs_sel, &ys_sel);
    let mut alpha_init = vec![0.0_f64; p_s];
    let p_bar = (ys_sel.len() as f64 / n_obs.max(1) as f64).clamp(0.05, 0.95);
    if has_cons_s {
        alpha_init[p_s - 1] = crate::regression::normal_inv_cdf(p_bar);
    }
    let (alpha_probit, _, _) = maximize_bfgs_newton(
        &|a| {
            let mut ll = 0.0;
            for i in 0..n_obs {
                let mut zb = 0.0;
                for j in 0..p_s {
                    zb += z_mat[i][j] * a[j];
                }
                if sel[i] {
                    ll += normal_log_cdf_and_mills(zb).0;
                } else {
                    ll += normal_log_cdf_and_mills(-zb).0;
                }
            }
            ll
        },
        &alpha_init,
        50,
    );

    // 2. Build 2D GH rule
    let rule = gh_rule(n_quad);
    let (nodes, log_w, half_n2) = try_build_nd_gh_grid(&rule, 2)?;
    let m_tot = nodes.len();
    let is_adapt = matches!(method, IntMethod::Mvaghermite | IntMethod::Aghermite);
    let adapt_scale = method == IntMethod::Mvaghermite;

    // Raw theta: [beta..., alpha..., ln(var_e), atanh(rho), ln(var_u1), ln(var_u2), (atanh(rho_u))]
    let mut theta = Vec::with_capacity(total_p);
    theta.extend_from_slice(&beta_init);
    theta.extend_from_slice(&alpha_probit);
    let var_e_init = (0.7 * sig_init * sig_init).max(0.1);
    let var_u1_init = (0.3 * sig_init * sig_init).max(0.1);
    theta.push(var_e_init.ln());
    theta.push(0.2_f64.atanh());
    theta.push(var_u1_init.ln());
    theta.push(-0.8_f64);
    if !norecorr {
        theta.push(0.3_f64.atanh());
    }

    let unpack = |th: &[f64]| -> (f64, f64, f64, f64, f64, f64, f64, f64) {
        let var_e = th[aux_off].clamp(-12.0, 12.0).exp();
        let sig1 = var_e.sqrt();
        let rho = th[aux_off + 1].clamp(-4.0, 4.0).tanh();
        let var_u1 = th[aux_off + 2].clamp(-12.0, 12.0).exp();
        let var_u2 = th[aux_off + 3].clamp(-12.0, 12.0).exp();
        let rho_u = if norecorr { 0.0 } else { th[aux_off + 4].clamp(-4.0, 4.0).tanh() };
        let l11 = var_u1.sqrt();
        let su2 = var_u2.sqrt();
        let l21 = su2 * rho_u;
        let l22 = su2 * (1.0 - rho_u * rho_u).max(1e-10).sqrt();
        (sig1, rho, l11, l21, l22, var_e, var_u1, var_u2)
    };

    #[derive(Clone)]
    struct Ad2 {
        mu0: f64,
        mu1: f64,
        c00: f64,
        c10: f64,
        c11: f64,
    }
    let mut adapts = vec![Ad2 { mu0: 0.0, mu1: 0.0, c00: 1.0, c10: 0.0, c11: 1.0 }; panels.len()];

    let adapt_2d = |th: &[f64], ads: &mut [Ad2], max_it: usize| {
        let (sig1, rho, l11, l21, l22, _, _, _) = unpack(th);
        let xb_all: Vec<f64> = (0..n_obs)
            .map(|row| (0..p_w).map(|j| x_mat[row][j] * th[j]).sum())
            .collect();
        let zb_all: Vec<f64> = (0..n_obs)
            .map(|row| (0..p_s).map(|j| z_mat[row][j] * th[p_w + j]).sum())
            .collect();
        let mut lt = vec![0.0_f64; m_tot];
        let mut p0 = vec![0.0_f64; m_tot];
        let mut p1 = vec![0.0_f64; m_tot];
        for (pi, rows) in panels.iter().enumerate() {
            let ad = &mut ads[pi];
            for _ in 0..max_it {
                let ldet = (ad.c00 * ad.c11).max(1e-300).ln();
                for m in 0..m_tot {
                    let a0 = nodes[m][0];
                    let a1 = nodes[m][1];
                    let z0 = ad.mu0 + ad.c00 * a0;
                    let z1 = ad.mu1 + ad.c10 * a0 + ad.c11 * a1;
                    p0[m] = z0;
                    p1[m] = z1;
                    let nu1 = l11 * z0;
                    let nu2 = l21 * z0 + l22 * z1;
                    let mut acc = 0.0;
                    for &row in rows {
                        acc += heckman_obs_ll(y[row], sel[row], xb_all[row], zb_all[row], nu1, nu2, sig1, rho);
                    }
                    lt[m] = ldet + log_w[m] + half_n2[m] - 0.5 * (z0 * z0 + z1 * z1) + acc;
                }
                let li = log_sum_exp(&lt);
                if !li.is_finite() { break; }
                let (mut m0, mut m1) = (0.0, 0.0);
                for m in 0..m_tot {
                    let w = (lt[m] - li).exp();
                    m0 += w * p0[m];
                    m1 += w * p1[m];
                }
                let (mut v00, mut v10, mut v11) = (0.0, 0.0, 0.0);
                for m in 0..m_tot {
                    let w = (lt[m] - li).exp();
                    let d0 = p0[m] - m0;
                    let d1 = p1[m] - m1;
                    v00 += w * d0 * d0;
                    v10 += w * d1 * d0;
                    v11 += w * d1 * d1;
                }
                v00 = v00.clamp(1e-6, 25.0);
                v11 = v11.clamp(1e-6, 25.0);
                let (nc00, nc10, nc11) = if adapt_scale {
                    let nc00 = v00.sqrt();
                    let nc10 = v10 / nc00;
                    (nc00, nc10, (v11 - nc10 * nc10).max(1e-6).sqrt())
                } else {
                    (1.0, 0.0, 1.0)
                };
                let chg = (m0 - ad.mu0).abs() + (m1 - ad.mu1).abs()
                    + (nc00 - ad.c00).abs() + (nc10 - ad.c10).abs() + (nc11 - ad.c11).abs();
                ad.mu0 = m0; ad.mu1 = m1; ad.c00 = nc00; ad.c10 = nc10; ad.c11 = nc11;
                if chg < 1e-10 { break; }
            }
        }
    };

    let eval_ll = |th: &[f64], ads: &[Ad2]| -> f64 {
        let (sig1, rho, l11, l21, l22, _, _, _) = unpack(th);
        let xb_all: Vec<f64> = (0..n_obs)
            .map(|row| (0..p_w).map(|j| x_mat[row][j] * th[j]).sum())
            .collect();
        let zb_all: Vec<f64> = (0..n_obs)
            .map(|row| (0..p_s).map(|j| z_mat[row][j] * th[p_w + j]).sum())
            .collect();
        let mut lt = vec![0.0_f64; m_tot];
        let mut tot = 0.0;
        for (pi, rows) in panels.iter().enumerate() {
            let ad = &ads[pi];
            let ldet = if is_adapt { (ad.c00 * ad.c11).max(1e-300).ln() } else { 0.0 };
            for m in 0..m_tot {
                let a0 = nodes[m][0];
                let a1 = nodes[m][1];
                let (z0, z1) = if is_adapt {
                    (ad.mu0 + ad.c00 * a0, ad.mu1 + ad.c10 * a0 + ad.c11 * a1)
                } else {
                    (a0, a1)
                };
                let nu1 = l11 * z0;
                let nu2 = l21 * z0 + l22 * z1;
                let mut acc = 0.0;
                for &row in rows {
                    acc += heckman_obs_ll(y[row], sel[row], xb_all[row], zb_all[row], nu1, nu2, sig1, rho);
                }
                lt[m] = if is_adapt {
                    ldet + log_w[m] + half_n2[m] - 0.5 * (z0 * z0 + z1 * z1) + acc
                } else {
                    log_w[m] + acc
                };
            }
            tot += log_sum_exp(&lt);
        }
        tot
    };

    let eval_ll_grad = |th: &[f64], ads: &[Ad2]| -> (f64, Vec<f64>) {
        let (sig1, rho, l11, l21, l22, _, _, _) = unpack(th);
        let sr = (1.0 - rho * rho).max(1e-10).sqrt();
        let su2 = (0.5 * th[aux_off + 3].clamp(-12.0, 12.0)).exp();
        let rho_u = if norecorr { 0.0 } else { th[aux_off + 4].clamp(-4.0, 4.0).tanh() };
        let sr_u = (1.0 - rho_u * rho_u).max(1e-10).sqrt();
        let xb_all: Vec<f64> = (0..n_obs)
            .map(|row| (0..p_w).map(|j| x_mat[row][j] * th[j]).sum())
            .collect();
        let zb_all: Vec<f64> = (0..n_obs)
            .map(|row| (0..p_s).map(|j| z_mat[row][j] * th[p_w + j]).sum())
            .collect();
        let mut lt = vec![0.0_f64; m_tot];
        let mut g_m = vec![vec![0.0_f64; total_p]; m_tot];
        let mut tot_ll = 0.0_f64;
        let mut tot_g = vec![0.0_f64; total_p];
        for (pi, rows) in panels.iter().enumerate() {
            let ad = &ads[pi];
            let ldet = if is_adapt { (ad.c00 * ad.c11).max(1e-300).ln() } else { 0.0 };
            for m in 0..m_tot {
                let a0 = nodes[m][0];
                let a1 = nodes[m][1];
                let (z0, z1) = if is_adapt {
                    (ad.mu0 + ad.c00 * a0, ad.mu1 + ad.c10 * a0 + ad.c11 * a1)
                } else {
                    (a0, a1)
                };
                let nu1 = l11 * z0;
                let nu2 = l21 * z0 + l22 * z1;
                let mut acc = 0.0_f64;
                let mut sum_dnu1 = 0.0_f64;
                let mut sum_dnu2 = 0.0_f64;
                let gm = &mut g_m[m];
                gm.fill(0.0);
                for &row in rows {
                    let (oll, d_xb, d_zb, d_lve, d_arh) = if sel[row] {
                        let e1 = (y[row].unwrap_or(0.0) - xb_all[row] - nu1) / sig1;
                        let arg = (zb_all[row] + nu2 + rho * e1) / sr;
                        let (lc, mills) = normal_log_cdf_and_mills(arg);
                        let ll_o = normal_log_pdf(e1) - sig1.ln() + lc;
                        let d_e1 = -e1 + mills * (rho / sr);
                        (
                            ll_o,
                            -d_e1 / sig1,
                            mills / sr,
                            -0.5 * (1.0 + d_e1 * e1),
                            mills * (e1 * sr + rho * arg),
                        )
                    } else {
                        let (lc, mills) = normal_log_cdf_and_mills(-(zb_all[row] + nu2));
                        (lc, 0.0, -mills, 0.0, 0.0)
                    };
                    acc += oll;
                    let xr = &x_mat[row];
                    for j in 0..p_w {
                        gm[j] += d_xb * xr[j];
                    }
                    let zr = &z_mat[row];
                    for j in 0..p_s {
                        gm[p_w + j] += d_zb * zr[j];
                    }
                    gm[aux_off] += d_lve;
                    gm[aux_off + 1] += d_arh;
                    sum_dnu1 += d_xb;
                    sum_dnu2 += d_zb;
                }
                gm[aux_off + 2] = 0.5 * sum_dnu1 * nu1;
                gm[aux_off + 3] = 0.5 * sum_dnu2 * nu2;
                if !norecorr {
                    gm[aux_off + 4] = sum_dnu2 * su2 * (sr_u * sr_u * z0 - rho_u * sr_u * z1);
                }
                lt[m] = if is_adapt {
                    ldet + log_w[m] + half_n2[m] - 0.5 * (z0 * z0 + z1 * z1) + acc
                } else {
                    log_w[m] + acc
                };
            }
            let li = log_sum_exp(&lt);
            tot_ll += li;
            for m in 0..m_tot {
                let wm = (lt[m] - li).exp();
                let gm = &g_m[m];
                for j in 0..total_p {
                    tot_g[j] += wm * gm[j];
                }
            }
        }
        (tot_ll, tot_g)
    };

    let mut scales_h = col_rms_scales(x_mat);
    scales_h.extend(col_rms_scales(z_mat));
    scales_h.resize(scales_h.len() + k_aux, 1.0);
    if is_adapt {
        adapt_2d(&theta, &mut adapts, 20);
    }
    let mut ll = eval_ll(&theta, &adapts);
    let mut converged = false;
    for outer in 0..6 {
        let ads_snap = adapts.clone();
        let (cand, cll, conv) = maximize_bfgs_grad(
            &|th| eval_ll(th, &ads_snap),
            &|th| eval_ll_grad(th, &ads_snap).1,
            &theta,
            &scales_h,
            if outer == 0 { 60 } else { 30 },
            0,
        );
        let rel_dl = (cll - ll).abs() / (ll.abs() + 1.0);
        theta = cand;
        ll = cll;
        if !is_adapt {
            converged = conv;
            break;
        }
        adapt_2d(&theta, &mut adapts, 20);
        let new_ll = eval_ll(&theta, &adapts);
        let adl = (new_ll - ll).abs() / (ll.abs() + 1.0);
        ll = new_ll;
        if rel_dl < 1e-6 && adl < 1e-6 {
            converged = true;
            break;
        }
    }
    // Final scaled Newton polish once adaptation has converged
    {
        let ads_snap = adapts.clone();
        let (cand, cll, conv) = maximize_bfgs_grad(
            &|th| eval_ll(th, &ads_snap),
            &|th| eval_ll_grad(th, &ads_snap).1,
            &theta,
            &scales_h,
            25,
            2,
        );
        theta = cand;
        ll = cll;
        converged = converged || conv;
        if is_adapt {
            adapt_2d(&theta, &mut adapts, 20);
            ll = eval_ll(&theta, &adapts);
        }
    }
    let ads_snap = adapts.clone();
    let nh = hess_from_grad(
        &|th| eval_ll_grad(th, &ads_snap).1,
        &theta,
        &scales_h,
    );
    let oim_v = safe_invert_sym(&nh)?;
    let raw_v = if let Some(cids) = cluster_ids {
        let panel_ll = |th: &[f64], pi: usize| -> f64 {
            let (sig1, rho, l11, l21, l22, _, _, _) = unpack(th);
            let ad = &ads_snap[pi];
            let ldet = if is_adapt {
                (ad.c00 * ad.c11).max(1e-300).ln()
            } else {
                0.0
            };
            let mut lt = vec![0.0; m_tot];
            for m in 0..m_tot {
                let (a0, a1) = (nodes[m][0], nodes[m][1]);
                let (z0, z1) = if is_adapt {
                    (ad.mu0 + ad.c00 * a0, ad.mu1 + ad.c10 * a0 + ad.c11 * a1)
                } else {
                    (a0, a1)
                };
                let (nu1, nu2) = (l11 * z0, l21 * z0 + l22 * z1);
                let acc: f64 = panels[pi]
                    .iter()
                    .map(|&row| {
                        let xb: f64 = (0..p_w).map(|c| x_mat[row][c] * th[c]).sum();
                        let zb: f64 = (0..p_s).map(|c| z_mat[row][c] * th[p_w + c]).sum();
                        heckman_obs_ll(y[row], sel[row], xb, zb, nu1, nu2, sig1, rho)
                    })
                    .sum();
                lt[m] = if is_adapt {
                    ldet + log_w[m] + half_n2[m] - 0.5 * (z0 * z0 + z1 * z1) + acc
                } else {
                    log_w[m] + acc
                };
            }
            log_sum_exp(&lt)
        };
        let mut pscores = Vec::with_capacity(panels.len());
        for pi in 0..panels.len() {
            let mut g_pi = vec![0.0; total_p];
            let mut t_tmp = theta.clone();
            for j in 0..total_p {
                let o = t_tmp[j];
                let hj = 1e-6 * (1.0 + o.abs());
                t_tmp[j] = o + hj;
                let lp = panel_ll(&t_tmp, pi);
                t_tmp[j] = o - hj;
                let lm = panel_ll(&t_tmp, pi);
                t_tmp[j] = o;
                g_pi[j] = (lp - lm) / (2.0 * hj);
            }
            pscores.push(g_pi);
        }
        cluster_sandwich(&oim_v, &pscores, cids, n_clust)
    } else {
        oim_v
    };

    let map_nat = |th: &[f64]| -> Vec<f64> {
        let mut out = th[..aux_off].to_vec();
        out.push(th[aux_off].exp()); // var(e.wage)
        out.push(th[aux_off + 1].tanh()); // corr(e.working, e.wage)
        out.push(th[aux_off + 2].exp()); // var(wage[personid])
        out.push(th[aux_off + 3].exp()); // var(working[personid])
        if !norecorr {
            out.push(th[aux_off + 4].tanh()); // corr(working[personid], wage[personid])
        }
        out
    };
    let theta_full = map_nat(&theta);
    let vcov_full = delta_vcov(&raw_v, &theta, map_nat);
    let ses_full: Vec<f64> = (0..theta_full.len()).map(|i| vcov_full[i][i].max(0.0).sqrt()).collect();

    // Wald chi2 on outcome equation slopes only
    let p_slope = if has_cons_w { p_w.saturating_sub(1) } else { p_w };
    let slope_idx: Vec<usize> = (0..p_slope).collect();
    let (chi2, df_m) = wald_chi2_subset(&theta_full, &vcov_full, &slope_idx);
    let p_val = chi2_sf(chi2, df_m as f64);

    // Observation-level equation scores via posterior quadrature expectation of d_xb and d_zb
    let (sig1, rho, l11, l21, l22, var_e, var_u1, var_u2) = unpack(&theta);
    let sr = (1.0 - rho * rho).max(1e-10).sqrt();
    let corr_e = theta_full[aux_off + 1];
    let corr_u = if norecorr { 0.0 } else { theta_full[aux_off + 4] };
    let mut obs_scores = vec![vec![0.0_f64; 2]; n_obs];
    for (pi, rows) in panels.iter().enumerate() {
        let ad = &ads_snap[pi];
        let ldet = if is_adapt {
            (ad.c00 * ad.c11).max(1e-300).ln()
        } else {
            0.0
        };
        let n_r = rows.len();
        let xb_p: Vec<f64> = rows
            .iter()
            .map(|&row| (0..p_w).map(|j| x_mat[row][j] * theta[j]).sum())
            .collect();
        let zb_p: Vec<f64> = rows
            .iter()
            .map(|&row| (0..p_s).map(|j| z_mat[row][j] * theta[p_w + j]).sum())
            .collect();
        let mut lt = vec![0.0_f64; m_tot];
        let mut node_dxb = vec![vec![0.0_f64; n_r]; m_tot];
        let mut node_dzb = vec![vec![0.0_f64; n_r]; m_tot];
        for m in 0..m_tot {
            let (a0, a1) = (nodes[m][0], nodes[m][1]);
            let (z0, z1) = if is_adapt {
                (ad.mu0 + ad.c00 * a0, ad.mu1 + ad.c10 * a0 + ad.c11 * a1)
            } else {
                (a0, a1)
            };
            let (nu1, nu2) = (l11 * z0, l21 * z0 + l22 * z1);
            let mut acc = 0.0_f64;
            for (loc, &row) in rows.iter().enumerate() {
                let (oll, d_xb, d_zb) = if sel[row] {
                    let e1 = (y[row].unwrap_or(0.0) - xb_p[loc] - nu1) / sig1;
                    let arg = (zb_p[loc] + nu2 + rho * e1) / sr;
                    let (lc, mills) = normal_log_cdf_and_mills(arg);
                    let ll_o = normal_log_pdf(e1) - sig1.ln() + lc;
                    let d_e1 = -e1 + mills * (rho / sr);
                    (ll_o, -d_e1 / sig1, mills / sr)
                } else {
                    let (lc, mills) = normal_log_cdf_and_mills(-(zb_p[loc] + nu2));
                    (lc, 0.0, -mills)
                };
                acc += oll;
                node_dxb[m][loc] = d_xb;
                node_dzb[m][loc] = d_zb;
            }
            lt[m] = if is_adapt {
                ldet + log_w[m] + half_n2[m] - 0.5 * (z0 * z0 + z1 * z1) + acc
            } else {
                log_w[m] + acc
            };
        }
        let li = log_sum_exp(&lt);
        for m in 0..m_tot {
            let wm = (lt[m] - li).exp();
            for (loc, &row) in rows.iter().enumerate() {
                obs_scores[row][0] += wm * node_dxb[m][loc];
                obs_scores[row][1] += wm * node_dzb[m][loc];
            }
        }
    }

    Ok(XtheckmanResult {
        theta_full,
        vcov_full,
        ses_full,
        raw_theta: theta,
        obs_scores,
        var_e,
        corr_e,
        var_u1,
        var_u2,
        corr_u,
        ll,
        chi2,
        df_m,
        p_val,
        converged,
    })
}
