#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, dead_code)]

//! Time-series estimation engines for `arima`, `arimasoc`, `arch`,
//! `estat archlm`, and `finvalrisk` (`arima`, `ewma`, `arch`).

use crate::fin::{bfgs_minimize, dot, mat_mul, mat_transpose, mat_vec};
use crate::regression::ln_gamma;
use crate::regression::{chi2_sf, invert_matrix, normal_inv_cdf};

// ---------------------------------------------------------------------------
// ARMA / ARIMA exact Gaussian ML via state-space Kalman filter
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct ArimaFit {
    pub y: Vec<f64>,
    pub d: usize,
    pub ar_lags: Vec<usize>,
    pub ma_lags: Vec<usize>,
    pub has_const: bool,
    pub exog_names: Vec<String>,
    pub mu: f64,
    pub exog_betas: Vec<f64>,
    pub ar_coefs: Vec<f64>, // aligned with ar_lags
    pub ma_coefs: Vec<f64>, // aligned with ma_lags
    pub sigma: f64,
    pub ll: f64,
    pub n_obs: usize,
    pub k_params: usize,
    pub df_m: usize,
    pub wald_chi2: f64,
    pub wald_p: f64,
    /// Natural parameter names `(eq, col)` matching `b` and `v`.
    pub param_labels: Vec<(String, String)>,
    pub b: Vec<f64>,
    pub v: Vec<Vec<f64>>,
    /// One-step-ahead conditional mean predictions (same length as `y`).
    pub fitted_in_sample: Vec<f64>,
    /// One-step-ahead prediction error variance factor F_t (`sigma^2 * F_t` is innovation variance).
    pub f_in_sample: Vec<f64>,
    /// One-step-ahead prediction for T+1.
    pub forecast_1: f64,
    pub forecast_1_se: f64,
}

/// Convert unconstrained vector `u` into stationary/invertible AR/MA coefficients
/// using Monahan's (1984) PACF tanh transform + Levinson-Durbin recursion.
fn pacf_to_poly(u: &[f64]) -> Vec<f64> {
    let p = u.len();
    if p == 0 {
        return Vec::new();
    }
    let r: Vec<f64> = u.iter().map(|&v| 0.995 * v.tanh()).collect();
    let mut a = vec![0.0; p];
    let mut prev = vec![0.0; p];
    for k in 0..p {
        a[k] = r[k];
        for j in 0..k {
            a[j] = prev[j] - r[k] * prev[k - 1 - j];
        }
        prev[..=k].copy_from_slice(&a[..=k]);
    }
    a
}

/// Inverse of `pacf_to_poly` for initialization; returns None if outside stationary region.
fn poly_to_pacf(coefs: &[f64]) -> Option<Vec<f64>> {
    let p = coefs.len();
    if p == 0 {
        return Some(Vec::new());
    }
    let mut a = coefs.to_vec();
    let mut r = vec![0.0; p];
    for k in (0..p).rev() {
        let rk = a[k];
        if !rk.is_finite() || rk.abs() >= 0.99 {
            return None;
        }
        r[k] = rk;
        let denom = 1.0 - rk * rk;
        let prev = a[..k].to_vec();
        for j in 0..k {
            a[j] = (prev[j] + rk * prev[k - 1 - j]) / denom;
        }
    }
    Some(r.into_iter().map(|rk| (rk / 0.995).clamp(-0.999, 0.999).atanh()).collect())
}

/// Solve discrete Lyapunov equation `P = T * P * T' + Q` via Smith doubling.
fn solve_lyapunov_doubling(t_mat: &[Vec<f64>], q_mat: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let r = t_mat.len();
    let mut a = t_mat.to_vec();
    let mut g = q_mat.to_vec();
    for _ in 0..40 {
        let at = mat_transpose(&a);
        let aga = mat_mul(&mat_mul(&a, &g), &at);
        let mut max_diff = 0.0_f64;
        for i in 0..r {
            for j in 0..r {
                let d = aga[i][j].abs();
                if d > max_diff {
                    max_diff = d;
                }
                g[i][j] += aga[i][j];
            }
        }
        if max_diff < 1e-15 || !max_diff.is_finite() {
            break;
        }
        a = mat_mul(&a, &a);
    }
    // Symmetrize
    for i in 0..r {
        for j in i + 1..r {
            let avg = 0.5 * (g[i][j] + g[j][i]);
            g[i][j] = avg;
            g[j][i] = avg;
        }
    }
    g
}

fn is_poly_stationary(coefs: &[f64]) -> bool {
    if coefs.is_empty() {
        return true;
    }
    if coefs.iter().any(|c| !c.is_finite()) {
        return false;
    }
    // Companion matrix stability check via power norm / Schur-Cohn via poly_to_pacf.
    // Note: for AR(p): 1 - phi_1 z - ... - phi_p z^p = 0, use direct reflection.
    let mut a = coefs.to_vec();
    for k in (0..a.len()).rev() {
        let rk = a[k];
        if rk.abs() >= 0.9999 {
            return false;
        }
        let denom = 1.0 - rk * rk;
        let prev = a[..k].to_vec();
        for j in 0..k {
            a[j] = (prev[j] + rk * prev[k - 1 - j]) / denom;
        }
    }
    true
}

/// Evaluate exact Gaussian Kalman filter log-likelihood for `w_t = y_t - x_t' beta - mu`
/// with full dense AR coefficients `phi[0..p]` and MA coefficients `theta[0..q]`.
/// Returns `(ll_total, sigma, ll_obs, pred_w, f_vals, next_w, next_f)`.
#[allow(clippy::type_complexity)]
fn kalman_arma_eval(
    y: &[f64],
    exog: &[Vec<f64>],
    mu: f64,
    exog_betas: &[f64],
    phi: &[f64],
    theta: &[f64],
    sigma_override: Option<f64>,
) -> Option<(f64, f64, Vec<f64>, Vec<f64>, Vec<f64>, f64, f64)> {
    let n = y.len();
    let p = phi.len();
    let q = theta.len();
    let r = p.max(q + 1).max(1);

    let mut w = Vec::with_capacity(n);
    let mut means = Vec::with_capacity(n);
    let mut n_valid = 0usize;
    for t in 0..n {
        let mut mean_t = mu;
        let mut ok = y[t].is_finite() && mean_t.is_finite();
        for (j, &bj) in exog_betas.iter().enumerate() {
            let xtj = exog[t][j];
            if !xtj.is_finite() {
                ok = false;
                break;
            }
            mean_t += xtj * bj;
        }
        means.push(if ok || exog_betas.iter().enumerate().all(|(j, _)| exog[t][j].is_finite()) {
            mean_t
        } else {
            f64::NAN
        });
        if ok {
            w.push(y[t] - mean_t);
            n_valid += 1;
        } else {
            w.push(f64::NAN);
        }
    }
    if n_valid == 0 {
        return None;
    }

    // Special fast path for pure white noise (p == 0, q == 0)
    if p == 0 && q == 0 {
        let s2 = sigma_override
            .map(|s| s * s)
            .unwrap_or_else(|| {
                w.iter()
                    .filter(|v| v.is_finite())
                    .map(|&v| v * v)
                    .sum::<f64>()
                    / (n_valid as f64)
            });
        if s2 <= 0.0 || !s2.is_finite() {
            return None;
        }
        let c0 = -0.5 * ((2.0 * std::f64::consts::PI).ln() + s2.ln());
        let ll_obs: Vec<f64> = w
            .iter()
            .filter(|v| v.is_finite())
            .map(|&v| c0 - 0.5 * v * v / s2)
            .collect();
        let ll: f64 = ll_obs.iter().sum();
        let pred_y: Vec<f64> = means;
        let f_vals = vec![1.0; n];
        let next_mean = mu; // caller adds exog for out-of-sample
        return Some((ll, s2.sqrt(), ll_obs, pred_y, f_vals, next_mean, 1.0));
    }

    // Build transition matrix T (r x r) and selection vector R (r)
    let mut t_mat = vec![vec![0.0; r]; r];
    for i in 0..r {
        if i < p {
            t_mat[i][0] = phi[i];
        }
        if i + 1 < r {
            t_mat[i][i + 1] = 1.0;
        }
    }
    let mut r_vec = vec![0.0; r];
    r_vec[0] = 1.0;
    r_vec[1..=q].copy_from_slice(&theta[..q]);
    let mut rrt = vec![vec![0.0; r]; r];
    for i in 0..r {
        for j in 0..r {
            rrt[i][j] = r_vec[i] * r_vec[j];
        }
    }

    let mut state = vec![0.0; r];
    let mut p_cov = solve_lyapunov_doubling(&t_mat, &rrt);
    if p_cov.iter().flatten().any(|v| !v.is_finite()) || p_cov[0][0] <= 0.0 {
        return None;
    }

    let mut obs_vf: Vec<(f64, f64)> = Vec::with_capacity(n_valid);
    let mut f_arr = Vec::with_capacity(n);
    let mut pred_y = Vec::with_capacity(n);
    let t_tr = mat_transpose(&t_mat);

    for t in 0..n {
        let w_hat = state[0];
        let ft = p_cov[0][0];
        if ft <= 1e-14 || !ft.is_finite() {
            return None;
        }
        f_arr.push(ft);
        pred_y.push(if means[t].is_finite() {
            means[t] + w_hat
        } else {
            f64::NAN
        });

        if w[t].is_finite() {
            let vt = w[t] - w_hat;
            obs_vf.push((vt, ft));

            // Kalman gain K = T * P[:,0] / F_t
            let p_col0: Vec<f64> = (0..r).map(|i| p_cov[i][0]).collect();
            let tp0 = mat_vec(&t_mat, &p_col0);
            let k_gain: Vec<f64> = tp0.iter().map(|&val| val / ft).collect();

            // Updated predicted state: a_{t+1|t} = T * a_{t|t-1} + K * v_t
            let ta = mat_vec(&t_mat, &state);
            for i in 0..r {
                state[i] = ta[i] + k_gain[i] * vt;
            }

            // Updated covariance: P_{t+1|t} = T * (P - p_col0 * p_col0' / F_t) * T' + R*R'
            let mut p_upd = vec![vec![0.0; r]; r];
            for i in 0..r {
                for j in 0..r {
                    p_upd[i][j] = p_cov[i][j] - p_col0[i] * p_col0[j] / ft;
                }
            }
            let tp = mat_mul(&t_mat, &p_upd);
            let mut p_next = mat_mul(&tp, &t_tr);
            for i in 0..r {
                for j in 0..r {
                    p_next[i][j] += rrt[i][j];
                }
            }
            for i in 0..r {
                for j in i + 1..r {
                    let avg = 0.5 * (p_next[i][j] + p_next[j][i]);
                    p_next[i][j] = avg;
                    p_next[j][i] = avg;
                }
            }
            p_cov = p_next;
        } else {
            // Gap / missing observation: pure Kalman time prediction step
            state = mat_vec(&t_mat, &state);
            let tp = mat_mul(&t_mat, &p_cov);
            let mut p_next = mat_mul(&tp, &t_tr);
            for i in 0..r {
                for j in 0..r {
                    p_next[i][j] += rrt[i][j];
                }
            }
            for i in 0..r {
                for j in i + 1..r {
                    let avg = 0.5 * (p_next[i][j] + p_next[j][i]);
                    p_next[i][j] = avg;
                    p_next[j][i] = avg;
                }
            }
            p_cov = p_next;
        }
    }

    let nf = n_valid as f64;
    let s2 = sigma_override
        .map(|s| s * s)
        .unwrap_or_else(|| obs_vf.iter().map(|&(vt, ft)| vt * vt / ft).sum::<f64>() / nf);
    if s2 <= 0.0 || !s2.is_finite() {
        return None;
    }
    let ln2pi = (2.0 * std::f64::consts::PI).ln();
    let mut ll_obs = Vec::with_capacity(n_valid);
    let mut ll = 0.0;
    for &(vt, ft) in &obs_vf {
        let lt = -0.5 * (ln2pi + s2.ln() + ft.ln() + (vt * vt) / (s2 * ft));
        ll_obs.push(lt);
        ll += lt;
    }
    let next_mean = mu + state[0];
    let next_f = p_cov[0][0].max(1e-14);
    Some((ll, s2.sqrt(), ll_obs, pred_y, f_arr, next_mean, next_f))
}

fn expand_sparse_lags(lags: &[usize], coefs: &[f64]) -> Vec<f64> {
    let max_l = lags.iter().copied().max().unwrap_or(0);
    let mut out = vec![0.0; max_l];
    for (&l, &c) in lags.iter().zip(coefs.iter()) {
        if l >= 1 {
            out[l - 1] = c;
        }
    }
    out
}

fn numerical_grad<F: Fn(&[f64]) -> f64>(f: &F, x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut grad = vec![0.0; n];
    let mut xp = x.to_vec();
    let mut xm = x.to_vec();
    for i in 0..n {
        let h = 1e-6 * (1.0 + x[i].abs());
        xp[i] = x[i] + h;
        xm[i] = x[i] - h;
        let fp = f(&xp);
        let fm = f(&xm);
        grad[i] = if fp.is_finite() && fm.is_finite() {
            (fp - fm) / (2.0 * h)
        } else {
            0.0
        };
        xp[i] = x[i];
        xm[i] = x[i];
    }
    grad
}

/// Fit Gaussian ML ARMA(ar_lags, ma_lags) with optional exogenous variables and constant.
#[allow(clippy::too_many_arguments)]
pub fn fit_arima(
    depvar: &str,
    y: &[f64],
    exog_names: &[String],
    exog: &[Vec<f64>],
    d: usize,
    ar_lags: &[usize],
    ma_lags: &[usize],
    has_const: bool,
    max_iter: usize,
) -> Result<ArimaFit, String> {
    let n = y.len();
    let n_exog = exog_names.len();
    let valid_idx: Vec<usize> = (0..n)
        .filter(|&t| y[t].is_finite() && (0..n_exog).all(|j| exog[t][j].is_finite()))
        .collect();
    let n_valid = valid_idx.len();
    if n_valid < 3 {
        return Err("insufficient observations for arima".to_string());
    }
    let n_ar = ar_lags.len();
    let n_ma = ma_lags.len();
    let is_dense_ar = ar_lags.iter().enumerate().all(|(i, &l)| l == i + 1);
    let is_dense_ma = ma_lags.iter().enumerate().all(|(i, &l)| l == i + 1);

    // OLS initial values for mu / exog
    let (init_mu, init_exog) = if n_exog == 0 {
        let mu = if has_const {
            valid_idx.iter().map(|&t| y[t]).sum::<f64>() / (n_valid as f64)
        } else {
            0.0
        };
        (mu, Vec::new())
    } else {
        let mut x_ols = Vec::with_capacity(n_valid);
        let mut y_ols = Vec::with_capacity(n_valid);
        for &t in &valid_idx {
            let mut row = exog[t].clone();
            if has_const {
                row.push(1.0);
            }
            x_ols.push(row);
            y_ols.push(y[t]);
        }
        let (beta, _, _) = crate::regression::solve_ols_qr(x_ols, y_ols);
        let mu = if has_const { beta[n_exog] } else { 0.0 };
        (mu, beta[..n_exog].to_vec())
    };

    // Initial AR coefficients from OLS autoregression on finite residual pairs.
    let mut init_ar = vec![0.0; n_ar];
    if n_ar > 0 {
        let max_l = *ar_lags.iter().max().unwrap();
        let mut x_ar = Vec::new();
        let mut y_ar = Vec::new();
        for t in max_l..n {
            if !y[t].is_finite() || !(0..n_exog).all(|j| exog[t][j].is_finite()) {
                continue;
            }
            let mut cur_mean = init_mu;
            for j in 0..n_exog {
                cur_mean += exog[t][j] * init_exog[j];
            }
            let mut row = Vec::with_capacity(n_ar);
            let mut ok = true;
            for &lag in ar_lags {
                if !y[t - lag].is_finite() || !(0..n_exog).all(|j| exog[t - lag][j].is_finite()) {
                    ok = false;
                    break;
                }
                let mut lm = init_mu;
                for j in 0..n_exog {
                    lm += exog[t - lag][j] * init_exog[j];
                }
                row.push(y[t - lag] - lm);
            }
            if ok {
                x_ar.push(row);
                y_ar.push(y[t] - cur_mean);
            }
        }
        if y_ar.len() > n_ar + 2 {
            let (b_ar, _, _) = crate::regression::solve_ols_qr(x_ar, y_ar);
            if b_ar.iter().all(|v| v.is_finite()) {
                init_ar = b_ar;
            }
        }
    }
    if (is_dense_ar && poly_to_pacf(&init_ar).is_none())
        || (!is_dense_ar && !is_poly_stationary(&expand_sparse_lags(ar_lags, &init_ar)))
    {
        init_ar.fill(0.0);
    }

    let n_mean = n_exog + usize::from(has_const);
    let unpack = |par: &[f64]| -> Option<(f64, Vec<f64>, Vec<f64>, Vec<f64>)> {
        let mut idx = 0;
        let eb = if n_exog > 0 {
            let s = par[idx..idx + n_exog].to_vec();
            idx += n_exog;
            s
        } else {
            Vec::new()
        };
        let mu = if has_const {
            let m = par[idx];
            idx += 1;
            m
        } else {
            0.0
        };
        let ar_raw = &par[idx..idx + n_ar];
        idx += n_ar;
        let ma_raw = &par[idx..idx + n_ma];
        let ar = if is_dense_ar {
            pacf_to_poly(ar_raw)
        } else {
            let full = expand_sparse_lags(ar_lags, ar_raw);
            if !is_poly_stationary(&full) {
                return None;
            }
            ar_raw.to_vec()
        };
        let ma = if is_dense_ma {
            pacf_to_poly(ma_raw)
        } else {
            let neg: Vec<f64> = ma_raw.iter().map(|v| -v).collect();
            let full = expand_sparse_lags(ma_lags, &neg);
            if !is_poly_stationary(&full) {
                return None;
            }
            ma_raw.to_vec()
        };
        Some((mu, eb, ar, ma))
    };

    let nll = |par: &[f64]| -> f64 {
        let Some((mu, eb, ar, ma)) = unpack(par) else {
            return 1e12;
        };
        let phi = expand_sparse_lags(ar_lags, &ar);
        let theta = expand_sparse_lags(ma_lags, &ma);
        match kalman_arma_eval(y, exog, mu, &eb, &phi, &theta, None) {
            Some((ll, ..)) if ll.is_finite() => -ll,
            _ => 1e12,
        }
    };

    let mut p0 = Vec::with_capacity(n_mean + n_ar + n_ma);
    p0.extend_from_slice(&init_exog);
    if has_const {
        p0.push(init_mu);
    }
    if is_dense_ar {
        let u = poly_to_pacf(&init_ar).unwrap_or_else(|| vec![0.0; n_ar]);
        p0.extend_from_slice(&u);
    } else {
        p0.extend_from_slice(&init_ar);
    }
    p0.extend(std::iter::repeat_n(0.0, n_ma));

    let p_opt = if p0.is_empty() {
        p0
    } else {
        let (opt1, f1, _) = bfgs_minimize(&p0, nll, |x| numerical_grad(&nll, x), max_iter, 1e-8);
        if n_ma > 0 {
            // Try a second start with small nonzero MA coefficients to avoid flat regions
            let mut p_alt = p0.clone();
            for j in 0..n_ma {
                p_alt[n_mean + n_ar + j] = 0.2 * if j % 2 == 0 { 1.0 } else { -1.0 };
            }
            let (opt2, f2, _) = bfgs_minimize(&p_alt, nll, |x| numerical_grad(&nll, x), max_iter, 1e-8);
            if f2 < f1 { opt2 } else { opt1 }
        } else {
            opt1
        }
    };

    let (mu, exog_betas, ar_coefs, ma_coefs) =
        unpack(&p_opt).ok_or_else(|| "arima optimization failed to stay stationary/invertible".to_string())?;
    let phi = expand_sparse_lags(ar_lags, &ar_coefs);
    let theta = expand_sparse_lags(ma_lags, &ma_coefs);
    let (ll, sigma, _ll_obs, fitted_in_sample, f_in_sample, forecast_1, next_f) =
        kalman_arma_eval(y, exog, mu, &exog_betas, &phi, &theta, None)
            .ok_or_else(|| "arima Kalman filter failed".to_string())?;
    let forecast_1_se = sigma * next_f.sqrt();

    // Natural parameters: [exog..., _cons, ar..., ma..., /sigma]
    let mut param_labels = Vec::new();
    let mut b = Vec::new();
    for (j, name) in exog_names.iter().enumerate() {
        param_labels.push((depvar.to_string(), name.clone()));
        b.push(exog_betas[j]);
    }
    if has_const {
        param_labels.push((depvar.to_string(), "_cons".to_string()));
        b.push(mu);
    }
    for (j, &lag) in ar_lags.iter().enumerate() {
        param_labels.push(("ARMA".to_string(), format!("L{lag}.ar")));
        b.push(ar_coefs[j]);
    }
    for (j, &lag) in ma_lags.iter().enumerate() {
        param_labels.push(("ARMA".to_string(), format!("L{lag}.ma")));
        b.push(ma_coefs[j]);
    }
    param_labels.push(("/".to_string(), "sigma".to_string()));
    b.push(sigma);

    let k_params = b.len();
    let eval_obs_nat = |par: &[f64]| -> Option<Vec<f64>> {
        let mut idx = 0;
        let eb = par[idx..idx + n_exog].to_vec();
        idx += n_exog;
        let m = if has_const {
            let v = par[idx];
            idx += 1;
            v
        } else {
            0.0
        };
        let ar = par[idx..idx + n_ar].to_vec();
        idx += n_ar;
        let ma = par[idx..idx + n_ma].to_vec();
        idx += n_ma;
        let sig = par[idx];
        if sig <= 1e-12 {
            return None;
        }
        let ph = expand_sparse_lags(ar_lags, &ar);
        let th = expand_sparse_lags(ma_lags, &ma);
        kalman_arma_eval(y, exog, m, &eb, &ph, &th, Some(sig)).map(|r| r.2)
    };

    // OPG covariance: V = (sum_t g_t g_t')^{-1}
    let mut g_obs = vec![vec![0.0; k_params]; n_valid];
    let mut bp = b.clone();
    let mut bm = b.clone();
    for j in 0..k_params {
        let h = 1e-6 * (1.0 + b[j].abs());
        bp[j] = b[j] + h;
        bm[j] = b[j] - h;
        let lp = eval_obs_nat(&bp);
        let lm = eval_obs_nat(&bm);
        if let (Some(vp), Some(vm)) = (lp, lm) {
            if vp.len() == n_valid && vm.len() == n_valid {
                for t in 0..n_valid {
                    g_obs[t][j] = (vp[t] - vm[t]) / (2.0 * h);
                }
            }
        }
        bp[j] = b[j];
        bm[j] = b[j];
    }
    let mut info = vec![vec![0.0; k_params]; k_params];
    for row in &g_obs {
        for i in 0..k_params {
            for j in 0..k_params {
                info[i][j] += row[i] * row[j];
            }
        }
    }
    let v = invert_matrix(&info).unwrap_or_else(|_| vec![vec![0.0; k_params]; k_params]);

    // Joint Wald test of all exog + AR + MA coefficients (excluding _cons and /sigma)
    let mut test_idx = Vec::new();
    for j in 0..n_exog {
        test_idx.push(j);
    }
    for j in 0..(n_ar + n_ma) {
        test_idx.push(n_mean + j);
    }
    let df_m = test_idx.len();
    let (wald_chi2, wald_p) = if df_m > 0 {
        let sub_b: Vec<f64> = test_idx.iter().map(|&i| b[i]).collect();
        let sub_v: Vec<Vec<f64>> = test_idx
            .iter()
            .map(|&i| test_idx.iter().map(|&j| v[i][j]).collect())
            .collect();
        if let Ok(sv_inv) = invert_matrix(&sub_v) {
            let mv = mat_vec(&sv_inv, &sub_b);
            let chi2 = dot(&sub_b, &mv).max(0.0);
            (chi2, chi2_sf(chi2, df_m as f64))
        } else {
            (f64::NAN, f64::NAN)
        }
    } else {
        (f64::NAN, f64::NAN)
    };

    Ok(ArimaFit {
        y: y.to_vec(),
        d,
        ar_lags: ar_lags.to_vec(),
        ma_lags: ma_lags.to_vec(),
        has_const,
        exog_names: exog_names.to_vec(),
        mu,
        exog_betas,
        ar_coefs,
        ma_coefs,
        sigma,
        ll,
        n_obs: n_valid,
        k_params,
        df_m,
        wald_chi2,
        wald_p,
        param_labels,
        b,
        v,
        fitted_in_sample,
        f_in_sample,
        forecast_1,
        forecast_1_se,
    })
}

/// Predict one-step-ahead conditional mean from a fitted ARMA model on a new series `y_all`.
/// Handles in-sample and out-of-sample rows cleanly using the Kalman filter.
pub fn predict_arima_series(
    fit: &ArimaFit,
    y_all: &[f64],
    exog_all: &[Vec<f64>],
) -> (Vec<f64>, Vec<f64>) {
    let n = y_all.len();
    let p = fit.ar_lags.iter().copied().max().unwrap_or(0);
    let q = fit.ma_lags.iter().copied().max().unwrap_or(0);
    let r = p.max(q + 1).max(1);
    let phi = expand_sparse_lags(&fit.ar_lags, &fit.ar_coefs);
    let theta = expand_sparse_lags(&fit.ma_lags, &fit.ma_coefs);
    let mut t_mat = vec![vec![0.0; r]; r];
    for i in 0..r {
        if i < p {
            t_mat[i][0] = phi[i];
        }
        if i + 1 < r {
            t_mat[i][i + 1] = 1.0;
        }
    }
    let mut r_vec = vec![0.0; r];
    r_vec[0] = 1.0;
    r_vec[1..=q].copy_from_slice(&theta[..q]);
    let mut rrt = vec![vec![0.0; r]; r];
    for i in 0..r {
        for j in 0..r {
            rrt[i][j] = r_vec[i] * r_vec[j];
        }
    }
    let mut state = vec![0.0; r];
    let mut p_cov = solve_lyapunov_doubling(&t_mat, &rrt);
    let mut preds = Vec::with_capacity(n);
    let mut ses = Vec::with_capacity(n);
    let t_tr = mat_transpose(&t_mat);
    for t in 0..n {
        let mut mean_t = fit.mu;
        for (j, &bj) in fit.exog_betas.iter().enumerate() {
            match exog_all.get(t).and_then(|row| row.get(j)) {
                Some(&val) if val.is_finite() => mean_t += val * bj,
                _ => {
                    mean_t = f64::NAN;
                    break;
                }
            }
        }
        let w_hat = if p == 0 && q == 0 { 0.0 } else { state[0] };
        let ft = if p == 0 && q == 0 { 1.0 } else { p_cov[0][0].max(1e-14) };
        preds.push(mean_t + w_hat);
        ses.push(fit.sigma * ft.sqrt());
        if p == 0 && q == 0 {
            continue;
        }
        if y_all[t].is_finite() && mean_t.is_finite() {
            let wt = y_all[t] - mean_t;
            let vt = wt - w_hat;
            let p_col0: Vec<f64> = (0..r).map(|i| p_cov[i][0]).collect();
            let tp0 = mat_vec(&t_mat, &p_col0);
            let k_gain: Vec<f64> = tp0.iter().map(|&val| val / ft).collect();
            let ta = mat_vec(&t_mat, &state);
            for i in 0..r {
                state[i] = ta[i] + k_gain[i] * vt;
            }
            let mut p_upd = vec![vec![0.0; r]; r];
            for i in 0..r {
                for j in 0..r {
                    p_upd[i][j] = p_cov[i][j] - p_col0[i] * p_col0[j] / ft;
                }
            }
            let mut p_next = mat_mul(&mat_mul(&t_mat, &p_upd), &t_tr);
            for i in 0..r {
                for j in 0..r {
                    p_next[i][j] += rrt[i][j];
                }
            }
            p_cov = p_next;
        } else {
            state = mat_vec(&t_mat, &state);
            let mut p_next = mat_mul(&mat_mul(&t_mat, &p_cov), &t_tr);
            for i in 0..r {
                for j in 0..r {
                    p_next[i][j] += rrt[i][j];
                }
            }
            p_cov = p_next;
        }
    }
    (preds, ses)
}

#[derive(Debug, Clone)]
pub struct ArimaSocRow {
    pub p: usize,
    pub q: usize,
    pub ll: f64,
    pub df: usize,
    pub aic: f64,
    pub bic: f64,
    pub hqic: f64,
}

/// Difference a regular-grid time series `d` times (`d >= 0`).
pub fn diff_grid(vals: &[f64], d: usize) -> Vec<f64> {
    let mut cur = vals.to_vec();
    for _ in 0..d {
        let mut next = vec![f64::NAN; cur.len()];
        for t in 1..cur.len() {
            if cur[t].is_finite() && cur[t - 1].is_finite() {
                next[t] = cur[t] - cur[t - 1];
            }
        }
        cur = next;
    }
    cur
}

/// Integrate `d`-th differenced predictions back to the level scale of `y_level`.
/// Uses observed `y_level` when finite and previously predicted levels otherwise.
pub fn integrate_grid(diff_preds: &[f64], y_level: &[f64], d: usize) -> Vec<f64> {
    if d == 0 {
        return diff_preds.to_vec();
    }
    let n = diff_preds.len().min(y_level.len());
    let mut coeffs = Vec::with_capacity(d);
    let mut binom = 1.0_f64;
    for j in 1..=d {
        binom = binom * ((d - j + 1) as f64) / (j as f64);
        let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
        coeffs.push(sign * binom);
    }
    let mut out = vec![f64::NAN; n];
    for t in d..n {
        let dp = diff_preds[t];
        if !dp.is_finite() {
            continue;
        }
        let mut adj = 0.0_f64;
        let mut ok = true;
        for (idx, &c) in coeffs.iter().enumerate() {
            let j = idx + 1;
            let prev = if y_level[t - j].is_finite() {
                y_level[t - j]
            } else {
                out[t - j]
            };
            if !prev.is_finite() {
                ok = false;
                break;
            }
            adj += c * prev;
        }
        if ok {
            out[t] = dp - adj;
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub fn compute_arimasoc(
    depvar: &str,
    y: &[f64],
    exog_names: &[String],
    exog: &[Vec<f64>],
    d_order: usize,
    max_ar: usize,
    max_ma: usize,
    n_override: Option<usize>,
    has_const: bool,
    max_iter: usize,
) -> Result<Vec<ArimaSocRow>, String> {
    let mut rows = Vec::new();
    for p in 0..=max_ar {
        let ar_lags: Vec<usize> = (1..=p).collect();
        for q in 0..=max_ma {
            let ma_lags: Vec<usize> = (1..=q).collect();
            let fit = fit_arima(depvar, y, exog_names, exog, d_order, &ar_lags, &ma_lags, has_const, max_iter)?;
            let n_ic = n_override.unwrap_or(fit.n_obs) as f64;
            let ln_n = n_ic.ln();
            let ln_ln_n = ln_n.ln();
            let df = fit.k_params;
            let dff = df as f64;
            let aic = -2.0 * fit.ll + 2.0 * dff;
            let bic = -2.0 * fit.ll + ln_n * dff;
            let hqic = -2.0 * fit.ll + 2.0 * ln_ln_n * dff;
            rows.push(ArimaSocRow { p, q, ll: fit.ll, df, aic, bic, hqic });
        }
    }
    Ok(rows)
}

// ---------------------------------------------------------------------------
// ARCH / GARCH conditional ML (normal, Student-t, GED)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ArchDist {
    Normal,
    StudentT(Option<f64>),
    Ged(Option<f64>),
}

#[derive(Debug, Clone)]
pub struct ArchFit {
    pub mu: f64,
    pub exog_names: Vec<String>,
    pub exog_betas: Vec<f64>,
    pub has_const: bool,
    pub ar_lags: Vec<usize>,
    pub ma_lags: Vec<usize>,
    pub arch_lags: Vec<usize>,
    pub garch_lags: Vec<usize>,
    pub ar_coefs: Vec<f64>,
    pub ma_coefs: Vec<f64>,
    pub arch_coefs: Vec<f64>,
    pub garch_coefs: Vec<f64>,
    pub omega: f64,
    pub dist: ArchDist,
    pub shape_est: Option<f64>,
    pub ll: f64,
    pub n_obs: usize,
    pub df_m: usize,
    pub wald_chi2: f64,
    pub wald_p: f64,
    pub param_labels: Vec<(String, String)>,
    pub b: Vec<f64>,
    pub v: Vec<Vec<f64>>,
    pub yhat_in_sample: Vec<f64>,
    pub h_in_sample: Vec<f64>,
    pub yhat_next: f64,
    pub h_next: f64,
    pub s0: f64,
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn eval_arch(
    y: &[f64],
    exog: &[Vec<f64>],
    mu: f64,
    exog_betas: &[f64],
    ar_lags: &[usize],
    ar_coefs: &[f64],
    ma_lags: &[usize],
    ma_coefs: &[f64],
    arch_lags: &[usize],
    arch_coefs: &[f64],
    garch_lags: &[usize],
    garch_coefs: &[f64],
    omega: f64,
    dist: ArchDist,
    shape: Option<f64>,
    arch0_fixed: Option<f64>,
) -> Option<(f64, Vec<f64>, Vec<f64>, Vec<f64>, f64, f64, f64)> {
    let n = y.len();
    if omega <= 1e-12 || !omega.is_finite() {
        return None;
    }
    if arch_coefs.iter().any(|&a| a < 0.0 || !a.is_finite())
        || garch_coefs.iter().any(|&g| g < 0.0 || !g.is_finite())
    {
        return None;
    }
    let mut u = Vec::with_capacity(n);
    for t in 0..n {
        let mut m = mu;
        for (j, &bj) in exog_betas.iter().enumerate() {
            m += exog[t][j] * bj;
        }
        u.push(y[t] - m);
    }
    // ARMA innovations with arma0(zero): presample u_t = e_t = 0 for t < 0.
    let mut e = vec![0.0; n];
    let mut yhat = Vec::with_capacity(n);
    for t in 0..n {
        let mut ar_part = 0.0;
        for (&lag, &phi) in ar_lags.iter().zip(ar_coefs.iter()) {
            if t >= lag {
                ar_part += phi * u[t - lag];
            }
        }
        let mut ma_part = 0.0;
        for (&lag, &theta) in ma_lags.iter().zip(ma_coefs.iter()) {
            if t >= lag {
                ma_part += theta * e[t - lag];
            }
        }
        let mut m = mu;
        for (j, &bj) in exog_betas.iter().enumerate() {
            m += exog[t][j] * bj;
        }
        yhat.push(m + ar_part + ma_part);
        e[t] = u[t] - ar_part - ma_part;
        if !e[t].is_finite() || e[t].abs() > 1e12 {
            return None;
        }
    }
    // One-step-ahead conditional mean
    let mut yhat_next = mu;
    for (&lag, &phi) in ar_lags.iter().zip(ar_coefs.iter()) {
        if n >= lag {
            yhat_next += phi * u[n - lag];
        }
    }
    for (&lag, &theta) in ma_lags.iter().zip(ma_coefs.iter()) {
        if n >= lag {
            yhat_next += theta * e[n - lag];
        }
    }

    // arch0(xb) default: s0 = mean(e^2)
    let s0 = arch0_fixed.unwrap_or_else(|| e.iter().map(|&v| v * v).sum::<f64>() / (n as f64));
    let mut h = vec![0.0; n];
    for t in 0..n {
        let mut ht = omega;
        for (&lag, &a) in arch_lags.iter().zip(arch_coefs.iter()) {
            let e2 = if t >= lag { e[t - lag] * e[t - lag] } else { s0 };
            ht += a * e2;
        }
        for (&lag, &b) in garch_lags.iter().zip(garch_coefs.iter()) {
            let hp = if t >= lag { h[t - lag] } else { s0 };
            ht += b * hp;
        }
        if !ht.is_finite() || ht <= 1e-14 {
            return None;
        }
        h[t] = ht;
    }
    let mut h_next = omega;
    for (&lag, &a) in arch_lags.iter().zip(arch_coefs.iter()) {
        let e2 = if n >= lag { e[n - lag] * e[n - lag] } else { s0 };
        h_next += a * e2;
    }
    for (&lag, &b) in garch_lags.iter().zip(garch_coefs.iter()) {
        let hp = if n >= lag { h[n - lag] } else { s0 };
        h_next += b * hp;
    }

    let mut ll_obs = Vec::with_capacity(n);
    let mut ll = 0.0;
    match dist {
        ArchDist::Normal => {
            let ln2pi = (2.0 * std::f64::consts::PI).ln();
            for t in 0..n {
                let lt = -0.5 * (ln2pi + h[t].ln() + e[t] * e[t] / h[t]);
                ll_obs.push(lt);
                ll += lt;
            }
        }
        ArchDist::StudentT(_) => {
            let nu = shape?;
            if nu <= 2.02 || !nu.is_finite() {
                return None;
            }
            let c = ln_gamma(0.5 * (nu + 1.0)) - ln_gamma(0.5 * nu) - 0.5 * (std::f64::consts::PI * (nu - 2.0)).ln();
            for t in 0..n {
                let lt = c - 0.5 * h[t].ln() - 0.5 * (nu + 1.0) * (1.0 + e[t] * e[t] / ((nu - 2.0) * h[t])).ln();
                ll_obs.push(lt);
                ll += lt;
            }
        }
        ArchDist::Ged(_) => {
            let nu = shape?;
            if nu <= 0.1 || nu > 50.0 || !nu.is_finite() {
                return None;
            }
            let log_lam = -2.0_f64.ln() / nu + 0.5 * (ln_gamma(1.0 / nu) - ln_gamma(3.0 / nu));
            let lam = log_lam.exp();
            let c = nu.ln() - log_lam - (1.0 + 1.0 / nu) * 2.0_f64.ln() - ln_gamma(1.0 / nu);
            for t in 0..n {
                let z = e[t].abs() / (h[t].sqrt() * lam);
                let lt = c - 0.5 * h[t].ln() - 0.5 * z.powf(nu);
                ll_obs.push(lt);
                ll += lt;
            }
        }
    }
    if !ll.is_finite() {
        return None;
    }
    Some((ll, ll_obs, yhat, h, yhat_next, h_next, s0))
}

#[allow(clippy::too_many_arguments)]
pub fn fit_arch(
    depvar: &str,
    y: &[f64],
    exog_names: &[String],
    exog: &[Vec<f64>],
    has_const: bool,
    ar_lags: &[usize],
    ma_lags: &[usize],
    arch_lags: &[usize],
    garch_lags: &[usize],
    dist: ArchDist,
    arch0_fixed: Option<f64>,
    max_iter: usize,
) -> Result<ArchFit, String> {
    let n = y.len();
    if n < 5 {
        return Err("insufficient observations for arch".to_string());
    }
    let n_exog = exog_names.len();
    let n_ar = ar_lags.len();
    let n_ma = ma_lags.len();
    let n_arch = arch_lags.len();
    let n_garch = garch_lags.len();
    let est_shape = matches!(dist, ArchDist::StudentT(None) | ArchDist::Ged(None));
    let fixed_shape = match dist {
        ArchDist::Normal => None,
        ArchDist::StudentT(s) | ArchDist::Ged(s) => s,
    };

    let n_mean = n_exog + usize::from(has_const);
    let mu0 = if has_const {
        y.iter().sum::<f64>() / (n as f64)
    } else {
        0.0
    };
    let var0 = (y.iter().map(|&v| (v - mu0).powi(2)).sum::<f64>() / (n as f64)).max(1e-6);

    // OLS initial exog betas
    let init_exog = if n_exog > 0 {
        let mut x_ols = Vec::with_capacity(n);
        for t in 0..n {
            let mut row = exog[t].clone();
            if has_const {
                row.push(1.0);
            }
            x_ols.push(row);
        }
        let (b, _, _) = crate::regression::solve_ols_qr(x_ols, y.to_vec());
        b[..n_exog].to_vec()
    } else {
        Vec::new()
    };

    // Initial AR coefficients from ARMA fit for fast, accurate starting point
    let init_ar = if n_ar > 0 {
        fit_arima(depvar, y, exog_names, exog, 0, ar_lags, ma_lags, has_const, 120)
            .map(|f| f.ar_coefs)
            .unwrap_or_else(|_| vec![0.0; n_ar])
    } else {
        Vec::new()
    };

    let unpack = |par: &[f64]| -> (f64, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, f64, Option<f64>) {
        let mut idx = 0;
        let eb = par[idx..idx + n_exog].to_vec();
        idx += n_exog;
        let mu = if has_const {
            let v = par[idx];
            idx += 1;
            v
        } else {
            0.0
        };
        let ar = par[idx..idx + n_ar].to_vec();
        idx += n_ar;
        let ma = par[idx..idx + n_ma].to_vec();
        idx += n_ma;
        let arch: Vec<f64> = par[idx..idx + n_arch].iter().map(|&v| v.clamp(-25.0, 2.0).exp()).collect();
        idx += n_arch;
        let garch: Vec<f64> = par[idx..idx + n_garch].iter().map(|&v| v.clamp(-25.0, 2.0).exp()).collect();
        idx += n_garch;
        let omega = par[idx].clamp(-25.0, 20.0).exp();
        idx += 1;
        let shape = match dist {
            ArchDist::Normal => None,
            ArchDist::StudentT(Some(s)) | ArchDist::Ged(Some(s)) => Some(s),
            ArchDist::StudentT(None) => Some(2.0 + par[idx].clamp(-6.0, 5.0).exp()),
            ArchDist::Ged(None) => Some(par[idx].clamp(-2.0, 3.5).exp()),
        };
        (mu, eb, ar, ma, arch, garch, omega, shape)
    };

    let nll = |par: &[f64]| -> f64 {
        let (mu, eb, ar, ma, arch, garch, omega, shape) = unpack(par);
        let a_sum: f64 = arch.iter().sum();
        let g_sum: f64 = garch.iter().sum();
        if a_sum + g_sum > 1.5 {
            return 1e12;
        }
        let ar_poly = expand_sparse_lags(ar_lags, &ar);
        if !ar_poly.is_empty() && !is_poly_stationary(&ar_poly) {
            return 1e12;
        }
        let ma_neg: Vec<f64> = ma.iter().map(|v| -v).collect();
        let ma_poly = expand_sparse_lags(ma_lags, &ma_neg);
        if !ma_poly.is_empty() && !is_poly_stationary(&ma_poly) {
            return 1e12;
        }
        match eval_arch(
            y, exog, mu, &eb, ar_lags, &ar, ma_lags, &ma, arch_lags, &arch, garch_lags, &garch,
            omega, dist, shape, arch0_fixed,
        ) {
            Some((ll, ..)) => -ll,
            None => 1e12,
        }
    };

    // Multi-start to handle flat persistence ridges (e.g., ARD with alpha+beta ~ 0.995).
    let starts: Vec<(f64, f64)> = if n_garch > 0 && n_arch > 0 {
        vec![(0.08, 0.80), (0.03, 0.94), (0.15, 0.70)]
    } else if n_arch > 0 {
        vec![(0.15, 0.0), (0.05, 0.0)]
    } else {
        vec![(0.0, 0.80)]
    };

    let mut best_par: Option<Vec<f64>> = None;
    let mut best_nll = f64::INFINITY;
    for (a_init, g_init) in starts {
        let mut p0 = Vec::new();
        p0.extend_from_slice(&init_exog);
        if has_const {
            p0.push(mu0);
        }
        p0.extend_from_slice(&init_ar);
        p0.extend(std::iter::repeat_n(0.0, n_ma));
        for _ in 0..n_arch {
            p0.push((a_init / (n_arch as f64)).max(1e-4).ln());
        }
        for _ in 0..n_garch {
            p0.push((g_init / (n_garch as f64)).max(1e-4).ln());
        }
        let om_init = (var0 * (1.0 - a_init - g_init).max(0.01)).max(1e-6);
        p0.push(om_init.ln());
        if est_shape {
            match dist {
                ArchDist::StudentT(None) => p0.push(6.0_f64.ln()),
                ArchDist::Ged(None) => p0.push(1.6_f64.ln()),
                _ => {}
            }
        }
        let (opt, val, _) = bfgs_minimize(&p0, nll, |x| numerical_grad(&nll, x), max_iter, 1e-10);
        if val < best_nll {
            best_nll = val;
            best_par = Some(opt);
        }
    }
    let p_opt = best_par.ok_or_else(|| "arch optimization failed".to_string())?;
    let (mu, exog_betas, ar_coefs, ma_coefs, arch_coefs, garch_coefs, omega, shape_est) = unpack(&p_opt);
    let shape_final = shape_est.or(fixed_shape);

    let (ll, _ll_obs, yhat_in_sample, h_in_sample, yhat_next, h_next, s0) = eval_arch(
        y, exog, mu, &exog_betas, ar_lags, &ar_coefs, ma_lags, &ma_coefs,
        arch_lags, &arch_coefs, garch_lags, &garch_coefs, omega, dist, shape_final, arch0_fixed,
    )
    .ok_or_else(|| "arch evaluation failed at optimum".to_string())?;

    // Natural parameter labels & vector
    let mut param_labels = Vec::new();
    let mut b = Vec::new();
    for (j, name) in exog_names.iter().enumerate() {
        param_labels.push((depvar.to_string(), name.clone()));
        b.push(exog_betas[j]);
    }
    if has_const {
        param_labels.push((depvar.to_string(), "_cons".to_string()));
        b.push(mu);
    }
    for (j, &lag) in ar_lags.iter().enumerate() {
        param_labels.push(("ARMA".to_string(), format!("L{lag}.ar")));
        b.push(ar_coefs[j]);
    }
    for (j, &lag) in ma_lags.iter().enumerate() {
        param_labels.push(("ARMA".to_string(), format!("L{lag}.ma")));
        b.push(ma_coefs[j]);
    }
    for (j, &lag) in arch_lags.iter().enumerate() {
        param_labels.push(("ARCH".to_string(), format!("L{lag}.arch")));
        b.push(arch_coefs[j]);
    }
    for (j, &lag) in garch_lags.iter().enumerate() {
        param_labels.push(("ARCH".to_string(), format!("L{lag}.garch")));
        b.push(garch_coefs[j]);
    }
    param_labels.push(("ARCH".to_string(), "_cons".to_string()));
    b.push(omega);
    if est_shape {
        match dist {
            ArchDist::StudentT(None) => {
                param_labels.push(("/".to_string(), "df".to_string()));
                b.push(shape_final.unwrap());
            }
            ArchDist::Ged(None) => {
                param_labels.push(("/".to_string(), "nu".to_string()));
                b.push(shape_final.unwrap());
            }
            _ => {}
        }
    }

    let k_params = b.len();
    let eval_obs_nat = |par: &[f64]| -> Option<Vec<f64>> {
        let mut idx = 0;
        let eb = par[idx..idx + n_exog].to_vec();
        idx += n_exog;
        let m = if has_const {
            let v = par[idx];
            idx += 1;
            v
        } else {
            0.0
        };
        let ar = par[idx..idx + n_ar].to_vec();
        idx += n_ar;
        let ma = par[idx..idx + n_ma].to_vec();
        idx += n_ma;
        let arch = par[idx..idx + n_arch].to_vec();
        idx += n_arch;
        let garch = par[idx..idx + n_garch].to_vec();
        idx += n_garch;
        let om = par[idx];
        idx += 1;
        let sh = if est_shape { Some(par[idx]) } else { fixed_shape };
        eval_arch(
            y, exog, m, &eb, ar_lags, &ar, ma_lags, &ma,
            arch_lags, &arch, garch_lags, &garch, om, dist, sh, arch0_fixed,
        )
        .map(|r| r.1)
    };

    let mut g_obs = vec![vec![0.0; k_params]; n];
    let mut bp = b.clone();
    let mut bm = b.clone();
    for j in 0..k_params {
        let h_step = (1e-6 * (1.0 + b[j].abs())).min(if b[j] > 0.0 && j >= n_mean + n_ar + n_ma { 0.25 * b[j] } else { 1.0 });
        bp[j] = b[j] + h_step;
        bm[j] = b[j] - h_step;
        if let (Some(vp), Some(vm)) = (eval_obs_nat(&bp), eval_obs_nat(&bm)) {
            for t in 0..n {
                g_obs[t][j] = (vp[t] - vm[t]) / (2.0 * h_step);
            }
        }
        bp[j] = b[j];
        bm[j] = b[j];
    }
    let mut info = vec![vec![0.0; k_params]; k_params];
    for row in &g_obs {
        for i in 0..k_params {
            for j in 0..k_params {
                info[i][j] += row[i] * row[j];
            }
        }
    }
    let v = invert_matrix(&info).unwrap_or_else(|_| vec![vec![0.0; k_params]; k_params]);

    // Joint Wald test for mean equation (exog + AR + MA)
    let mut test_idx = Vec::new();
    for j in 0..n_exog {
        test_idx.push(j);
    }
    for j in 0..(n_ar + n_ma) {
        test_idx.push(n_mean + j);
    }
    let df_m = test_idx.len();
    let (wald_chi2, wald_p) = if df_m > 0 {
        let sub_b: Vec<f64> = test_idx.iter().map(|&i| b[i]).collect();
        let sub_v: Vec<Vec<f64>> = test_idx
            .iter()
            .map(|&i| test_idx.iter().map(|&j| v[i][j]).collect())
            .collect();
        if let Ok(sv_inv) = invert_matrix(&sub_v) {
            let chi2 = dot(&sub_b, &mat_vec(&sv_inv, &sub_b)).max(0.0);
            (chi2, chi2_sf(chi2, df_m as f64))
        } else {
            (f64::NAN, f64::NAN)
        }
    } else {
        (f64::NAN, f64::NAN)
    };

    Ok(ArchFit {
        mu,
        exog_names: exog_names.to_vec(),
        exog_betas,
        has_const,
        ar_lags: ar_lags.to_vec(),
        ma_lags: ma_lags.to_vec(),
        arch_lags: arch_lags.to_vec(),
        garch_lags: garch_lags.to_vec(),
        ar_coefs,
        ma_coefs,
        arch_coefs,
        garch_coefs,
        omega,
        dist,
        shape_est: shape_final,
        ll,
        n_obs: n,
        df_m,
        wald_chi2,
        wald_p,
        param_labels,
        b,
        v,
        yhat_in_sample,
        h_in_sample,
        yhat_next,
        h_next,
        s0,
    })
}

/// Predict conditional mean, variance, and residuals from a fitted ARCH model.
pub fn predict_arch_series(fit: &ArchFit, y_all: &[f64], exog_all: &[Vec<f64>]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    predict_arch_series_from(fit, y_all, exog_all, 0)
}

/// Predict conditional mean, variance, and residuals starting presample priming at `start_idx`.
pub fn predict_arch_series_from(
    fit: &ArchFit,
    y_all: &[f64],
    exog_all: &[Vec<f64>],
    start_idx: usize,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = y_all.len();
    let s0 = if fit.s0.is_finite() && fit.s0 >= 0.0 {
        fit.s0
    } else {
        0.0
    };
    let mut u = vec![0.0; n];
    let mut e = vec![0.0; n];
    let mut e_sq = vec![s0; n];
    let mut yhat = vec![f64::NAN; n];
    let mut h = vec![f64::NAN; n];
    let mut resid = vec![f64::NAN; n];
    let mut has_seen_obs = false;
    let mut t_first = 0usize;
    for t in start_idx.min(n)..n {
        let mut m = fit.mu;
        for (j, &bj) in fit.exog_betas.iter().enumerate() {
            match exog_all.get(t).and_then(|r| r.get(j)) {
                Some(&val) if val.is_finite() => m += val * bj,
                _ => {
                    m = f64::NAN;
                    break;
                }
            }
        }
        if !has_seen_obs {
            if !y_all[t].is_finite() || !m.is_finite() {
                continue;
            }
            has_seen_obs = true;
            t_first = t;
        }
        let rel_t = t - t_first;
        let mut ar_part = 0.0;
        for (&lag, &phi) in fit.ar_lags.iter().zip(fit.ar_coefs.iter()) {
            if rel_t >= lag {
                ar_part += phi * u[t - lag];
            }
        }
        let mut ma_part = 0.0;
        for (&lag, &theta) in fit.ma_lags.iter().zip(fit.ma_coefs.iter()) {
            if rel_t >= lag {
                ma_part += theta * e[t - lag];
            }
        }
        let yh = m + ar_part + ma_part;
        yhat[t] = yh;
        let mut ht = fit.omega;
        for (&lag, &a) in fit.arch_lags.iter().zip(fit.arch_coefs.iter()) {
            let e2 = if rel_t >= lag { e_sq[t - lag] } else { s0 };
            ht += a * e2;
        }
        for (&lag, &b) in fit.garch_lags.iter().zip(fit.garch_coefs.iter()) {
            let hp = if rel_t >= lag && h[t - lag].is_finite() { h[t - lag] } else { s0 };
            ht += b * hp;
        }
        let h_val = ht.max(0.0);
        h[t] = h_val;
        if y_all[t].is_finite() && m.is_finite() {
            u[t] = y_all[t] - m;
            e[t] = y_all[t] - yh;
            resid[t] = e[t];
            e_sq[t] = e[t] * e[t];
        } else {
            u[t] = ar_part + ma_part;
            e[t] = 0.0;
            e_sq[t] = h_val;
        }
    }
    (yhat, h, resid)
}

// ---------------------------------------------------------------------------
// EWMA variance model for finvalrisk
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct EwmaFit {
    pub mu: f64,
    pub omega: f64,
    pub lambda: f64,
    pub h_in_sample: Vec<f64>,
    pub h_next: f64,
}

pub fn fit_ewma(y: &[f64], fixed_lambda: Option<f64>, noconstant: bool) -> Result<EwmaFit, String> {
    let n = y.len();
    if n < 3 {
        return Err("insufficient observations for EWMA".to_string());
    }
    let mu0 = y.iter().sum::<f64>() / (n as f64);
    let var0 = (y.iter().map(|&v| (v - mu0).powi(2)).sum::<f64>() / (n as f64)).max(1e-8);

    let eval = |mu: f64, om: f64, lam: f64| -> Option<(f64, Vec<f64>, f64)> {
        if lam <= 1e-4 || lam >= 1.0 - 1e-4 || om < 0.0 {
            return None;
        }
        let e: Vec<f64> = y.iter().map(|&v| v - mu).collect();
        let s0 = e.iter().map(|&v| v * v).sum::<f64>() / (n as f64);
        let mut h = vec![0.0; n];
        h[0] = om + s0;
        if h[0] <= 1e-14 {
            return None;
        }
        for t in 1..n {
            h[t] = om + lam * h[t - 1] + (1.0 - lam) * e[t - 1] * e[t - 1];
            if h[t] <= 1e-14 || !h[t].is_finite() {
                return None;
            }
        }
        let h_next = om + lam * h[n - 1] + (1.0 - lam) * e[n - 1] * e[n - 1];
        let ln2pi = (2.0 * std::f64::consts::PI).ln();
        let ll: f64 = (0..n).map(|t| -0.5 * (ln2pi + h[t].ln() + e[t] * e[t] / h[t])).sum();
        ll.is_finite().then_some((ll, h, h_next))
    };

    let unpack = |par: &[f64]| -> (f64, f64, f64) {
        let mut idx = 0;
        let mu = par[idx];
        idx += 1;
        let om = if noconstant {
            0.0
        } else {
            let v = par[idx].clamp(-25.0, 20.0).exp();
            idx += 1;
            v
        };
        let lam = match fixed_lambda {
            Some(l) => l,
            None => 1.0 / (1.0 + (-par[idx].clamp(-12.0, 12.0)).exp()),
        };
        (mu, om, lam)
    };

    let mut p0 = vec![mu0];
    if !noconstant {
        p0.push((0.01 * var0).max(1e-6).ln());
    }
    if fixed_lambda.is_none() {
        p0.push((0.94_f64 / 0.06).ln());
    }
    let nll = |par: &[f64]| -> f64 {
        let (mu, om, lam) = unpack(par);
        eval(mu, om, lam).map(|r| -r.0).unwrap_or(1e12)
    };
    let (p_opt, _, _) = bfgs_minimize(&p0, nll, |x| numerical_grad(&nll, x), 500, 1e-10);
    let (mu, omega, lambda) = unpack(&p_opt);
    let (_, h_in_sample, h_next) = eval(mu, omega, lambda).ok_or("EWMA fit failed")?;
    Ok(EwmaFit { mu, omega, lambda, h_in_sample, h_next })
}

// ---------------------------------------------------------------------------
// Engle's ARCH LM test (`estat archlm`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct ArchLmRow {
    pub lag: usize,
    pub chi2: f64,
    pub df: usize,
    pub p: f64,
}

pub fn compute_archlm(resids: &[f64], lags: &[usize]) -> Result<Vec<ArchLmRow>, String> {
    let n = resids.len();
    let e2: Vec<f64> = resids
        .iter()
        .map(|&r| if r.is_finite() { r * r } else { f64::NAN })
        .collect();
    let mut out = Vec::with_capacity(lags.len());
    for &p in lags {
        if p == 0 || n <= p + 1 {
            return Err(format!("invalid lag {p} for estat archlm"));
        }
        let mut x = Vec::new();
        let mut y = Vec::new();
        for t in p..n {
            if !e2[t].is_finite() || (1..=p).any(|k| !e2[t - k].is_finite()) {
                continue;
            }
            let mut row = Vec::with_capacity(p + 1);
            for k in 1..=p {
                row.push(e2[t - k]);
            }
            row.push(1.0);
            x.push(row);
            y.push(e2[t]);
        }
        let m = y.len();
        if m <= p + 1 {
            return Err(format!("insufficient observations for estat archlm lag {p}"));
        }
        let (beta, _, _) = crate::regression::solve_ols_qr(x.clone(), y.clone());
        let ybar = y.iter().sum::<f64>() / (m as f64);
        let mut rss = 0.0;
        let mut tss = 0.0;
        for i in 0..m {
            let yh = dot(&x[i], &beta);
            rss += (y[i] - yh).powi(2);
            tss += (y[i] - ybar).powi(2);
        }
        let r2 = if tss > 0.0 { (1.0 - rss / tss).max(0.0) } else { 0.0 };
        let chi2 = (m as f64) * r2;
        out.push(ArchLmRow {
            lag: p,
            chi2,
            df: p,
            p: chi2_sf(chi2, p as f64),
        });
    }
    Ok(out)
}

pub fn var_normal_z(p_pct: f64) -> f64 {
    normal_inv_cdf(p_pct / 100.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn predict_arch_series_matches_fit_h_in_sample_with_leading_nan() {
        let mut y = Vec::with_capacity(120);
        let mut e_prev = 0.0_f64;
        for t in 0..120 {
            let shock = ((t as f64 * 1.7).sin() + 0.5 * (t as f64 * 0.43).cos())
                * if (20..40).contains(&t) || (70..85).contains(&t) { 2.5 } else { 0.8 };
            let val = 0.2 + 0.15 * e_prev + shock;
            e_prev = shock;
            y.push(val);
        }
        let exog = vec![Vec::new(); y.len()];
        let fit = fit_arch(
            "y", &y, &[], &exog, true, &[1], &[], &[1], &[1], ArchDist::Normal, None, 400,
        )
        .expect("fit_arch succeeds");
        let (_, h_pred, _) = predict_arch_series(&fit, &y, &exog);
        for t in 0..y.len() {
            assert!(
                (h_pred[t] - fit.h_in_sample[t]).abs() < 1e-12,
                "mismatch at t={t}: pred={} fit={}",
                h_pred[t],
                fit.h_in_sample[t]
            );
        }

        // With leading missing observation, h[0] is NaN and h[1..] matches fit.h_in_sample exactly.
        let mut y_lead = vec![f64::NAN];
        y_lead.extend_from_slice(&y);
        let exog_lead = vec![Vec::new(); y_lead.len()];
        let (_, h_lead, _) = predict_arch_series(&fit, &y_lead, &exog_lead);
        assert!(h_lead[0].is_nan());
        for t in 0..y.len() {
            assert!(
                (h_lead[t + 1] - fit.h_in_sample[t]).abs() < 1e-12,
                "leading-NaN mismatch at t={t}: pred={} fit={}",
                h_lead[t + 1],
                fit.h_in_sample[t]
            );
        }
    }

    #[test]
    fn arch_stationarity_poly_allows_ar2_coef_gt_1_and_rejects_unit_root() {
        assert!(is_poly_stationary(&[1.3, -0.5]));
        assert!(!is_poly_stationary(&[0.6, 0.6]));

        // Simulate stationary AR(2) with phi1=1.3, phi2=-0.5 using white-noise shocks.
        let mut rng_state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next_u = || -> f64 {
            rng_state ^= rng_state << 13;
            rng_state ^= rng_state >> 7;
            rng_state ^= rng_state << 17;
            ((rng_state >> 11) as f64 / ((1u64 << 53) as f64)) - 0.5
        };
        let mut y = vec![0.0_f64; 250];
        for t in 2..250 {
            let eps = 2.0 * (next_u() + next_u() + next_u()) / 3.0;
            y[t] = 1.3 * y[t - 1] - 0.5 * y[t - 2] + eps;
        }
        let exog = vec![Vec::new(); y.len()];
        let fit = fit_arch(
            "y", &y, &[], &exog, true, &[1, 2], &[], &[1], &[], ArchDist::Normal, None, 400,
        )
        .expect("fit_arch handles stationary AR(2)");
        assert!(
            fit.ar_coefs[0] > 1.1 && fit.ar_coefs[1] < -0.3,
            "expected AR(2) near [1.3, -0.5], got {:?}",
            fit.ar_coefs
        );
    }

    #[test]
    fn predict_arima_and_arch_ignore_missing_exog_without_nan_propagation() {
        let n = 100;
        let mut x = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        let mut e_prev = 0.0_f64;
        for t in 0..n {
            let xt = (t as f64 * 0.25).sin();
            let shock = ((t as f64 * 1.7).sin() + 0.4 * (t as f64 * 0.61).cos())
                * if (30..50).contains(&t) { 2.0 } else { 0.7 };
            let yt = 0.3 + 1.2 * xt + 0.2 * e_prev + shock;
            e_prev = shock;
            x.push(xt);
            y.push(yt);
        }
        let exog_names = vec!["x".to_string()];
        let exog: Vec<Vec<f64>> = x.iter().map(|&v| vec![v]).collect();
        let mut exog_missing = exog.clone();
        exog_missing[50][0] = f64::NAN;

        // ARIMA(1,0,1) + exog: row 50 has NaN prediction (observed y), later rows stay finite.
        let arima_fit = fit_arima("y", &y, &exog_names, &exog, 0, &[1], &[1], true, 300)
            .expect("fit_arima succeeds");
        let (ap, ase) = predict_arima_series(&arima_fit, &y, &exog_missing);
        assert!(ap[50].is_nan());
        assert!(ase[50].is_finite());
        for t in 51..n {
            assert!(ap[t].is_finite(), "arima pred NaN at t={t}");
            assert!(ase[t].is_finite(), "arima se NaN at t={t}");
        }

        // ARCH(1,1) + exog: row 50 has NaN yhat/resid, finite h, and later rows stay finite.
        let arch_fit = fit_arch(
            "y", &y, &exog_names, &exog, true, &[1], &[], &[1], &[1], ArchDist::Normal, None, 400,
        )
        .expect("fit_arch succeeds");
        let (yhat, h, resid) = predict_arch_series_from(&arch_fit, &y, &exog_missing, 0);
        assert!(yhat[50].is_nan());
        assert!(resid[50].is_nan());
        assert!(h[50].is_finite());
        for t in 51..n {
            assert!(yhat[t].is_finite(), "arch yhat NaN at t={t}");
            assert!(h[t].is_finite(), "arch h NaN at t={t}");
            assert!(resid[t].is_finite(), "arch resid NaN at t={t}");
        }
    }
}
