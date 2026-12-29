#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! `meta regress` — Random-effects and fixed-effects meta-regression.

use crate::errors::rc_err;
use crate::regression::{chi2_sf, f_sf, normal_cdf, t_inv_two_sided, t_two_sided_p};

use super::{mat_det, mat_mul, mat_t, mat_vec, safe_invert, z_crit, MetaMethod, MetaModel};

#[derive(Debug, Clone)]
pub struct MetaRegOptions {
    pub model: MetaModel,
    pub method: MetaMethod,
    pub multiplicative: bool,
    pub khartung: bool,
    pub kh_truncated: bool,
    pub tdist: bool,
    pub tau2_fixed: Option<f64>,
    pub i2_fixed: Option<f64>,
    pub noconstant: bool,
    pub level: f64,
    pub max_iter: usize,
    pub tol: f64,
}

impl Default for MetaRegOptions {
    fn default() -> Self {
        Self {
            model: MetaModel::Random,
            method: MetaMethod::Reml,
            multiplicative: false,
            khartung: false,
            kh_truncated: false,
            tdist: false,
            tau2_fixed: None,
            i2_fixed: None,
            noconstant: false,
            level: 95.0,
            max_iter: 100,
            tol: 1e-8,
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MetaRegResult {
    pub n: usize,
    pub p: usize,
    pub df_m: usize,
    pub df_r: usize,
    pub model: MetaModel,
    pub method: MetaMethod,
    pub multiplicative: bool,
    pub seadj_type: Option<String>,
    pub seadj: Option<f64>,
    pub use_t: bool,
    pub level: f64,
    pub b: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    #[serde(default)]
    pub vcov_unadj: Vec<Vec<f64>>,
    pub se: Vec<f64>,
    pub stats: Vec<f64>,
    pub pvals: Vec<f64>,
    pub ci_lb: Vec<f64>,
    pub ci_ub: Vec<f64>,
    pub col_names: Vec<String>,
    pub tau2: f64,
    pub phi: f64,
    pub i2_res: f64,
    pub h2_res: f64,
    pub r2: f64,
    pub q_res: f64,
    pub df_q_res: usize,
    pub p_q_res: f64,
    pub chi2: Option<f64>,
    pub f_stat: Option<f64>,
    pub p_model: f64,
    pub converged: bool,
    pub is_constant_only: bool,
    pub noconstant: bool,
    pub sample_rows: Vec<usize>,
    pub y: Vec<f64>,
    pub se_obs: Vec<f64>,
    pub x: Vec<Vec<f64>>,
    pub moderators: Vec<String>,
    pub eslabel: String,
    pub esvar: String,
    pub sevar: String,
}

fn build_p_matrix(x: &[Vec<f64>], a_diag: &[f64]) -> Option<(Vec<Vec<f64>>, Vec<Vec<f64>>)> {
    let k = x.len();
    let p = x[0].len();
    let mut xax = vec![vec![0.0; p]; p];
    for i in 0..k {
        let ai = a_diag[i];
        for r in 0..p {
            for c in 0..p {
                xax[r][c] += ai * x[i][r] * x[i][c];
            }
        }
    }
    let inv_xax = safe_invert(&xax).ok()?;
    let mut pmat = vec![vec![0.0; k]; k];
    for i in 0..k {
        let xi_inv = mat_vec(&inv_xax, &x[i]);
        for j in 0..k {
            let dot: f64 = xi_inv.iter().zip(x[j].iter()).map(|(u, v)| u * v).sum();
            let val = -a_diag[i] * a_diag[j] * dot;
            pmat[i][j] = if i == j { a_diag[i] + val } else { val };
        }
    }
    Some((pmat, inv_xax))
}

fn quad_form(pmat: &[Vec<f64>], y: &[f64]) -> f64 {
    let py = mat_vec(pmat, y);
    y.iter().zip(py.iter()).map(|(a, b)| a * b).sum()
}

fn trace_mat(m: &[Vec<f64>]) -> f64 {
    (0..m.len()).map(|i| m[i][i]).sum()
}

fn trace_mat_sq(m: &[Vec<f64>]) -> f64 {
    let n = m.len();
    let mut s = 0.0;
    for i in 0..n {
        for j in 0..n {
            s += m[i][j] * m[j][i];
        }
    }
    s
}

fn wls_fit(x: &[Vec<f64>], y: &[f64], w: &[f64]) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    let k = x.len();
    let p = x[0].len();
    let mut xwx = vec![vec![0.0; p]; p];
    let mut xwy = vec![0.0; p];
    for i in 0..k {
        let wi = w[i];
        for r in 0..p {
            xwy[r] += wi * x[i][r] * y[i];
            for c in 0..p {
                xwx[r][c] += wi * x[i][r] * x[i][c];
            }
        }
    }
    let inv_xwx = safe_invert(&xwx)?;
    let beta = mat_vec(&inv_xwx, &xwy);
    Ok((beta, inv_xwx))
}

pub fn estimate_tau2_reg(
    y: &[f64],
    v: &[f64],
    x: &[Vec<f64>],
    method: MetaMethod,
    max_iter: usize,
    tol: f64,
) -> (f64, bool) {
    let k = y.len();
    let p = x[0].len();
    if k <= p {
        return (0.0, true);
    }
    let df = (k - p) as f64;
    let w_fe: Vec<f64> = v.iter().map(|&vi| 1.0 / vi).collect();
    let (beta_fe, _) = match wls_fit(x, y, &w_fe) {
        Ok(r) => r,
        Err(_) => return (0.0, false),
    };
    let q_res: f64 = (0..k)
        .map(|i| {
            let pred: f64 = x[i].iter().zip(beta_fe.iter()).map(|(a, b)| a * b).sum();
            let e = y[i] - pred;
            w_fe[i] * e * e
        })
        .sum();

    // Hedges estimator (used both directly and as starting value for iterative methods)
    let ones = vec![1.0; k];
    let tau2_he = if let Some((p_ols, _)) = build_p_matrix(x, &ones) {
        let num = quad_form(&p_ols, y);
        let tr_pv: f64 = (0..k).map(|i| p_ols[i][i] * v[i]).sum();
        ((num - tr_pv) / df).max(0.0)
    } else {
        0.0
    };

    match method {
        MetaMethod::Hedges => (tau2_he, true),
        MetaMethod::Dlaird => {
            if let Some((p_w, _)) = build_p_matrix(x, &w_fe) {
                let tr_p = trace_mat(&p_w);
                if tr_p > 0.0 {
                    return (((q_res - df) / tr_p).max(0.0), true);
                }
            }
            (0.0, true)
        }
        MetaMethod::Hschmidt => {
            let tr_w: f64 = w_fe.iter().sum();
            if tr_w > 0.0 {
                (((q_res - k as f64) / tr_w).max(0.0), true)
            } else {
                (0.0, true)
            }
        }
        MetaMethod::Sjonkman => {
            let ybar: f64 = y.iter().sum::<f64>() / k as f64;
            let tau0 = y.iter().map(|yi| (yi - ybar) * (yi - ybar)).sum::<f64>() / k as f64;
            if tau0 <= 0.0 {
                return (0.0, true);
            }
            let wsj: Vec<f64> = v.iter().map(|&vi| tau0 / (vi + tau0)).collect();
            let (beta_sj, _) = match wls_fit(x, y, &wsj) {
                Ok(r) => r,
                Err(_) => return (0.0, false),
            };
            let t2: f64 = (0..k)
                .map(|i| {
                    let pred: f64 = x[i].iter().zip(beta_sj.iter()).map(|(a, b)| a * b).sum();
                    let e = y[i] - pred;
                    wsj[i] * e * e
                })
                .sum::<f64>()
                / df;
            (t2.max(0.0), true)
        }
        MetaMethod::Reml => {
            let mut t2 = tau2_he;
            let mut conv = false;
            for _ in 0..max_iter {
                let ws: Vec<f64> = v.iter().map(|&vi| 1.0 / (vi + t2)).collect();
                let Some((pmat, _)) = build_p_matrix(x, &ws) else {
                    break;
                };
                let py = mat_vec(&pmat, y);
                let ypp = py.iter().map(|a| a * a).sum::<f64>();
                let tr_p = trace_mat(&pmat);
                let tr_pp = trace_mat_sq(&pmat);
                if tr_pp <= 1e-20 {
                    conv = true;
                    break;
                }
                let delta = (ypp - tr_p) / tr_pp;
                let t_new = (t2 + delta).max(0.0);
                if (t_new - t2).abs() <= tol * t2.max(1.0) {
                    t2 = t_new;
                    conv = true;
                    break;
                }
                t2 = t_new;
            }
            (t2, conv)
        }
        MetaMethod::Mle => {
            let mut t2 = tau2_he;
            let mut conv = false;
            for _ in 0..max_iter {
                let ws: Vec<f64> = v.iter().map(|&vi| 1.0 / (vi + t2)).collect();
                let Some((pmat, _)) = build_p_matrix(x, &ws) else {
                    break;
                };
                let py = mat_vec(&pmat, y);
                let ypp = py.iter().map(|a| a * a).sum::<f64>();
                let tr_w: f64 = ws.iter().sum();
                let tr_w2: f64 = ws.iter().map(|a| a * a).sum();
                if tr_w2 <= 1e-20 {
                    conv = true;
                    break;
                }
                let delta = (ypp - tr_w) / tr_w2;
                let t_new = (t2 + delta).max(0.0);
                if (t_new - t2).abs() <= tol * t2.max(1.0) {
                    t2 = t_new;
                    conv = true;
                    break;
                }
                t2 = t_new;
            }
            (t2, conv)
        }
        MetaMethod::Ebayes => {
            let mut t2 = tau2_he;
            let mut conv = false;
            for _ in 0..max_iter {
                let ws: Vec<f64> = v.iter().map(|&vi| 1.0 / (vi + t2)).collect();
                let Some((pmat, _)) = build_p_matrix(x, &ws) else {
                    break;
                };
                let ypy = quad_form(&pmat, y);
                let tr_w: f64 = ws.iter().sum();
                let kf = k as f64;
                let delta = ((kf / df) * ypy - kf) / tr_w;
                let t_new = (t2 + delta).max(0.0);
                if (t_new - t2).abs() <= tol * t2.max(1.0) {
                    t2 = t_new;
                    conv = true;
                    break;
                }
                t2 = t_new;
            }
            (t2, conv)
        }
        _ => (0.0, true),
    }
}

pub fn fit_meta_regress(
    y: &[f64],
    se_obs: &[f64],
    x: &[Vec<f64>],
    col_names: Vec<String>,
    moderators: Vec<String>,
    sample_rows: Vec<usize>,
    eslabel: String,
    esvar: String,
    sevar: String,
    opts: &MetaRegOptions,
) -> Result<MetaRegResult, String> {
    let k = y.len();
    let p = col_names.len();
    if k == 0 {
        return Err(rc_err(2000, "no observations"));
    }
    if k < p {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let v: Vec<f64> = se_obs.iter().map(|s| s * s).collect();
    let w_fe: Vec<f64> = v.iter().map(|&vi| 1.0 / vi).collect();

    // Fixed-effects WLS for Q_res and s^2
    let (beta_fe, _) = wls_fit(x, y, &w_fe)?;
    let q_res: f64 = (0..k)
        .map(|i| {
            let pred: f64 = x[i].iter().zip(beta_fe.iter()).map(|(a, b)| a * b).sum();
            let e = y[i] - pred;
            w_fe[i] * e * e
        })
        .sum();
    let df_q_res = k.saturating_sub(p);
    let p_q_res = if df_q_res > 0 {
        chi2_sf(q_res, df_q_res as f64)
    } else {
        f64::NAN
    };
    let s2 = if let Some((p_w, _)) = build_p_matrix(x, &w_fe) {
        let tr_p = trace_mat(&p_w);
        if tr_p > 0.0 && df_q_res > 0 {
            df_q_res as f64 / tr_p
        } else {
            0.0
        }
    } else {
        0.0
    };

    let (tau2, converged, phi) = if opts.model == MetaModel::Random {
        let (t2, conv) = if let Some(t2f) = opts.tau2_fixed {
            (t2f.max(0.0), true)
        } else if let Some(i2p) = opts.i2_fixed {
            let i2f = (i2p / 100.0).clamp(0.0, 0.999999);
            (if i2f > 0.0 { s2 * i2f / (1.0 - i2f) } else { 0.0 }, true)
        } else {
            estimate_tau2_reg(y, &v, x, opts.method, opts.max_iter, opts.tol)
        };
        (t2, conv, 1.0)
    } else if opts.multiplicative {
        let phi_v = if df_q_res > 0 {
            q_res / df_q_res as f64
        } else {
            1.0
        };
        (0.0, true, phi_v)
    } else {
        (0.0, true, 1.0)
    };

    let w_star: Vec<f64> = if opts.model == MetaModel::Random {
        v.iter().map(|&vi| 1.0 / (vi + tau2)).collect()
    } else {
        w_fe.iter().map(|&wi| wi / phi).collect()
    };

    let (beta, mut vcov) = wls_fit(x, y, &w_star)?;
    // Unadjusted (X' W* X)^{-1} before Knapp-Hartung scaling; for multiplicative FE,
    // phi cancels in h_j = (1/(phi*sigma_j^2)) x_j (phi*(X'WX)^{-1}) x_j', so store unscaled (X'WX)^{-1}.
    let vcov_unadj: Vec<Vec<f64>> = if opts.model != MetaModel::Random && opts.multiplicative {
        vcov.iter()
            .map(|row| row.iter().map(|&val| val / phi).collect())
            .collect()
    } else {
        vcov.clone()
    };

    let (seadj, seadj_type, use_t) = if opts.khartung && opts.model == MetaModel::Random && df_q_res > 0 {
        let q_kh: f64 = (0..k)
            .map(|i| {
                let pred: f64 = x[i].iter().zip(beta.iter()).map(|(a, b)| a * b).sum();
                let e = y[i] - pred;
                w_star[i] * e * e
            })
            .sum::<f64>()
            / df_q_res as f64;
        let mult = if opts.kh_truncated { q_kh.max(1.0) } else { q_kh };
        for row in &mut vcov {
            for val in row {
                *val *= mult;
            }
        }
        (
            Some(mult),
            Some(if opts.kh_truncated {
                "Truncated Knapp-Hartung".to_string()
            } else {
                "Knapp-Hartung".to_string()
            }),
            true,
        )
    } else {
        (None, None, opts.tdist && df_q_res > 0)
    };

    let se: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
    let crit = if use_t {
        t_inv_two_sided(1.0 - opts.level / 100.0, df_q_res as f64)
    } else {
        z_crit(opts.level)
    };
    let mut stats = Vec::with_capacity(p);
    let mut pvals = Vec::with_capacity(p);
    let mut ci_lb = Vec::with_capacity(p);
    let mut ci_ub = Vec::with_capacity(p);
    for j in 0..p {
        let st = beta[j] / se[j];
        let pv = if use_t {
            t_two_sided_p(st, df_q_res as f64)
        } else {
            2.0 * (1.0 - normal_cdf(st.abs()))
        };
        stats.push(st);
        pvals.push(pv);
        ci_lb.push(beta[j] - crit * se[j]);
        ci_ub.push(beta[j] + crit * se[j]);
    }

    let is_constant_only = !opts.noconstant && p == 1;
    let df_m = if opts.noconstant { p } else { p.saturating_sub(1) };
    let (chi2, f_stat, p_model) = if df_m > 0 {
        let idx: Vec<usize> = if opts.noconstant {
            (0..p).collect()
        } else {
            (0..(p - 1)).collect()
        };
        let bs: Vec<f64> = idx.iter().map(|&j| beta[j]).collect();
        let vs: Vec<Vec<f64>> = idx
            .iter()
            .map(|&r| idx.iter().map(|&c| vcov[r][c]).collect())
            .collect();
        let w = if let Ok(vi) = safe_invert(&vs) {
            let vib = mat_vec(&vi, &bs);
            bs.iter().zip(vib.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0)
        } else {
            f64::NAN
        };
        if use_t && df_q_res > 0 {
            let fval = w / df_m as f64;
            (None, Some(fval), f_sf(fval, df_m as f64, df_q_res as f64))
        } else {
            (Some(w), None, chi2_sf(w, df_m as f64))
        }
    } else {
        (Some(f64::NAN), None, f64::NAN)
    };

    let (i2_res, h2_res) = if opts.model == MetaModel::Random && tau2 + s2 > 0.0 {
        (100.0 * tau2 / (tau2 + s2), (tau2 + s2) / s2)
    } else {
        (0.0, 1.0)
    };

    // R^2 = (tau2_c - tau2) / tau2_c * 100%
    let r2 = if opts.model == MetaModel::Random && !is_constant_only && df_m > 0 {
        let ones_x = vec![vec![1.0]; k];
        let (t2_c, _) = estimate_tau2_reg(y, &v, &ones_x, opts.method, opts.max_iter, opts.tol);
        if t2_c > 0.0 {
            ((t2_c - tau2) / t2_c * 100.0).clamp(0.0, 100.0)
        } else {
            0.0
        }
    } else {
        f64::NAN
    };

    // Silence unused imports when mat_det/mat_mul/mat_t are used in other modules
    let _ = (mat_det, mat_mul, mat_t);

    Ok(MetaRegResult {
        n: k,
        p,
        df_m,
        df_r: df_q_res,
        model: opts.model,
        method: opts.method,
        multiplicative: opts.multiplicative,
        seadj_type,
        seadj,
        use_t,
        level: opts.level,
        b: beta,
        vcov,
        vcov_unadj,
        se,
        stats,
        pvals,
        ci_lb,
        ci_ub,
        col_names,
        tau2,
        phi,
        i2_res,
        h2_res,
        r2,
        q_res,
        df_q_res,
        p_q_res,
        chi2,
        f_stat,
        p_model,
        converged,
        is_constant_only,
        noconstant: opts.noconstant,
        sample_rows,
        y: y.to_vec(),
        se_obs: se_obs.to_vec(),
        x: x.to_vec(),
        moderators,
        eslabel,
        esvar,
        sevar,
    })
}
