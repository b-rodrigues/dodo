#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! `meta summarize` statistical core: RE/CE/FE/ICMA pooling, heterogeneity,
//! Knapp-Hartung SE adjustment, prediction & credibility intervals, transforms
//! (`eform`, `tanh`, `invftukey`, `efficacy`), subgroup, cumulative, and
//! leave-one-out analyses.

use std::f64::consts::FRAC_PI_2;

use crate::errors::rc_err;
use crate::regression::{chi2_sf, normal_cdf, t_inv_two_sided, t_two_sided_p};

use super::{z_crit, MetaMethod, MetaModel};

#[derive(Debug, Clone)]
pub struct PoolResult {
    pub k: usize,
    pub model: MetaModel,
    pub method: MetaMethod,
    pub theta: f64,
    pub se: f64,
    pub se_unadj: f64,
    pub ci_lb: f64,
    pub ci_ub: f64,
    pub tau2: f64,
    pub i2: f64,
    pub h2: f64,
    pub q: f64,
    pub df_q: usize,
    pub p_q: f64,
    pub stat: f64,
    pub is_t: bool,
    pub df_t: usize,
    pub p: f64,
    pub seadj: Option<f64>,
    pub seadj_type: Option<String>,
    pub pi_lb: Option<f64>,
    pub pi_ub: Option<f64>,
    pub credi_lb: Option<f64>,
    pub credi_ub: Option<f64>,
    pub weights: Vec<f64>,
    pub pct_weights: Vec<f64>,
    pub converged: bool,
}

#[derive(Debug, Clone)]
pub struct PoolOptions {
    pub model: MetaModel,
    pub method: MetaMethod,
    pub level: f64,
    pub khartung: bool,
    pub kh_truncated: bool,
    pub tdist: bool,
    pub tau2_fixed: Option<f64>,
    pub i2_fixed: Option<f64>,
    pub predinterval_level: Option<f64>,
    pub credinterval_level: Option<f64>,
    pub max_iter: usize,
    pub tol: f64,
    /// Optional binary 2x2 table `(a, b, c, d)` for Mantel-Haenszel / Peto.
    pub binary_2x2: Option<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)>,
    /// Binary effect-size type (`lnoratio`, `lnrratio`, `rdiff`, `lnorpeto`).
    pub estype: String,
    /// Optional ICMA weights `w* = n * A^2` (or `n` for bare-bones).
    pub icma_weights: Option<Vec<f64>>,
    /// Optional sampling variances (used for `Q`, `I2`, `H2`, and ICMA).
    pub is_psycorr: bool,
}

impl Default for PoolOptions {
    fn default() -> Self {
        Self {
            model: MetaModel::Random,
            method: MetaMethod::Reml,
            level: 95.0,
            khartung: false,
            kh_truncated: false,
            tdist: false,
            tau2_fixed: None,
            i2_fixed: None,
            predinterval_level: None,
            credinterval_level: None,
            max_iter: 100,
            tol: 1e-8,
            binary_2x2: None,
            estype: "Generic".to_string(),
            icma_weights: None,
            is_psycorr: false,
        }
    }
}

/// Core pooling function for a slice of valid `(es, se)` observations.
pub fn pool_studies(y: &[f64], se: &[f64], opts: &PoolOptions) -> Result<PoolResult, String> {
    let k = y.len();
    if k == 0 {
        return Err(rc_err(2000, "no observations"));
    }
    let v: Vec<f64> = se.iter().map(|s| s * s).collect();
    let w_iv: Vec<f64> = v.iter().map(|&vi| 1.0 / vi).collect();
    let sum_w: f64 = w_iv.iter().sum();
    let sum_w2: f64 = w_iv.iter().map(|&w| w * w).sum();
    let theta_iv: f64 = w_iv.iter().zip(y.iter()).map(|(w, yi)| w * yi).sum::<f64>() / sum_w;
    let q: f64 = w_iv
        .iter()
        .zip(y.iter())
        .map(|(w, yi)| w * (yi - theta_iv) * (yi - theta_iv))
        .sum();
    let df_q = k.saturating_sub(1);
    let p_q = if df_q > 0 { chi2_sf(q, df_q as f64) } else { f64::NAN };
    let s2 = if df_q > 0 {
        (df_q as f64) / (sum_w - sum_w2 / sum_w)
    } else {
        0.0
    };

    // Handle Mantel-Haenszel & Peto for CE/FE binary models
    if matches!(opts.model, MetaModel::Common | MetaModel::Fixed) {
        if opts.method == MetaMethod::Mhaenszel {
            if let Some((ref a, ref b, ref c, ref d)) = opts.binary_2x2 {
                return pool_mhaenszel(a, b, c, d, &opts.estype, q, df_q, p_q, opts);
            }
        }
        if opts.method == MetaMethod::Peto {
            if let Some((ref a, ref b, ref c, ref d)) = opts.binary_2x2 {
                return pool_peto(a, b, c, d, q, df_q, p_q, opts);
            }
        }
    }

    // Handle ICMA / bare-bones psychometric random-effects pooling
    if opts.method == MetaMethod::Icma && opts.model == MetaModel::Random {
        let w_star = opts
            .icma_weights
            .clone()
            .unwrap_or_else(|| vec![1.0; k]);
        let sum_ws: f64 = w_star.iter().sum();
        let theta: f64 = w_star.iter().zip(y.iter()).map(|(w, yi)| w * yi).sum::<f64>() / sum_ws;
        let var_rc = if k > 1 {
            (k as f64 / ((k - 1) as f64 * sum_ws))
                * w_star
                    .iter()
                    .zip(y.iter())
                    .map(|(w, yi)| w * (yi - theta) * (yi - theta))
                    .sum::<f64>()
        } else {
            0.0
        };
        let ave_v = w_star.iter().zip(v.iter()).map(|(w, vi)| w * vi).sum::<f64>() / sum_ws;
        let tau2 = (var_rc - ave_v).max(0.0);
        let i2 = if var_rc > 0.0 {
            100.0 * tau2 / var_rc
        } else {
            0.0
        };
        let h2 = if ave_v > 0.0 {
            (var_rc / ave_v).max(1.0)
        } else {
            1.0
        };
        let q_icma = if k > 1 { h2 * (k - 1) as f64 } else { 0.0 };
        let p_q_icma = if k > 1 { chi2_sf(q_icma, (k - 1) as f64) } else { f64::NAN };
        let se_theta = if k > 1 {
            (var_rc / k as f64).sqrt()
        } else {
            se[0]
        };
        let use_t = opts.tdist && k > 1;
        let crit = if use_t {
            t_inv_two_sided(1.0 - opts.level / 100.0, (k - 1) as f64)
        } else {
            z_crit(opts.level)
        };
        let stat = theta / se_theta;
        let p = if use_t {
            t_two_sided_p(stat, (k - 1) as f64)
        } else {
            2.0 * (1.0 - normal_cdf(stat.abs()))
        };
        let pct_weights: Vec<f64> = w_star.iter().map(|w| 100.0 * w / sum_ws).collect();
        let (credi_lb, credi_ub) = if let Some(cl) = opts.credinterval_level {
            if k > 1 {
                let tc = t_inv_two_sided(1.0 - cl / 100.0, (k - 1) as f64);
                let sd = tau2.sqrt();
                (Some(theta - tc * sd), Some(theta + tc * sd))
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };
        let (pi_lb, pi_ub) = if let Some(pl) = opts.predinterval_level {
            if k > 2 {
                let tp = t_inv_two_sided(1.0 - pl / 100.0, (k - 2) as f64);
                let hw = tp * (se_theta * se_theta + tau2).sqrt();
                (Some(theta - hw), Some(theta + hw))
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };
        return Ok(PoolResult {
            k,
            model: MetaModel::Random,
            method: MetaMethod::Icma,
            theta,
            se: se_theta,
            se_unadj: se_theta,
            ci_lb: theta - crit * se_theta,
            ci_ub: theta + crit * se_theta,
            tau2,
            i2,
            h2,
            q: q_icma,
            df_q,
            p_q: p_q_icma,
            stat,
            is_t: use_t,
            df_t: k.saturating_sub(1),
            p,
            seadj: None,
            seadj_type: None,
            pi_lb,
            pi_ub,
            credi_lb,
            credi_ub,
            weights: w_star,
            pct_weights,
            converged: true,
        });
    }

    // Standard RE / CE / FE inverse-variance pooling
    let (tau2, converged) = if opts.model != MetaModel::Random || k <= 1 {
        (0.0, true)
    } else if let Some(t2) = opts.tau2_fixed {
        (t2.max(0.0), true)
    } else if let Some(i2_pct) = opts.i2_fixed {
        let i2f = (i2_pct / 100.0).clamp(0.0, 0.999999);
        (if i2f > 0.0 { s2 * i2f / (1.0 - i2f) } else { 0.0 }, true)
    } else {
        estimate_tau2_uni(y, &v, opts.method, opts.max_iter, opts.tol)
    };

    let w_star: Vec<f64> = v.iter().map(|&vi| 1.0 / (vi + tau2)).collect();
    let sum_ws: f64 = w_star.iter().sum();
    let theta: f64 = w_star.iter().zip(y.iter()).map(|(w, yi)| w * yi).sum::<f64>() / sum_ws;
    let se_unadj = (1.0 / sum_ws).sqrt();

    let (se_final, seadj, seadj_type, use_t) = if opts.khartung && opts.model == MetaModel::Random && k > 1 {
        let q_kh = w_star
            .iter()
            .zip(y.iter())
            .map(|(w, yi)| w * (yi - theta) * (yi - theta))
            .sum::<f64>()
            / ((k - 1) as f64);
        let mult = if opts.kh_truncated { q_kh.max(1.0) } else { q_kh };
        (
            se_unadj * mult.sqrt(),
            Some(mult),
            Some(if opts.kh_truncated {
                "Truncated Knapp-Hartung".to_string()
            } else {
                "Knapp-Hartung".to_string()
            }),
            true,
        )
    } else {
        (se_unadj, None, None, opts.tdist && k > 1)
    };

    let (i2, h2) = if opts.model == MetaModel::Random && k > 1 {
        if tau2 + s2 > 0.0 {
            (100.0 * tau2 / (tau2 + s2), (tau2 + s2) / s2)
        } else {
            (0.0, 1.0)
        }
    } else if k > 1 {
        let i2v = if q > 0.0 {
            (100.0 * (q - df_q as f64) / q).max(0.0)
        } else {
            0.0
        };
        let h2v = (q / df_q as f64).max(1.0);
        (i2v, h2v)
    } else {
        (0.0, 1.0)
    };

    let df_t = k.saturating_sub(1);
    let crit = if use_t {
        t_inv_two_sided(1.0 - opts.level / 100.0, df_t as f64)
    } else {
        z_crit(opts.level)
    };
    let stat = theta / se_final;
    let p = if use_t {
        t_two_sided_p(stat, df_t as f64)
    } else {
        2.0 * (1.0 - normal_cdf(stat.abs()))
    };
    let pct_weights: Vec<f64> = w_star.iter().map(|w| 100.0 * w / sum_ws).collect();

    let (pi_lb, pi_ub) = if let Some(pl) = opts.predinterval_level {
        if opts.model == MetaModel::Random && k > 2 {
            let tp = t_inv_two_sided(1.0 - pl / 100.0, (k - 2) as f64);
            let hw = tp * (se_final * se_final + tau2).sqrt();
            (Some(theta - hw), Some(theta + hw))
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };

    let (credi_lb, credi_ub) = if let Some(cl) = opts.credinterval_level {
        if opts.model == MetaModel::Random && k > 1 {
            let tc = t_inv_two_sided(1.0 - cl / 100.0, (k - 1) as f64);
            let sd = tau2.sqrt();
            (Some(theta - tc * sd), Some(theta + tc * sd))
        } else {
            (None, None)
        }
    } else {
        (None, None)
    };

    Ok(PoolResult {
        k,
        model: opts.model,
        method: opts.method,
        theta,
        se: se_final,
        se_unadj,
        ci_lb: theta - crit * se_final,
        ci_ub: theta + crit * se_final,
        tau2,
        i2,
        h2,
        q,
        df_q,
        p_q,
        stat,
        is_t: use_t,
        df_t,
        p,
        seadj,
        seadj_type,
        pi_lb,
        pi_ub,
        credi_lb,
        credi_ub,
        weights: w_star,
        pct_weights,
        converged,
    })
}

/// Estimate univariate between-study variance `tau^2` (intercept-only).
pub fn estimate_tau2_uni(
    y: &[f64],
    v: &[f64],
    method: MetaMethod,
    max_iter: usize,
    tol: f64,
) -> (f64, bool) {
    let k = y.len();
    if k <= 1 {
        return (0.0, true);
    }
    let kf = k as f64;
    let w: Vec<f64> = v.iter().map(|&vi| 1.0 / vi).collect();
    let sum_w: f64 = w.iter().sum();
    let sum_w2: f64 = w.iter().map(|x| x * x).sum();
    let theta_iv: f64 = w.iter().zip(y.iter()).map(|(wi, yi)| wi * yi).sum::<f64>() / sum_w;
    let q: f64 = w
        .iter()
        .zip(y.iter())
        .map(|(wi, yi)| wi * (yi - theta_iv) * (yi - theta_iv))
        .sum();
    let ybar: f64 = y.iter().sum::<f64>() / kf;
    let vbar: f64 = v.iter().sum::<f64>() / kf;
    let tau2_he = (y.iter().map(|yi| (yi - ybar) * (yi - ybar)).sum::<f64>() / (kf - 1.0) - vbar)
        .max(0.0);

    match method {
        MetaMethod::Dlaird => {
            let denom = sum_w - sum_w2 / sum_w;
            let t2 = if denom > 0.0 {
                ((q - (kf - 1.0)) / denom).max(0.0)
            } else {
                0.0
            };
            (t2, true)
        }
        MetaMethod::Hedges => (tau2_he, true),
        MetaMethod::Hschmidt => {
            let t2 = ((q - kf) / sum_w).max(0.0);
            (t2, true)
        }
        MetaMethod::Sjonkman => {
            let tau0 = y.iter().map(|yi| (yi - ybar) * (yi - ybar)).sum::<f64>() / kf;
            if tau0 <= 0.0 {
                return (0.0, true);
            }
            let wsj: Vec<f64> = v.iter().map(|&vi| tau0 / (vi + tau0)).collect();
            let sw: f64 = wsj.iter().sum();
            let th: f64 = wsj.iter().zip(y.iter()).map(|(wi, yi)| wi * yi).sum::<f64>() / sw;
            let t2 = wsj
                .iter()
                .zip(y.iter())
                .map(|(wi, yi)| wi * (yi - th) * (yi - th))
                .sum::<f64>()
                / (kf - 1.0);
            (t2.max(0.0), true)
        }
        MetaMethod::Reml => {
            let mut t2 = tau2_he;
            let mut conv = false;
            for _ in 0..max_iter {
                let ws: Vec<f64> = v.iter().map(|&vi| 1.0 / (vi + t2)).collect();
                let sw: f64 = ws.iter().sum();
                let th: f64 = ws.iter().zip(y.iter()).map(|(wi, yi)| wi * yi).sum::<f64>() / sw;
                let num: f64 = ws
                    .iter()
                    .zip(y.iter())
                    .map(|(wi, yi)| wi * wi * (yi - th) * (yi - th))
                    .sum::<f64>()
                    - (sw - ws.iter().map(|x| x * x).sum::<f64>() / sw);
                let tr_p2: f64 = {
                    let sw2: f64 = ws.iter().map(|x| x * x).sum();
                    let sw3: f64 = ws.iter().map(|x| x * x * x).sum();
                    sw2 - 2.0 * sw3 / sw + (sw2 / sw) * (sw2 / sw)
                };
                if tr_p2 <= 1e-20 {
                    conv = true;
                    break;
                }
                let delta = num / tr_p2;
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
                let sw: f64 = ws.iter().sum();
                let th: f64 = ws.iter().zip(y.iter()).map(|(wi, yi)| wi * yi).sum::<f64>() / sw;
                let num: f64 = ws
                    .iter()
                    .zip(y.iter())
                    .map(|(wi, yi)| wi * wi * (yi - th) * (yi - th))
                    .sum::<f64>()
                    - sw;
                let den: f64 = ws.iter().map(|x| x * x).sum();
                if den <= 1e-20 {
                    conv = true;
                    break;
                }
                let t_new = (t2 + num / den).max(0.0);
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
                let sw: f64 = ws.iter().sum();
                let th: f64 = ws.iter().zip(y.iter()).map(|(wi, yi)| wi * yi).sum::<f64>() / sw;
                let q_star: f64 = ws
                    .iter()
                    .zip(y.iter())
                    .map(|(wi, yi)| wi * (yi - th) * (yi - th))
                    .sum();
                let delta = ((kf / (kf - 1.0)) * q_star - kf) / sw;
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

fn pool_mhaenszel(
    a: &[f64],
    b: &[f64],
    c: &[f64],
    d: &[f64],
    estype: &str,
    q: f64,
    df_q: usize,
    p_q: f64,
    opts: &PoolOptions,
) -> Result<PoolResult, String> {
    let k = a.len();
    let (theta, var, weights) = match estype {
        "rdiff" => {
            let mut num = 0.0;
            let mut den = 0.0;
            let mut vnum = 0.0;
            let mut ws = Vec::with_capacity(k);
            for i in 0..k {
                let n1 = a[i] + b[i];
                let n2 = c[i] + d[i];
                let nt = n1 + n2;
                let w = n1 * n2 / nt;
                ws.push(w);
                num += w * (a[i] / n1 - c[i] / n2);
                den += w;
                vnum += (a[i] * b[i] * n2 * n2 * n2 + c[i] * d[i] * n1 * n1 * n1)
                    / (n1 * n2 * nt * nt);
            }
            (num / den, vnum / (den * den), ws)
        }
        "lnrratio" => {
            let mut num = 0.0;
            let mut den = 0.0;
            let mut vnum = 0.0;
            let mut ws = Vec::with_capacity(k);
            for i in 0..k {
                let n1 = a[i] + b[i];
                let n2 = c[i] + d[i];
                let nt = n1 + n2;
                let r = a[i] * n2 / nt;
                let s = c[i] * n1 / nt;
                ws.push(s);
                num += r;
                den += s;
                vnum += (n1 * n2 * (a[i] + c[i]) - a[i] * c[i] * nt) / (nt * nt);
            }
            ((num / den).ln(), vnum / (num * den), ws)
        }
        _ => {
            // lnoratio (Robins, Breslow, and Greenland 1986)
            let mut sr = 0.0;
            let mut ss = 0.0;
            let mut spr = 0.0;
            let mut spsqr = 0.0;
            let mut sqs = 0.0;
            let mut ws = Vec::with_capacity(k);
            for i in 0..k {
                let nt = a[i] + b[i] + c[i] + d[i];
                let p = (a[i] + d[i]) / nt;
                let qv = (b[i] + c[i]) / nt;
                let r = a[i] * d[i] / nt;
                let s = b[i] * c[i] / nt;
                ws.push(s);
                sr += r;
                ss += s;
                spr += p * r;
                spsqr += p * s + qv * r;
                sqs += qv * s;
            }
            let var = spr / (2.0 * sr * sr) + spsqr / (2.0 * sr * ss) + sqs / (2.0 * ss * ss);
            ((sr / ss).ln(), var, ws)
        }
    };
    let se_final = var.max(0.0).sqrt();
    let sw: f64 = weights.iter().sum();
    let pct_weights: Vec<f64> = weights.iter().map(|w| 100.0 * w / sw).collect();
    let use_t = opts.tdist && k > 1;
    let crit = if use_t {
        t_inv_two_sided(1.0 - opts.level / 100.0, df_q as f64)
    } else {
        z_crit(opts.level)
    };
    let stat = theta / se_final;
    let p = if use_t {
        t_two_sided_p(stat, df_q as f64)
    } else {
        2.0 * (1.0 - normal_cdf(stat.abs()))
    };
    let i2 = if k > 1 && q > 0.0 {
        (100.0 * (q - df_q as f64) / q).max(0.0)
    } else {
        0.0
    };
    let h2 = if k > 1 { (q / df_q as f64).max(1.0) } else { 1.0 };
    Ok(PoolResult {
        k,
        model: opts.model,
        method: MetaMethod::Mhaenszel,
        theta,
        se: se_final,
        se_unadj: se_final,
        ci_lb: theta - crit * se_final,
        ci_ub: theta + crit * se_final,
        tau2: 0.0,
        i2,
        h2,
        q,
        df_q,
        p_q,
        stat,
        is_t: use_t,
        df_t: df_q,
        p,
        seadj: None,
        seadj_type: None,
        pi_lb: None,
        pi_ub: None,
        credi_lb: None,
        credi_ub: None,
        weights,
        pct_weights,
        converged: true,
    })
}

fn pool_peto(
    a: &[f64],
    b: &[f64],
    c: &[f64],
    d: &[f64],
    q: f64,
    df_q: usize,
    p_q: f64,
    opts: &PoolOptions,
) -> Result<PoolResult, String> {
    let k = a.len();
    let mut num = 0.0;
    let mut den = 0.0;
    let mut ws = Vec::with_capacity(k);
    for i in 0..k {
        let n1 = a[i] + b[i];
        let n2 = c[i] + d[i];
        let nt = n1 + n2;
        if nt <= 1.0 {
            ws.push(0.0);
            continue;
        }
        let ea = (a[i] + c[i]) * n1 / nt;
        let va = n1 * n2 * (a[i] + c[i]) * (b[i] + d[i]) / (nt * nt * (nt - 1.0));
        num += a[i] - ea;
        den += va;
        ws.push(va);
    }
    let theta = num / den;
    let se_final = (1.0 / den).sqrt();
    let pct_weights: Vec<f64> = ws.iter().map(|w| 100.0 * w / den).collect();
    let use_t = opts.tdist && k > 1;
    let crit = if use_t {
        t_inv_two_sided(1.0 - opts.level / 100.0, df_q as f64)
    } else {
        z_crit(opts.level)
    };
    let stat = theta / se_final;
    let p = if use_t {
        t_two_sided_p(stat, df_q as f64)
    } else {
        2.0 * (1.0 - normal_cdf(stat.abs()))
    };
    let i2 = if k > 1 && q > 0.0 {
        (100.0 * (q - df_q as f64) / q).max(0.0)
    } else {
        0.0
    };
    let h2 = if k > 1 { (q / df_q as f64).max(1.0) } else { 1.0 };
    Ok(PoolResult {
        k,
        model: opts.model,
        method: MetaMethod::Peto,
        theta,
        se: se_final,
        se_unadj: se_final,
        ci_lb: theta - crit * se_final,
        ci_ub: theta + crit * se_final,
        tau2: 0.0,
        i2,
        h2,
        q,
        df_q,
        p_q,
        stat,
        is_t: use_t,
        df_t: df_q,
        p,
        seadj: None,
        seadj_type: None,
        pi_lb: None,
        pi_ub: None,
        credi_lb: None,
        credi_ub: None,
        weights: ws,
        pct_weights,
        converged: true,
    })
}

/// Miller (1978) inverse Freeman-Tukey double-arcsine transformation (unclamped
/// for individual study bounds, matching Stata 19 `meta summarize, proportion`).
pub fn inv_ftukey_study(pft: f64, n_val: f64) -> f64 {
    if !pft.is_finite() || !n_val.is_finite() || n_val <= 0.0 {
        return f64::NAN;
    }
    let s = pft.sin();
    if s.abs() < 1e-12 {
        return 0.0;
    }
    let inner = s + (s - 1.0 / s) / n_val;
    let disc = (1.0 - inner * inner).max(0.0);
    let sign = if pft.cos() >= 0.0 { 1.0 } else { -1.0 };
    (0.5 * (1.0 - sign * disc.sqrt())).clamp(0.0, 1.0)
}

/// Miller (1978) inverse Freeman-Tukey double-arcsine transformation (clamped
/// at boundaries for overall pooled proportions per Stata 19 Eq. 6).
pub fn inv_ftukey(pft: f64, n_val: f64) -> f64 {
    if !pft.is_finite() || !n_val.is_finite() || n_val <= 0.0 {
        return f64::NAN;
    }
    let lo = (1.0 / (n_val + 1.0)).sqrt().asin();
    let hi = (n_val / (n_val + 1.0)).sqrt().asin() + FRAC_PI_2;
    if pft < lo {
        return 0.0;
    }
    if pft > hi {
        return 1.0;
    }
    inv_ftukey_study(pft, n_val)
}

/// Compute effective sample size `n_theta` for `invftukey` overall back-transform.
pub fn inv_ftukey_n(ns: &[f64], mode: &str, se_theta: f64) -> f64 {
    match mode {
        "ivariance" | "invvariance" => {
            if se_theta.is_finite() && se_theta > 0.0 {
                1.0 / (se_theta * se_theta)
            } else {
                1.0
            }
        }
        "arithmetic" | "amean" => {
            let valid: Vec<f64> = ns.iter().copied().filter(|&x| x.is_finite() && x > 0.0).collect();
            if valid.is_empty() { 1.0 } else { valid.iter().sum::<f64>() / valid.len() as f64 }
        }
        "geometric" | "gmean" => {
            let valid: Vec<f64> = ns.iter().copied().filter(|&x| x.is_finite() && x > 0.0).collect();
            if valid.is_empty() {
                1.0
            } else {
                (valid.iter().map(|x| x.ln()).sum::<f64>() / valid.len() as f64).exp()
            }
        }
        _ => {
            // harmonic mean (default)
            let valid: Vec<f64> = ns.iter().copied().filter(|&x| x.is_finite() && x > 0.0).collect();
            if valid.is_empty() {
                1.0
            } else {
                valid.len() as f64 / valid.iter().map(|x| 1.0 / x).sum::<f64>()
            }
        }
    }
}

/// Wilson score confidence interval for a single binomial proportion `k / n`.
pub fn wilson_ci(e: f64, n: f64, level: f64) -> (f64, f64) {
    let z = z_crit(level);
    let z2 = z * z;
    let p = e / n;
    let denom = 1.0 + z2 / n;
    let center = (p + z2 / (2.0 * n)) / denom;
    let half = (z / denom) * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt();
    ((center - half).clamp(0.0, 1.0), (center + half).clamp(0.0, 1.0))
}

#[derive(Debug, Clone)]
pub struct TransformSpec {
    pub label: String,
    pub display_fn: String,
    pub kind: TransformKind,
    pub invftukey_n_mode: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TransformKind {
    Exp,
    Tanh,
    InvFtukey,
    Efficacy,
    InvLogit,
}

impl TransformSpec {
    pub fn apply(&self, x: f64, n_val: f64) -> f64 {
        match self.kind {
            TransformKind::Exp => x.exp(),
            TransformKind::Tanh => x.tanh(),
            TransformKind::InvFtukey => inv_ftukey(x, n_val),
            TransformKind::Efficacy => 1.0 - x.exp(),
            TransformKind::InvLogit => 1.0 / (1.0 + (-x).exp()),
        }
    }
    pub fn apply_study(&self, x: f64, n_i: f64) -> f64 {
        match self.kind {
            TransformKind::InvFtukey => inv_ftukey_study(x, n_i),
            _ => self.apply(x, n_i),
        }
    }
    pub fn apply_ci(&self, lo: f64, hi: f64, n_val: f64) -> (f64, f64) {
        let a = self.apply(lo, n_val);
        let b = self.apply(hi, n_val);
        if a.is_finite() && b.is_finite() && a > b {
            (b, a)
        } else {
            (a, b)
        }
    }
    pub fn apply_ci_study(&self, lo: f64, hi: f64, n_i: f64) -> (f64, f64) {
        let a = self.apply_study(lo, n_i);
        let b = self.apply_study(hi, n_i);
        if a.is_finite() && b.is_finite() && a > b {
            (b, a)
        } else {
            (a, b)
        }
    }
    pub fn parse(spec: &str, invftukey_n_mode: &str) -> Result<Self, String> {
        let s = spec.trim();
        let (lbl_opt, fn_raw) = if let Some((l, r)) = s.split_once(':') {
            (Some(l.trim().to_string()), r.trim())
        } else {
            (None, s)
        };
        let (fn_main, fn_opts) = fn_raw.split_once(',').unwrap_or((fn_raw, ""));
        let fl = fn_main.trim().to_ascii_lowercase();
        let n_mode = if fn_opts.trim().is_empty() {
            invftukey_n_mode.to_string()
        } else {
            fn_opts.trim().to_ascii_lowercase()
        };
        let (kind, def_lbl, disp_fn) = match fl.as_str() {
            "exp" => (TransformKind::Exp, "exp(ES)", "exp"),
            "or" => (TransformKind::Exp, "Odds ratio", "exp"),
            "rr" => (TransformKind::Exp, "Risk ratio", "exp"),
            "irr" => (TransformKind::Exp, "IRR", "exp"),
            "hr" => (TransformKind::Exp, "Hazard ratio", "exp"),
            "tanh" | "corr" | "correlation" => (TransformKind::Tanh, "Correlation", "tanh"),
            "invftukey" | "proportion" | "prop" => (TransformKind::InvFtukey, "Proportion", "invftukey"),
            "efficacy" => (TransformKind::Efficacy, "Efficacy", "1 - exp"),
            "invlogit" => (TransformKind::InvLogit, "Proportion", "invlogit"),
            other => return Err(rc_err(198, format!("unknown transform() function: {other}"))),
        };
        Ok(Self {
            label: lbl_opt.unwrap_or_else(|| def_lbl.to_string()),
            display_fn: disp_fn.to_string(),
            kind,
            invftukey_n_mode: n_mode,
        })
    }
}
