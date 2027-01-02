#![allow(clippy::needless_range_loop)]
//! Tier D `[ST]` interval-censored & multiple-event survival models:
//! - `stintreg`: interval-censored parametric survival regression (6 `StDist` distributions)
//! - `stintcox`: Zeng–Mao–Lin (2016) EM semiparametric interval-censored Cox PH
//! - `stmgintcox`: marginal multi-event interval-censored Cox PH with cluster sandwich VCE
//! - Turnbull NPMLE for `stintphplot` / `stintcoxnp`

use std::collections::BTreeMap;

use crate::regression::{chi2_sf, invert_matrix, solve_linear_system};
use crate::st::{eval_dist, StDist};

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StintregMeta {
    pub t_l_var: String,
    pub t_u_var: String,
    pub dist: StDist,
    pub aft: bool,
    pub term_names: Vec<String>,
    pub anc1_names: Vec<String>,
    pub anc2_names: Vec<String>,
    pub strata_vars: Vec<String>,
    pub has_const: bool,
    pub params: Vec<f64>,
    pub param_names: Vec<String>,
    pub v_mat: Vec<Vec<f64>>,
    pub n_obs: usize,
    pub n_unc: usize,
    pub n_lc: usize,
    pub n_rc: usize,
    pub n_int: usize,
    pub log_lik: f64,
    pub ll_0: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub k_main: usize,
    pub k_anc1: usize,
    pub k_anc2: usize,
    pub nohr: bool,
    pub sample_mask: Vec<bool>,
    pub mean_x: Vec<f64>,
    pub t_min: f64,
    pub t_max: f64,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StintcoxMeta {
    pub t_l_var: Option<String>,
    pub t_u_var: Option<String>,
    pub id_var: Option<String>,
    pub time_var: Option<String>,
    pub status_var: Option<String>,
    pub strata_vars: Vec<String>,
    pub tvc_vars: Vec<String>,
    pub tvc_names: Vec<String>,
    pub tvc_labels: Vec<String>,
    pub tv_vars: Vec<String>,
    pub texp: Option<String>,
    pub term_names: Vec<String>,
    pub term_labels: Vec<String>,
    pub k_main: usize,
    pub k_tvc: usize,
    pub beta: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub jump_times: Vec<f64>,
    pub base_haz: Vec<f64>,
    pub base_surv: Vec<f64>,
    pub n_obs: usize,
    pub n_sub: usize,
    pub n_unc: usize,
    pub n_lc: usize,
    pub n_rc: usize,
    pub n_int: usize,
    pub log_lik: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub tvc_test_is_lr: bool,
    pub tvc_test_chi2: Option<f64>,
    pub tvc_test_df: usize,
    pub tvc_test_p: Option<f64>,
    pub full_intervals: bool,
    pub favorspeed: bool,
    pub vce_kind: String,
    pub nohr: bool,
    pub sample_mask: Vec<bool>,
    pub mean_x: Vec<f64>,
    /// Time-specific means of main covariates at each jump time (for `stcurve, attmeans`).
    pub time_specific_means: Vec<Vec<f64>>,
    /// Per-row predictions in original dataset order (`f64::NAN` outside sample).
    pub pred_bs_l: Vec<f64>,
    pub pred_bs_u: Vec<f64>,
    pub pred_mgale: Vec<f64>,
    pub pred_xb: Vec<f64>,
    #[serde(skip)]
    pub cache: Option<StintcoxCache>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StmgintcoxMeta {
    pub id_var: String,
    pub event_var: String,
    pub event_levels: Vec<f64>,
    pub event_labels: Vec<String>,
    pub eq_term_names: Vec<Vec<String>>,
    pub eq_term_labels: Vec<Vec<String>>,
    pub eq_k_main: Vec<usize>,
    pub eq_k_tvc: Vec<usize>,
    pub tvc_vars: Vec<String>,
    pub tv_vars: Vec<String>,
    pub texp: Option<String>,
    pub tvc_test_all: Option<(f64, usize, f64)>,
    pub tvc_test_each: Vec<(f64, usize, f64)>,
    pub param_names: Vec<String>,
    pub beta: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub jump_times: Vec<Vec<f64>>,
    pub base_haz: Vec<Vec<f64>>,
    pub base_surv: Vec<Vec<f64>>,
    pub event_counts: Vec<(usize, usize, usize, usize, usize)>, // (n_obs, unc, lc, rc, int)
    pub n_obs: usize,
    pub n_sub: usize,
    pub n_unc: usize,
    pub n_lc: usize,
    pub n_rc: usize,
    pub n_int: usize,
    pub log_lik: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub nohr: bool,
    pub sample_mask: Vec<bool>,
    pub pred_bs_l: Vec<f64>,
    pub pred_bs_u: Vec<f64>,
    pub pred_mgale: Vec<f64>,
}

// ---------------------------------------------------------------------------
// Interval-censored parametric MLE (`stintreg`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CensKind {
    Uncensored,
    Left,
    Right,
    Interval,
}

#[derive(Debug, Clone)]
pub struct IcParamObs {
    #[allow(dead_code)]
    pub row_idx: usize,
    pub kind: CensKind,
    pub t_l: f64,
    pub t_u: f64,
    pub w: f64,
    pub x: Vec<f64>,
    pub a1: Vec<f64>,
    pub a2: Vec<f64>,
}

pub fn stintreg_loglik(
    obs: &[IcParamObs],
    dist: StDist,
    aft: bool,
    k_main: usize,
    k_anc1: usize,
    k_anc2: usize,
    params: &[f64],
) -> f64 {
    let dot = |v: &[f64], p: &[f64]| v.iter().zip(p.iter()).map(|(a, b)| a * b).sum::<f64>();
    let beta = &params[..k_main];
    let a1p = &params[k_main..k_main + k_anc1];
    let a2p = &params[k_main + k_anc1..k_main + k_anc1 + k_anc2];
    let mut ll = 0.0_f64;
    for o in obs {
        let eta = dot(&o.x, beta);
        let a1 = if k_anc1 > 0 { dot(&o.a1, a1p) } else { 0.0 };
        let a2 = if k_anc2 > 0 { dot(&o.a2, a2p) } else { 0.0 };
        let c = match o.kind {
            CensKind::Uncensored => {
                let (lnh, _, lns) = eval_dist(dist, aft, o.t_l, eta, a1, a2);
                lnh + lns + o.t_l.max(1e-30).ln()
            }
            CensKind::Left => {
                let (_, big_h_u, _) = eval_dist(dist, aft, o.t_u, eta, a1, a2);
                let s_u = (-big_h_u).exp().clamp(0.0, 1.0 - 1e-15);
                (1.0 - s_u).max(1e-300).ln()
            }
            CensKind::Right => {
                let (_, big_h_l, _) = eval_dist(dist, aft, o.t_l, eta, a1, a2);
                -big_h_l
            }
            CensKind::Interval => {
                let (_, big_h_l, _) = eval_dist(dist, aft, o.t_l, eta, a1, a2);
                let (_, big_h_u, _) = eval_dist(dist, aft, o.t_u, eta, a1, a2);
                let diff = (-big_h_l).exp() - (-big_h_u).exp();
                diff.max(1e-300).ln()
            }
        };
        if !c.is_finite() {
            return -1e30;
        }
        ll += o.w * c;
    }
    ll
}

fn bfgs_maximize(f: impl Fn(&[f64]) -> f64, init: &[f64], max_iter: usize) -> (Vec<f64>, f64) {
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
    let mut inv_h = vec![vec![0.0_f64; p]; p];
    for j in 0..p {
        inv_h[j][j] = 1.0;
    }
    for _ in 0..max_iter {
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-9 {
            break;
        }
        let mut d = vec![0.0_f64; p];
        for j in 0..p {
            for k in 0..p {
                d[j] += inv_h[j][k] * g[k];
            }
        }
        let dir: f64 = g.iter().zip(d.iter()).map(|(a, b)| a * b).sum();
        if dir <= 0.0 || !dir.is_finite() {
            inv_h = vec![vec![0.0_f64; p]; p];
            for j in 0..p {
                inv_h[j][j] = 1.0;
            }
            d = g.clone();
        }
        let max_d = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = if max_d > 5.0 { 5.0 / max_d } else { 1.0 };
        let mut x_new = x.clone();
        let mut f_new = fx;
        let mut ok = false;
        for _ in 0..30 {
            for j in 0..p {
                x_new[j] = (x[j] + alpha * d[j]).clamp(-60.0, 60.0);
            }
            f_new = f(&x_new);
            if f_new.is_finite() && f_new > fx + 1e-12 * alpha * dir.max(0.0) {
                ok = true;
                break;
            }
            alpha *= 0.5;
        }
        if !ok {
            break;
        }
        let g_new = grad(&x_new);
        let s: Vec<f64> = x_new.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = g.iter().zip(g_new.iter()).map(|(a, b)| a - b).collect();
        let sy: f64 = s.iter().zip(y.iter()).map(|(a, b)| a * b).sum();
        if sy > 1e-12 {
            let rho = 1.0 / sy;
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
        x = x_new;
        fx = f_new;
        g = g_new;
        if s.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-8 {
            break;
        }
    }
    (x, fx)
}

fn neg_hess(f: impl Fn(&[f64]) -> f64, x: &[f64]) -> Vec<Vec<f64>> {
    let p = x.len();
    let f0 = f(x);
    let mut h = vec![vec![0.0_f64; p]; p];
    let step: Vec<f64> = x
        .iter()
        .map(|&v| (1e-5_f64 * v.abs().max(1.0)).min(1e-4))
        .collect();
    for j in 0..p {
        let mut xp = x.to_vec();
        let mut xm = x.to_vec();
        xp[j] += step[j];
        xm[j] -= step[j];
        h[j][j] = -(f(&xp) - 2.0 * f0 + f(&xm)) / (step[j] * step[j]);
        for k in (j + 1)..p {
            let mut xpp = x.to_vec();
            let mut xpm = x.to_vec();
            let mut xmp = x.to_vec();
            let mut xmm = x.to_vec();
            xpp[j] += step[j];
            xpp[k] += step[k];
            xpm[j] += step[j];
            xpm[k] -= step[k];
            xmp[j] -= step[j];
            xmp[k] += step[k];
            xmm[j] -= step[j];
            xmm[k] -= step[k];
            let v = -(f(&xpp) - f(&xpm) - f(&xmp) + f(&xmm)) / (4.0 * step[j] * step[k]);
            h[j][k] = v;
            h[k][j] = v;
        }
    }
    h
}

#[allow(clippy::type_complexity)]
pub fn fit_stintreg(
    obs: &[IcParamObs],
    dist: StDist,
    aft: bool,
    k_main: usize,
    k_anc1: usize,
    k_anc2: usize,
    has_cons: bool,
) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, f64, f64, f64), String> {
    let np = k_main + k_anc1 + k_anc2;
    let mut init = vec![0.0_f64; np];
    // Rough scale estimate from median finite midpoint
    let mut mids: Vec<f64> = obs
        .iter()
        .map(|o| match o.kind {
            CensKind::Uncensored => o.t_l,
            CensKind::Left => 0.5 * o.t_u,
            CensKind::Right => o.t_l,
            CensKind::Interval => 0.5 * (o.t_l + o.t_u),
        })
        .filter(|v| v.is_finite() && *v > 0.0)
        .collect();
    mids.sort_by(|a, b| a.total_cmp(b));
    let med = mids.get(mids.len() / 2).copied().unwrap_or(1.0).max(1e-3);
    if has_cons && k_main > 0 {
        init[k_main - 1] = if aft { med.ln() } else { -med.ln() };
    }
    if k_anc2 > 0 {
        init[np - 1] = 1.0; // kappa init for ggamma
    }
    let ll_fn = |p: &[f64]| stintreg_loglik(obs, dist, aft, k_main, k_anc1, k_anc2, p);
    let (p1, _) = bfgs_maximize(ll_fn, &init, 200);
    let (params, ll) = bfgs_maximize(ll_fn, &p1, 200);

    // Null model for LR chi2
    let k_slope = if has_cons && k_main > 0 { k_main - 1 } else { k_main };
    let null_fn = |q: &[f64]| -> f64 {
        let mut full = vec![0.0_f64; np];
        let mut qi = 0usize;
        if has_cons && k_main > 0 {
            full[k_main - 1] = q[qi];
            qi += 1;
        }
        for j in 0..k_anc1 + k_anc2 {
            full[k_main + j] = q[qi];
            qi += 1;
        }
        ll_fn(&full)
    };
    let mut qi = Vec::new();
    if has_cons && k_main > 0 {
        qi.push(params[k_main - 1]);
    }
    qi.extend_from_slice(&params[k_main..]);
    let (_, ll_0) = bfgs_maximize(null_fn, &qi, 120);

    let mut hm = neg_hess(ll_fn, &params);
    for j in 0..np {
        if !hm[j][j].is_finite() || hm[j][j] < 1e-10 {
            hm[j][j] = 1e-8;
        }
    }
    let v_mat = invert_matrix(&hm).unwrap_or_else(|_| vec![vec![0.0; np]; np]);
    let chi2 = (2.0 * (ll - ll_0)).max(0.0);
    let p_chi2 = if k_slope > 0 {
        chi2_sf(chi2, k_slope as f64)
    } else {
        f64::NAN
    };
    Ok((params, v_mat, ll, ll_0, chi2, p_chi2))
}

// ---------------------------------------------------------------------------
// Zeng–Mao–Lin (2016) EM for interval-censored Cox PH (`stintcox`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum StintcoxVceKind {
    Opg,
    Oim,
    Robust,
}

#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum StintcoxStepsize {
    Adaptive,
    Fixed(f64),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum TvcImputeMethod {
    NearLeft,
    NearRight,
    Nearest,
    First,
}

#[derive(Debug, Clone)]
pub struct StintcoxOpts {
    pub full_intervals: bool,
    pub favorspeed: bool,
    pub em_tol: f64,
    pub em_ltol: f64,
    pub em_max_iter: usize,
    pub vce_kind: StintcoxVceKind,
    pub vce_tol: f64,
    pub vce_stepsize: StintcoxStepsize,
    pub texp: Option<String>,
    pub tvc_count: usize,
    pub impute: TvcImputeMethod,
}

impl StintcoxOpts {
    pub fn favoraccuracy() -> Self {
        Self {
            full_intervals: false,
            favorspeed: false,
            em_tol: 1e-6,
            em_ltol: 1e-7,
            em_max_iter: 2000,
            vce_kind: StintcoxVceKind::Opg,
            vce_tol: 1e-6,
            vce_stepsize: StintcoxStepsize::Adaptive,
            texp: None,
            tvc_count: 0,
            impute: TvcImputeMethod::NearLeft,
        }
    }

    pub fn favorspeed() -> Self {
        Self {
            full_intervals: false,
            favorspeed: true,
            em_tol: 1e-4,
            em_ltol: 1e-4,
            em_max_iter: 500,
            vce_kind: StintcoxVceKind::Opg,
            vce_tol: 1e-4,
            vce_stepsize: StintcoxStepsize::Fixed(5.0),
            texp: None,
            tvc_count: 0,
            impute: TvcImputeMethod::NearLeft,
        }
    }
}

/// Evaluate a `texp(...)` function of analysis time `t` (default `g(t) = t`).
pub fn eval_texp(expr: Option<&str>, t: f64) -> f64 {
    let Some(raw) = expr else {
        return t;
    };
    let s = raw.trim().replace(' ', "").to_ascii_lowercase();
    if s.is_empty() || s == "_t" || s == "t" {
        return t;
    }
    if let Some(rest) = s.strip_prefix("_t/").or_else(|| s.strip_prefix("t/")) {
        if let Ok(d) = rest.parse::<f64>() {
            if d.abs() > 0.0 {
                return t / d;
            }
        }
    }
    if let Some(rest) = s.strip_prefix("_t*").or_else(|| s.strip_prefix("t*")) {
        if let Ok(m) = rest.parse::<f64>() {
            return t * m;
        }
    }
    if s == "ln(_t)" || s == "log(_t)" || s == "ln(t)" || s == "log(t)" {
        return t.max(1e-30).ln();
    }
    if s == "sqrt(_t)" || s == "sqrt(t)" {
        return t.max(0.0).sqrt();
    }
    if let Some(rest) = s.strip_prefix("_t^").or_else(|| s.strip_prefix("t^")) {
        if let Ok(pw) = rest.parse::<f64>() {
            return t.max(0.0).powf(pw);
        }
    }
    if let Some(inner) = s
        .strip_prefix("ln(")
        .or_else(|| s.strip_prefix("log("))
        .and_then(|x| x.strip_suffix(')'))
    {
        if inner == "_t+1" || inner == "t+1" || inner == "1+_t" || inner == "1+t" {
            return (t + 1.0).max(1e-30).ln();
        }
    }
    t
}

#[derive(Debug, Clone)]
pub struct IcCoxObs {
    pub row_idx: usize,
    pub id_key: String,
    pub kind: CensKind,
    pub t_l: f64,
    pub t_u: f64,
    /// Baseline covariate vector (main terms + optionally base values of tvc terms).
    pub x: Vec<f64>,
    /// Optional `tvc()` covariate vector (interacted with `g(t_k)`).
    pub x_tvc: Vec<f64>,
    /// Optional multiple-record trajectory `(time, main_x)` sorted by time for TVC imputation.
    pub tv_records: Vec<(f64, Vec<f64>)>,
    /// Optional multiple-record trajectory `(time, tvc_x)` sorted by time for `tvc()` imputation.
    pub tv_tvc_records: Vec<(f64, Vec<f64>)>,
}

impl IcCoxObs {
    pub fn simple(row_idx: usize, id_key: String, kind: CensKind, t_l: f64, t_u: f64, x: Vec<f64>) -> Self {
        Self {
            row_idx,
            id_key,
            kind,
            t_l,
            t_u,
            x,
            x_tvc: Vec::new(),
            tv_records: Vec::new(),
            tv_tvc_records: Vec::new(),
        }
    }
}

fn impute_at_time(records: &[(f64, Vec<f64>)], t: f64, method: TvcImputeMethod) -> &[f64] {
    if records.is_empty() {
        return &[];
    }
    match method {
        TvcImputeMethod::First => &records[0].1,
        TvcImputeMethod::NearLeft => {
            if let Some(pos) = records.iter().rposition(|(rt, _)| *rt <= t + 1e-12) {
                &records[pos].1
            } else {
                &records[0].1
            }
        }
        TvcImputeMethod::NearRight => {
            if let Some(pos) = records.iter().position(|(rt, _)| *rt >= t - 1e-12) {
                &records[pos].1
            } else {
                &records[records.len() - 1].1
            }
        }
        TvcImputeMethod::Nearest => {
            let mut best = 0usize;
            let mut best_d = (records[0].0 - t).abs();
            for (idx, (rt, _)) in records.iter().enumerate().skip(1) {
                let d = (rt - t).abs();
                if d < best_d {
                    best_d = d;
                    best = idx;
                }
            }
            &records[best].1
        }
    }
}

/// Construct Turnbull maximal intersection intervals `(p_k, q_k]` (or full endpoint grid).
pub fn build_turnbull_intervals(obs: &[IcCoxObs], full: bool) -> Vec<(f64, f64)> {
    if full {
        let mut pts = Vec::new();
        for o in obs {
            if o.t_l.is_finite() && o.t_l > 0.0 {
                pts.push(o.t_l);
            }
            if o.t_u.is_finite() && o.t_u > 0.0 {
                pts.push(o.t_u);
            }
        }
        pts.sort_by(|a, b| a.total_cmp(b));
        pts.dedup_by(|a, b| (*a - *b).abs() <= 1e-10);
        return pts.into_iter().map(|t| (t, t)).collect();
    }
    // 3-code half-open Turnbull maximal intersections:
    //   0 = closed left  (Uncensored `[t, t]`)
    //   1 = closed right (Uncensored / Left / Interval)
    //   2 = open left    (Left `(0, t_u]`, Right `(t_l, inf)`, Interval `(t_l, t_u]`)
    // Sorted by `(t, code)` so closed right `1` comes before open left `2`.
    let mut events: Vec<(f64, u8)> = Vec::new();
    for o in obs {
        match o.kind {
            CensKind::Uncensored => {
                events.push((o.t_l, 0));
                events.push((o.t_l, 1));
            }
            CensKind::Left => {
                events.push((0.0, 2));
                events.push((o.t_u, 1));
            }
            CensKind::Right => {
                events.push((o.t_l, 2));
            }
            CensKind::Interval => {
                events.push((o.t_l, 2));
                events.push((o.t_u, 1));
            }
        }
    }
    events.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut out = Vec::new();
    let mut prev_l: Option<f64> = None;
    for &(t, kind) in &events {
        if kind == 0 || kind == 2 {
            prev_l = Some(t);
        } else if let Some(l) = prev_l {
            if t >= l - 1e-12 {
                out.push((l, t));
            }
            prev_l = None;
        }
    }
    out.dedup_by(|a, b| (a.0 - b.0).abs() <= 1e-10 && (a.1 - b.1).abs() <= 1e-10);
    out
}

/// Precomputed design & risk-set representation for fast EM and profile-likelihood VCE replay.
#[derive(Debug, Clone)]
pub struct StintcoxCache {
    pub n: usize,
    pub m: usize,
    pub p: usize,
    pub const_cov: bool,
    pub jump_t: Vec<f64>,
    pub kinds: Vec<u8>, // 0=Uncensored, 1=Left, 2=Right, 3=Interval
    pub t_l: Vec<f64>,
    pub t_u: Vec<f64>,
    pub unc_k: Vec<usize>,
    pub in_int: Vec<Vec<usize>>,
    pub at_risk_idx: Vec<Vec<usize>>,
    /// Standardized covariates: length `n * p` if `const_cov`, else `n * m * p` (indexed `(i * m + k) * p + j`).
    pub x_std: Vec<f64>,
    pub x_mean: Vec<f64>,
    pub x_sd: Vec<f64>,
    pub beta_std: Vec<f64>,
    pub h_std: Vec<f64>,
    pub ll: f64,
    pub favorspeed: bool,
}

impl StintcoxCache {
    #[inline]
    fn x_row(&self, i: usize, k: usize) -> &[f64] {
        let p = self.p;
        if self.const_cov {
            let s = i * p;
            &self.x_std[s..s + p]
        } else {
            let s = (i * self.m + k) * p;
            &self.x_std[s..s + p]
        }
    }

    /// Evaluate exact interval-censored Cox log-likelihood given standardized `beta` and `h`.
    fn eval_ll(&self, h: &[f64], beta: &[f64], obs_ll: &mut [f64]) -> f64 {
        let mut ll = 0.0_f64;
        for i in 0..self.n {
            let er_const = if self.const_cov {
                let xr = self.x_row(i, 0);
                xr.iter()
                    .zip(beta.iter())
                    .map(|(a, b)| a * b)
                    .sum::<f64>()
                    .clamp(-40.0, 40.0)
                    .exp()
            } else {
                1.0
            };
            let mut h_l = 0.0_f64;
            let mut h_u = 0.0_f64;
            let tl = self.t_l[i];
            let tu = self.t_u[i];
            let kind = self.kinds[i];
            for k in 0..self.m {
                let tk = self.jump_t[k];
                let need_l = tl.is_finite() && tk <= tl + 1e-12 && kind != 1;
                let need_u = tu.is_finite() && tk <= tu + 1e-12;
                if !need_l && !need_u {
                    break;
                }
                let contrib = if self.const_cov {
                    h[k] * er_const
                } else {
                    let xr = self.x_row(i, k);
                    let eta: f64 = xr
                        .iter()
                        .zip(beta.iter())
                        .map(|(a, b)| a * b)
                        .sum::<f64>()
                        .clamp(-40.0, 40.0);
                    h[k] * eta.exp()
                };
                if need_l {
                    h_l += contrib;
                }
                if need_u {
                    h_u += contrib;
                }
            }
            let c = match kind {
                2 => -h_l,
                1 => (1.0 - (-h_u).exp()).max(1e-300).ln(),
                3 => ((-h_l).exp() - (-h_u).exp()).max(1e-300).ln(),
                _ => {
                    let uk = self.unc_k[i];
                    let er_u = if self.const_cov {
                        er_const
                    } else {
                        let xr = self.x_row(i, uk);
                        xr.iter()
                            .zip(beta.iter())
                            .map(|(a, b)| a * b)
                            .sum::<f64>()
                            .clamp(-40.0, 40.0)
                            .exp()
                    };
                    let hk = h[uk];
                    (hk * er_u).max(1e-300).ln() - h_l
                }
            };
            obs_ll[i] = c;
            ll += c;
        }
        ll
    }

    /// Run Zeng–Mao–Lin EM holding standardized `beta` fixed.
    fn em_fixed_beta(
        &self,
        beta: &[f64],
        h_init: &[f64],
        ltol: f64,
        max_iter: usize,
        obs_ll_out: &mut [f64],
    ) -> (Vec<f64>, f64) {
        let m = self.m;
        let n = self.n;
        let p = self.p;
        // Precompute exp(x_{ik} * beta)
        let er_const: Vec<f64> = if self.const_cov {
            (0..n)
                .map(|i| {
                    let xr = self.x_row(i, 0);
                    xr.iter()
                        .zip(beta.iter())
                        .map(|(a, b)| a * b)
                        .sum::<f64>()
                        .clamp(-40.0, 40.0)
                        .exp()
                })
                .collect()
        } else {
            Vec::new()
        };
        let er_tv: Vec<f64> = if !self.const_cov {
            let mut v = Vec::with_capacity(n * m);
            for i in 0..n {
                for k in 0..m {
                    let xr = self.x_row(i, k);
                    let eta: f64 = xr
                        .iter()
                        .zip(beta.iter())
                        .map(|(a, b)| a * b)
                        .sum::<f64>()
                        .clamp(-40.0, 40.0);
                    v.push(eta.exp());
                }
            }
            v
        } else {
            Vec::new()
        };
        let mut h = h_init.to_vec();
        let mut denom = vec![0.0_f64; m];
        for k in 0..m {
            let mut s = 0.0_f64;
            for &i in &self.at_risk_idx[k] {
                s += if self.const_cov {
                    er_const[i]
                } else {
                    er_tv[i * m + k]
                };
            }
            denom[k] = s.max(1e-30);
        }
        let mut num = vec![0.0_f64; m];
        let mut prev_ll = self.eval_ll(&h, beta, obs_ll_out);
        for _ in 0..max_iter {
            num.fill(0.0);
            for i in 0..n {
                match self.kinds[i] {
                    2 => continue,
                    0 => {
                        num[self.unc_k[i]] += 1.0;
                    }
                    _ => {
                        if self.in_int[i].is_empty() {
                            continue;
                        }
                        let mut lam_i = 0.0_f64;
                        for &k in &self.in_int[i] {
                            let e = if self.const_cov { er_const[i] } else { er_tv[i * m + k] };
                            lam_i += h[k] * e;
                        }
                        let one_m = (1.0 - (-lam_i).exp()).max(1e-300);
                        for &k in &self.in_int[i] {
                            let e = if self.const_cov { er_const[i] } else { er_tv[i * m + k] };
                            num[k] += (h[k] * e) / one_m;
                        }
                    }
                }
            }
            let mut max_d = 0.0_f64;
            for k in 0..m {
                let nh = (num[k] / denom[k]).max(0.0);
                max_d = max_d.max((nh - h[k]).abs());
                h[k] = nh;
            }
            let ll = self.eval_ll(&h, beta, obs_ll_out);
            let reldif = (ll - prev_ll).abs() / (prev_ll.abs() + 1.0);
            prev_ll = ll;
            if reldif <= ltol || (p == 0 && max_d <= ltol) {
                break;
            }
        }
        (h, prev_ll)
    }

    /// Compute profile-likelihood VCE (`opg`, `oim`, or `robust`) and per-observation scores on original scale.
    pub fn compute_vce(
        &self,
        vce_kind: StintcoxVceKind,
        stepsize: StintcoxStepsize,
        vce_tol: f64,
        cluster_keys: Option<&[String]>,
    ) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, f64, f64) {
        let p = self.p;
        let n = self.n;
        if p == 0 {
            return (Vec::new(), Vec::new(), 0.0, f64::NAN);
        }
        let beta_orig: Vec<f64> = (0..p).map(|j| self.beta_std[j] / self.x_sd[j]).collect();
        let em_v_iter = if vce_tol >= 1e-4 { 500 } else { 2000 };
        // Step sizes in standardized scale (so continuous covariates with large SD are perturbed cleanly).
        let hn_std: Vec<f64> = match stepsize {
            StintcoxStepsize::Fixed(mult) => vec![mult * (n.max(1) as f64).powf(-0.5); p],
            StintcoxStepsize::Adaptive => {
                // Mata [M-5] deriv()-style adaptive scale: ~ n^(-1/2) scaled per parameter
                let base = (n.max(1) as f64).powf(-0.5);
                let mut h = vec![0.0_f64; p];
                let mut obs_tmp = vec![0.0_f64; n];
                let target_rel = if vce_kind == StintcoxVceKind::Oim { 1e-3_f64 } else { 1e-4_f64 };
                for j in 0..p {
                    let mut hj = base * self.beta_std[j].abs().max(1.0);
                    for _ in 0..3 {
                        let mut bp = self.beta_std.clone();
                        bp[j] += hj;
                        let (_, lp) = self.em_fixed_beta(&bp, &self.h_std, vce_tol, em_v_iter, &mut obs_tmp);
                        let diff = (lp - self.ll).abs();
                        let goal = target_rel * (self.ll.abs() + 1.0);
                        if diff > 0.0 && diff.is_finite() {
                            let ratio = (goal / diff).sqrt().clamp(0.25, 4.0);
                            hj = (hj * ratio).clamp(1e-4, 2.0);
                            if (0.3..=3.0).contains(&ratio) {
                                break;
                            }
                        } else {
                            hj = (hj * 2.0).min(1.0);
                        }
                    }
                    h[j] = hj;
                }
                h
            }
        };
        // Baseline per-obs profile log-likelihood at beta_hat
        let mut obs_ll0 = vec![0.0_f64; n];
        let ll0 = self.eval_ll(&self.h_std, &self.beta_std, &mut obs_ll0);

        let is_fixed = matches!(stepsize, StintcoxStepsize::Fixed(_));
        let use_forward_speed = self.favorspeed || (is_fixed && matches!(vce_kind, StintcoxVceKind::Oim | StintcoxVceKind::Robust));

        let mut obs_scores_orig = vec![vec![0.0_f64; p]; n];
        let mut obs_llp = vec![0.0_f64; n];
        let mut obs_llm = vec![0.0_f64; n];
        let mut pl_p_fwd = vec![0.0_f64; p];

        if use_forward_speed {
            // Match Stata's published forward-difference formulas (lines 1710-1736 of [ST] stintcox)
            // using the requested step size (`Fixed(5.0)` under favorspeed) and `vce_tol` (`1e-4`).
            let hn_orig: Vec<f64> = (0..p).map(|j| hn_std[j] / self.x_sd[j]).collect();
            for j in 0..p {
                let mut bp = self.beta_std.clone();
                bp[j] += hn_std[j];
                let (_, lp) = self.em_fixed_beta(&bp, &self.h_std, vce_tol, em_v_iter, &mut obs_llp);
                pl_p_fwd[j] = lp;
                let inv_h = 1.0 / hn_orig[j];
                for i in 0..n {
                    obs_scores_orig[i][j] = (obs_llp[i] - obs_ll0[i]) * inv_h;
                }
            }
        } else {
            let use_tight_scores = matches!(vce_kind, StintcoxVceKind::Oim | StintcoxVceKind::Robust);
            let score_tol = if use_tight_scores { vce_tol.min(1e-8) } else { vce_tol };
            let score_iter = if score_tol < 1e-4 { 2000 } else { em_v_iter };
            let score_hn_std: Vec<f64> = if use_tight_scores {
                vec![0.01_f64; p]
            } else {
                hn_std.clone()
            };
            let score_hn_orig: Vec<f64> = (0..p).map(|j| score_hn_std[j] / self.x_sd[j]).collect();
            for j in 0..p {
                let mut bp = self.beta_std.clone();
                let mut bm = self.beta_std.clone();
                bp[j] += score_hn_std[j];
                bm[j] -= score_hn_std[j];
                let _ = self.em_fixed_beta(&bp, &self.h_std, score_tol, score_iter, &mut obs_llp);
                let _ = self.em_fixed_beta(&bm, &self.h_std, score_tol, score_iter, &mut obs_llm);
                let inv_2h = 1.0 / (2.0 * score_hn_orig[j]);
                for i in 0..n {
                    obs_scores_orig[i][j] = (obs_llp[i] - obs_llm[i]) * inv_2h;
                }
            }
        }

        let v_orig = match vce_kind {
            StintcoxVceKind::Opg => {
                let mut info = vec![vec![0.0_f64; p]; p];
                for i in 0..n {
                    for j in 0..p {
                        for k in 0..p {
                            info[j][k] += obs_scores_orig[i][j] * obs_scores_orig[i][k];
                        }
                    }
                }
                invert_matrix(&info).unwrap_or_else(|_| vec![vec![0.0; p]; p])
            }
            StintcoxVceKind::Oim | StintcoxVceKind::Robust => {
                let mut obs_tmp = vec![0.0_f64; n];
                let mut hess = vec![vec![0.0_f64; p]; p];
                if use_forward_speed {
                    let hn_orig: Vec<f64> = (0..p).map(|j| hn_std[j] / self.x_sd[j]).collect();
                    for j in 0..p {
                        for k in j..p {
                            let mut bjk = self.beta_std.clone();
                            bjk[j] += hn_std[j];
                            bjk[k] += hn_std[k];
                            let (_, ljk) = self.em_fixed_beta(&bjk, &self.h_std, vce_tol, em_v_iter, &mut obs_tmp);
                            let d2 = (ll0 - pl_p_fwd[k] - pl_p_fwd[j] + ljk) / (hn_orig[j] * hn_orig[k]);
                            let info_jk = -d2;
                            hess[j][k] = info_jk;
                            hess[k][j] = info_jk;
                        }
                    }
                } else {
                    // Use central 2nd differences with tight EM tolerance for unbiased profile-likelihood Hessian.
                    let oim_tol = vce_tol.min(1e-8);
                    let oim_iter = em_v_iter.max(2000);
                    let h_std = 0.01_f64;
                    let h_orig: Vec<f64> = (0..p).map(|j| h_std / self.x_sd[j]).collect();
                    let (_, ll_c) = self.em_fixed_beta(&self.beta_std, &self.h_std, oim_tol, oim_iter, &mut obs_tmp);
                    for j in 0..p {
                        let mut bp = self.beta_std.clone();
                        let mut bm = self.beta_std.clone();
                        bp[j] += h_std;
                        bm[j] -= h_std;
                        let (_, lp) = self.em_fixed_beta(&bp, &self.h_std, oim_tol, oim_iter, &mut obs_tmp);
                        let (_, lm) = self.em_fixed_beta(&bm, &self.h_std, oim_tol, oim_iter, &mut obs_tmp);
                        hess[j][j] = -(lp - 2.0 * ll_c + lm) / (h_orig[j] * h_orig[j]);
                    }
                    for j in 0..p {
                        for k in (j + 1)..p {
                            let mut bpp = self.beta_std.clone();
                            let mut bpm = self.beta_std.clone();
                            let mut bmp = self.beta_std.clone();
                            let mut bmm = self.beta_std.clone();
                            bpp[j] += h_std; bpp[k] += h_std;
                            bpm[j] += h_std; bpm[k] -= h_std;
                            bmp[j] -= h_std; bmp[k] += h_std;
                            bmm[j] -= h_std; bmm[k] -= h_std;
                            let (_, lpp) = self.em_fixed_beta(&bpp, &self.h_std, oim_tol, oim_iter, &mut obs_tmp);
                            let (_, lpm) = self.em_fixed_beta(&bpm, &self.h_std, oim_tol, oim_iter, &mut obs_tmp);
                            let (_, lmp) = self.em_fixed_beta(&bmp, &self.h_std, oim_tol, oim_iter, &mut obs_tmp);
                            let (_, lmm) = self.em_fixed_beta(&bmm, &self.h_std, oim_tol, oim_iter, &mut obs_tmp);
                            let hij = -(lpp - lpm - lmp + lmm) / (4.0 * h_orig[j] * h_orig[k]);
                            hess[j][k] = hij;
                            hess[k][j] = hij;
                        }
                    }
                }
                let bread = invert_matrix(&hess).unwrap_or_else(|_| vec![vec![0.0; p]; p]);
                if vce_kind == StintcoxVceKind::Oim {
                    bread
                } else {
                    let mut meat = vec![vec![0.0_f64; p]; p];
                    if let Some(cl) = cluster_keys {
                        let mut by_cl: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
                        for i in 0..n {
                            let e = by_cl
                                .entry(cl[i].as_str())
                                .or_insert_with(|| vec![0.0_f64; p]);
                            for j in 0..p {
                                e[j] += obs_scores_orig[i][j];
                            }
                        }
                        for sv in by_cl.values() {
                            for j in 0..p {
                                for k in 0..p {
                                    meat[j][k] += sv[j] * sv[k];
                                }
                            }
                        }
                    } else {
                        for i in 0..n {
                            for j in 0..p {
                                for k in 0..p {
                                    meat[j][k] += obs_scores_orig[i][j] * obs_scores_orig[i][k];
                                }
                            }
                        }
                    }
                    crate::regression::sandwich_matrix(&bread, &meat, 1.0)
                }
            }
        };

        let chi2 = solve_linear_system(&v_orig, &beta_orig)
            .map(|vb| beta_orig.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
            .unwrap_or(0.0);
        let p_chi2 = chi2_sf(chi2, p as f64);
        (v_orig, obs_scores_orig, chi2, p_chi2)
    }
}

pub struct IcCoxFit {
    pub beta: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub jump_t: Vec<f64>,
    pub base_haz: Vec<f64>,
    pub base_surv: Vec<f64>,
    pub ll: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub obs_scores: Vec<Vec<f64>>,
    pub cache: StintcoxCache,
}

/// Fit Zeng–Mao–Lin (2016) interval-censored Cox PH model.
pub fn fit_stintcox(obs: &[IcCoxObs], opts: &StintcoxOpts) -> Result<IcCoxFit, String> {
    let n = obs.len();
    let p_main = obs.first().map(|o| o.x.len()).unwrap_or(0);
    let p_tvc = opts.tvc_count;
    let p = p_main + p_tvc;
    let has_tv_recs = obs.iter().any(|o| !o.tv_records.is_empty());
    let const_cov = p_tvc == 0 && !has_tv_recs;

    let ivs = build_turnbull_intervals(obs, opts.full_intervals);
    let jump_t: Vec<f64> = ivs.iter().map(|iv| iv.1).collect();
    let m = jump_t.len();
    if m == 0 {
        return Err("no finite interval endpoints found".to_string());
    }

    let mut kinds = Vec::with_capacity(n);
    let mut t_l = Vec::with_capacity(n);
    let mut t_u = Vec::with_capacity(n);
    let mut unc_k = vec![0usize; n];
    let mut in_int: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut at_risk_idx: Vec<Vec<usize>> = vec![Vec::new(); m];
    for (i, o) in obs.iter().enumerate() {
        let kc = match o.kind {
            CensKind::Uncensored => 0u8,
            CensKind::Left => 1u8,
            CensKind::Right => 2u8,
            CensKind::Interval => 3u8,
        };
        kinds.push(kc);
        t_l.push(o.t_l);
        t_u.push(o.t_u);
        let r_star = match o.kind {
            CensKind::Right => o.t_l,
            CensKind::Left => o.t_u,
            CensKind::Interval => o.t_u,
            CensKind::Uncensored => o.t_l,
        };
        for (k, &tk) in jump_t.iter().enumerate() {
            if tk <= r_star + 1e-12 {
                at_risk_idx[k].push(i);
            }
            let inside = match o.kind {
                CensKind::Right => false,
                CensKind::Left => tk <= o.t_u + 1e-12,
                CensKind::Interval => tk > o.t_l + 1e-12 && tk <= o.t_u + 1e-12,
                CensKind::Uncensored => (tk - o.t_l).abs() <= 1e-10,
            };
            if inside {
                in_int[i].push(k);
                if o.kind == CensKind::Uncensored {
                    unc_k[i] = k;
                }
            }
        }
    }

    // Build raw covariate tensor and standardize
    let mut x_raw = if const_cov {
        Vec::with_capacity(n * p)
    } else {
        Vec::with_capacity(n * m * p)
    };
    if const_cov {
        for o in obs {
            x_raw.extend_from_slice(&o.x);
        }
    } else {
        let g_t: Vec<f64> = jump_t
            .iter()
            .map(|&tk| eval_texp(opts.texp.as_deref(), tk))
            .collect();
        for o in obs {
            for k in 0..m {
                let main_slice = if !o.tv_records.is_empty() {
                    impute_at_time(&o.tv_records, jump_t[k], opts.impute)
                } else {
                    o.x.as_slice()
                };
                x_raw.extend_from_slice(main_slice);
                if p_tvc > 0 {
                    let tvc_slice = if !o.tv_tvc_records.is_empty() {
                        impute_at_time(&o.tv_tvc_records, jump_t[k], opts.impute)
                    } else {
                        o.x_tvc.as_slice()
                    };
                    let gk = g_t[k];
                    for j in 0..p_tvc {
                        x_raw.push(tvc_slice.get(j).copied().unwrap_or(0.0) * gk);
                    }
                }
            }
        }
    }

    let n_rows_x = if const_cov { n } else { n * m };
    let mut x_mean = vec![0.0_f64; p];
    let mut x_sd = vec![1.0_f64; p];
    if p > 0 && n_rows_x > 0 {
        for r in 0..n_rows_x {
            let base = r * p;
            for j in 0..p {
                x_mean[j] += x_raw[base + j];
            }
        }
        for mv in &mut x_mean {
            *mv /= n_rows_x as f64;
        }
        let mut var = vec![0.0_f64; p];
        for r in 0..n_rows_x {
            let base = r * p;
            for j in 0..p {
                let d = x_raw[base + j] - x_mean[j];
                var[j] += d * d;
            }
        }
        for j in 0..p {
            let sd = (var[j] / (n_rows_x.max(1) as f64)).sqrt();
            x_sd[j] = if sd > 1e-12 { sd } else { 1.0 };
        }
    }
    let mut x_std = vec![0.0_f64; x_raw.len()];
    if p > 0 {
        for r in 0..n_rows_x {
            let base = r * p;
            for j in 0..p {
                x_std[base + j] = (x_raw[base + j] - x_mean[j]) / x_sd[j];
            }
        }
    }

    let mut cache = StintcoxCache {
        n,
        m,
        p,
        const_cov,
        jump_t,
        kinds,
        t_l,
        t_u,
        unc_k,
        in_int,
        at_risk_idx,
        x_std,
        x_mean,
        x_sd,
        beta_std: vec![0.0_f64; p],
        h_std: vec![1.0 / (m as f64); m],
        ll: f64::NEG_INFINITY,
        favorspeed: opts.favorspeed,
    };

    let mut beta = vec![0.0_f64; p];
    let mut h = vec![1.0 / (m as f64); m];
    let mut prev_ll = f64::NEG_INFINITY;
    let mut obs_ll = vec![0.0_f64; n];
    let mut er_buf = if const_cov { vec![0.0_f64; n] } else { vec![0.0_f64; n * m] };
    let mut er_new_buf = if const_cov { vec![0.0_f64; n] } else { vec![0.0_f64; n * m] };

    for _outer in 0..opts.em_max_iter {
        if const_cov {
            for i in 0..n {
                let xr = cache.x_row(i, 0);
                let eta: f64 = xr.iter().zip(beta.iter()).map(|(a, b)| a * b).sum::<f64>().clamp(-40.0, 40.0);
                er_buf[i] = eta.exp();
            }
        } else {
            for i in 0..n {
                for k in 0..m {
                    let xr = cache.x_row(i, k);
                    let eta: f64 = xr.iter().zip(beta.iter()).map(|(a, b)| a * b).sum::<f64>().clamp(-40.0, 40.0);
                    er_buf[i * m + k] = eta.exp();
                }
            }
        }

        // E-step weights w_{ik} and totals d_k
        let mut d_k = vec![0.0_f64; m];
        let mut w_ik_sum_x = vec![0.0_f64; p];
        for i in 0..n {
            match cache.kinds[i] {
                2 => continue,
                0 => {
                    let uk = cache.unc_k[i];
                    d_k[uk] += 1.0;
                    if p > 0 {
                        let xr = cache.x_row(i, uk);
                        for j in 0..p {
                            w_ik_sum_x[j] += xr[j];
                        }
                    }
                }
                _ => {
                    if cache.in_int[i].is_empty() {
                        continue;
                    }
                    let mut lam_i = 0.0_f64;
                    for &k in &cache.in_int[i] {
                        let e = if const_cov { er_buf[i] } else { er_buf[i * m + k] };
                        lam_i += h[k] * e;
                    }
                    let one_m = (1.0 - (-lam_i).exp()).max(1e-300);
                    for &k in &cache.in_int[i] {
                        let e = if const_cov { er_buf[i] } else { er_buf[i * m + k] };
                        let w = (h[k] * e) / one_m;
                        d_k[k] += w;
                        if p > 0 {
                            let xr = cache.x_row(i, k);
                            for j in 0..p {
                                w_ik_sum_x[j] += w * xr[j];
                            }
                        }
                    }
                }
            }
        }

        // One Newton-Raphson step on profile partial likelihood for beta
        let mut max_bd = 0.0_f64;
        if p > 0 {
            let mut g = w_ik_sum_x;
            let mut hess = vec![vec![0.0_f64; p]; p];
            for k in 0..m {
                if d_k[k] <= 0.0 {
                    continue;
                }
                let mut s0 = 0.0_f64;
                let mut s1 = vec![0.0_f64; p];
                let mut s2 = vec![vec![0.0_f64; p]; p];
                for &i in &cache.at_risk_idx[k] {
                    let r = if const_cov { er_buf[i] } else { er_buf[i * m + k] };
                    let xr = cache.x_row(i, k);
                    s0 += r;
                    for j in 0..p {
                        s1[j] += r * xr[j];
                        for l in j..p {
                            s2[j][l] += r * xr[j] * xr[l];
                        }
                    }
                }
                let inv_s0 = 1.0 / s0.max(1e-300);
                for j in 0..p {
                    let xbj = s1[j] * inv_s0;
                    g[j] -= d_k[k] * xbj;
                    for l in j..p {
                        let xbl = s1[l] * inv_s0;
                        let val = d_k[k] * (s2[j][l] * inv_s0 - xbj * xbl);
                        hess[j][l] += val;
                        if l != j {
                            hess[l][j] += val;
                        }
                    }
                }
            }
            for j in 0..p {
                hess[j][j] += 1e-8;
            }
            if let Ok(step) = solve_linear_system(&hess, &g) {
                for j in 0..p {
                    let d = step[j].clamp(-2.0, 2.0);
                    let nb = (beta[j] + d).clamp(-15.0, 15.0);
                    max_bd = max_bd.max((nb - beta[j]).abs());
                    beta[j] = nb;
                }
            }
        }

        // M-step for h_k using updated beta
        if const_cov {
            for i in 0..n {
                let xr = cache.x_row(i, 0);
                let eta: f64 = xr.iter().zip(beta.iter()).map(|(a, b)| a * b).sum::<f64>().clamp(-40.0, 40.0);
                er_new_buf[i] = eta.exp();
            }
        } else {
            for i in 0..n {
                for k in 0..m {
                    let xr = cache.x_row(i, k);
                    let eta: f64 = xr.iter().zip(beta.iter()).map(|(a, b)| a * b).sum::<f64>().clamp(-40.0, 40.0);
                    er_new_buf[i * m + k] = eta.exp();
                }
            }
        }
        let mut max_hd = 0.0_f64;
        for k in 0..m {
            let mut den = 0.0_f64;
            for &i in &cache.at_risk_idx[k] {
                den += if const_cov { er_new_buf[i] } else { er_new_buf[i * m + k] };
            }
            let nh = (d_k[k] / den.max(1e-30)).max(0.0);
            max_hd = max_hd.max((nh - h[k]).abs());
            h[k] = nh;
        }
        let ll = cache.eval_ll(&h, &beta, &mut obs_ll);
        let reldif = if prev_ll.is_finite() {
            (ll - prev_ll).abs() / (prev_ll.abs() + 1.0)
        } else {
            f64::INFINITY
        };
        prev_ll = ll;
        if opts.favorspeed {
            if reldif <= opts.em_ltol {
                break;
            }
        } else if reldif <= opts.em_ltol && (p == 0 || max_bd <= opts.em_tol) && max_hd <= 1e-3 {
            break;
        }
    }

    cache.beta_std = beta.clone();
    cache.h_std = h.clone();
    cache.ll = prev_ll;

    let (v_orig, scores_orig, chi2, p_chi2) =
        cache.compute_vce(opts.vce_kind, opts.vce_stepsize, opts.vce_tol, None);

    // Unscale beta and baseline hazard back to original covariate scale.
    let mut beta_orig = vec![0.0_f64; p];
    let mut shift = 0.0_f64;
    for j in 0..p {
        beta_orig[j] = beta[j] / cache.x_sd[j];
        shift -= cache.x_mean[j] * beta_orig[j];
    }
    let h_mult = shift.clamp(-40.0, 40.0).exp();
    let h_orig: Vec<f64> = h.iter().map(|&hk| hk * h_mult).collect();
    let mut base_surv = Vec::with_capacity(m);
    let mut cum_h = 0.0_f64;
    for &hk in &h_orig {
        cum_h += hk;
        base_surv.push((-cum_h).exp());
    }

    Ok(IcCoxFit {
        beta: beta_orig,
        v_mat: v_orig,
        jump_t: cache.jump_t.clone(),
        base_haz: h_orig,
        base_surv,
        ll: prev_ll,
        chi2,
        p_chi2,
        obs_scores: scores_orig,
        cache,
    })
}

/// Evaluate baseline survival `S_0(t)` at any time `t` (0 for right-censored upper endpoint `.`).
pub fn eval_ic_basesurv(jump_t: &[f64], base_surv: &[f64], t: f64) -> f64 {
    if !t.is_finite() {
        return 0.0;
    }
    if t <= 0.0 {
        return 1.0;
    }
    if let Some(pos) = jump_t.iter().rposition(|&tk| tk <= t + 1e-12) {
        base_surv[pos]
    } else {
        1.0
    }
}

/// Turnbull NPMLE (special case of `fit_stintcox` with zero covariates) for `stintphplot` / `stintcoxnp`.
pub fn compute_turnbull_npmle(obs: &[IcCoxObs]) -> (Vec<f64>, Vec<f64>) {
    let zero_obs: Vec<IcCoxObs> = obs
        .iter()
        .map(|o| IcCoxObs::simple(o.row_idx, o.id_key.clone(), o.kind, o.t_l, o.t_u, Vec::new()))
        .collect();
    match fit_stintcox(&zero_obs, &StintcoxOpts::favorspeed()) {
        Ok(fit) => (fit.jump_t, fit.base_surv),
        Err(_) => (Vec::new(), Vec::new()),
    }
}

/// Build cluster-robust sandwich covariance matrix over subject IDs for `stmgintcox`.
pub fn combine_mg_sandwich(fits: &[IcCoxFit], obs_per_ev: &[Vec<IcCoxObs>]) -> Vec<Vec<f64>> {
    let total_p: usize = fits.iter().map(|f| f.beta.len()).sum();
    let mut bread = vec![vec![0.0_f64; total_p]; total_p];
    let mut off = 0usize;
    for f in fits {
        let pk = f.beta.len();
        for j in 0..pk {
            for k in 0..pk {
                bread[off + j][off + k] = f.v_mat[j][k];
            }
        }
        off += pk;
    }
    let mut by_id: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    off = 0;
    for (ei, f) in fits.iter().enumerate() {
        let pk = f.beta.len();
        for (i, o) in obs_per_ev[ei].iter().enumerate() {
            let entry = by_id
                .entry(o.id_key.clone())
                .or_insert_with(|| vec![0.0_f64; total_p]);
            for j in 0..pk {
                entry[off + j] += f.obs_scores[i][j];
            }
        }
        off += pk;
    }
    let mut meat = vec![vec![0.0_f64; total_p]; total_p];
    for sv in by_id.values() {
        for j in 0..total_p {
            for k in 0..total_p {
                meat[j][k] += sv[j] * sv[k];
            }
        }
    }
    crate::regression::sandwich_matrix(&bread, &meat, 1.0)
}
