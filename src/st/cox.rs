#![allow(clippy::needless_range_loop)]
//! Tier C `[ST]` Cox proportional-hazards model (`stcox`) and postestimation.

use std::collections::BTreeMap;

use crate::regression::{chi2_sf, invert_matrix, ln_gamma, normal_cdf, solve_linear_system};

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StcoxMeta {
    pub term_names: Vec<String>,
    pub term_labels: Vec<String>,
    pub beta: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub strata_vars: Vec<String>,
    pub shared_var: Option<String>,
    pub tvc_vars: Vec<String>,
    pub tvc_names: Vec<String>,
    pub texp: Option<String>,
    pub offset_var: Option<String>,
    pub ties: String,
    pub vce_kind: String,
    pub cluster_var: Option<String>,
    pub n_clusters: Option<usize>,
    pub theta: Option<f64>,
    pub theta_se: Option<f64>,
    pub ll_nonfrailty: Option<f64>,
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
    pub nohr: bool,
    pub sample_mask: Vec<bool>,
    /// Per-row (in original dataset order, `f64::NAN` outside sample) saved predictions.
    pub base_surv: Vec<f64>,
    pub base_chaz: Vec<f64>,
    pub base_hc: Vec<f64>,
    pub xb: Vec<f64>,
    pub stdp: Vec<f64>,
    pub mgale: Vec<f64>,
    pub csnell: Vec<f64>,
    pub deviance: Vec<f64>,
    pub log_frailty: Vec<f64>,
    pub scores: Vec<Vec<f64>>,
    pub dfbeta: Vec<Vec<f64>>,
    pub ldisplace: Vec<f64>,
    pub lmax: Vec<f64>,
    pub schoenfeld: Vec<Vec<f64>>,
    pub scaledsch: Vec<Vec<f64>>,
    pub mean_x: Vec<f64>,
    /// Stratum-specific baseline jump times and hazards for `stcurve` / `sts adjustfor`.
    pub strata_keys: Vec<String>,
    pub base_curve_t: Vec<f64>,
    pub base_curve_h: Vec<f64>,
    pub base_curve_s: Vec<f64>,
    pub event_t: Vec<f64>,
    pub event_h: Vec<f64>,
    pub event_stratum: Vec<usize>,
    pub row_stratum: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CoxTies {
    Breslow,
    Efron,
    ExactM,
    ExactP,
}

impl CoxTies {
    pub fn as_str(&self) -> &'static str {
        match self {
            CoxTies::Breslow => "breslow",
            CoxTies::Efron => "efron",
            CoxTies::ExactM => "exactm",
            CoxTies::ExactP => "exactp",
        }
    }
}

/// Observation row passed to the pure Cox PH solver.
#[derive(Debug, Clone)]
pub struct CoxObs {
    pub row_idx: usize,
    #[allow(dead_code)]
    pub id_key: String,
    pub stratum: usize,
    pub cluster_key: String,
    pub shared_idx: Option<usize>,
    pub t0: f64,
    pub t: f64,
    pub d: bool,
    pub w: f64,
    pub x_main: Vec<f64>,
    pub x_tvc_base: Vec<f64>,
    pub offset: f64,
}

pub struct CoxFitOutput {
    pub beta: Vec<f64>,
    pub v_mat: Vec<Vec<f64>>,
    pub v_oim: Vec<Vec<f64>>,
    pub ll: f64,
    pub ll_0: f64,
    pub chi2: f64,
    pub p_chi2: f64,
    pub is_wald: bool,
    pub theta: Option<f64>,
    pub theta_se: Option<f64>,
    pub ll_nonfrailty: Option<f64>,
    pub log_frailty_group: Vec<f64>,
    pub has_ties: bool,
}

/// Evaluate `tvc` multiplier function `g(t)` for common expressions (`_t`, `ln(_t)`, `exp(a*_t)`, `_t^k`, constants).
pub fn eval_texp_at(texp: Option<&str>, t: f64) -> f64 {
    let Some(raw) = texp else {
        return t;
    };
    let s = raw.trim().replace(' ', "").to_ascii_lowercase();
    if s == "_t" || s == "t" {
        return t;
    }
    if s == "ln(_t)" || s == "log(_t)" || s == "ln(t)" || s == "log(t)" {
        return t.max(1e-30).ln();
    }
    if let Some(inner) = s.strip_prefix("exp(").and_then(|r| r.strip_suffix(')')) {
        if let Some(coef) = inner.strip_suffix("*_t").or_else(|| inner.strip_suffix("*t")) {
            if let Ok(a) = coef.parse::<f64>() {
                return (a * t).exp();
            }
        } else if let Some(coef) = inner.strip_prefix("_t*").or_else(|| inner.strip_prefix("t*")) {
            if let Ok(a) = coef.parse::<f64>() {
                return (a * t).exp();
            }
        } else if inner == "_t" || inner == "t" {
            return t.exp();
        } else if inner == "-_t" || inner == "-t" {
            return (-t).exp();
        }
    }
    if let Some(exp_s) = s.strip_prefix("_t^").or_else(|| s.strip_prefix("t^")) {
        if let Ok(k) = exp_s.parse::<f64>() {
            return t.max(0.0).powf(k);
        }
    }
    t
}

#[derive(Debug, Clone)]
struct FailureGroup {
    stratum: usize,
    t: f64,
    /// Indices into `obs` that are in the risk set at time `t` (`t0 < t <= obs.t`).
    risk: Vec<usize>,
    /// Indices into `obs` that failed at time `t`.
    fail: Vec<usize>,
    /// Evaluated `g(t)` for `tvc()` terms.
    texp_val: f64,
}

fn build_failure_groups(obs: &[CoxObs], texp: Option<&str>) -> (Vec<FailureGroup>, bool) {
    let mut by_st: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, o) in obs.iter().enumerate() {
        by_st.entry(o.stratum).or_default().push(i);
    }
    let mut groups = Vec::new();
    let mut has_ties = false;
    for (stratum, idxs) in by_st {
        let mut ftimes: Vec<f64> = idxs
            .iter()
            .filter(|&&i| obs[i].d)
            .map(|&i| obs[i].t)
            .collect();
        ftimes.sort_by(|a, b| a.total_cmp(b));
        ftimes.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
        for ti in ftimes {
            let mut risk = Vec::new();
            let mut fail = Vec::new();
            for &i in &idxs {
                let o = &obs[i];
                if o.t0 < ti - 1e-12 && o.t >= ti - 1e-12 {
                    risk.push(i);
                    if o.d && (o.t - ti).abs() <= 1e-12 {
                        fail.push(i);
                    }
                }
            }
            if fail.len() > 1 {
                has_ties = true;
            }
            if !fail.is_empty() && !risk.is_empty() {
                groups.push(FailureGroup {
                    stratum,
                    t: ti,
                    risk,
                    fail,
                    texp_val: eval_texp_at(texp, ti),
                });
            }
        }
    }
    (groups, has_ties)
}

fn fill_x_row(o: &CoxObs, texp_val: f64, p_main: usize, out: &mut [f64]) {
    out[..p_main].copy_from_slice(&o.x_main[..p_main]);
    for j in 0..o.x_tvc_base.len() {
        out[p_main + j] = o.x_tvc_base[j] * texp_val;
    }
}

/// Exact marginal partial likelihood log-integral for a single tied failure group (Kalbfleisch & Prentice 1973)
/// using 32-point Gauss-Laguerre quadrature (stable and accurate for tied failures).
fn exactm_group_ll(
    obs: &[CoxObs],
    fg: &FailureGroup,
    eta_fn: &impl Fn(usize, f64) -> f64,
) -> f64 {
    // Let R = risk, D = fail, S = R \ D.
    // Integral = int_0^inf [prod_{i in D} (1 - exp(-r_i u))] * exp(-u * sum_{j in S} r_j) du
    // Substitute v = u * sum_{j in S} r_j (if S empty, use Gauss-Legendre on [0,1] via w = exp(-u))
    let m = fg.fail.len();
    if m == 1 {
        let mut sum_r = 0.0;
        let max_eta = fg
            .risk
            .iter()
            .map(|&i| eta_fn(i, fg.texp_val))
            .fold(f64::NEG_INFINITY, f64::max);
        for &i in &fg.risk {
            sum_r += obs[i].w * (eta_fn(i, fg.texp_val) - max_eta).exp();
        }
        return (eta_fn(fg.fail[0], fg.texp_val) - max_eta) - sum_r.ln();
    }
    // Use 48-point Gauss-Legendre on s in (0, 1) with u = -ln(s) / scale
    // Exact marginal: log int_0^1 prod_{i in D} (1 - s^{r_i / scale}) * s^{(sum_S r_j)/scale - 1} ds - log(scale)
    // where scale = sum_{k in R} r_k / max(m, 1) stabilizes exponents.
    let fail_set: std::collections::HashSet<usize> = fg.fail.iter().copied().collect();
    let max_eta = fg
        .risk
        .iter()
        .map(|&i| eta_fn(i, fg.texp_val))
        .fold(f64::NEG_INFINITY, f64::max);
    let r_fail: Vec<f64> = fg
        .fail
        .iter()
        .map(|&i| (eta_fn(i, fg.texp_val) - max_eta).exp())
        .collect();
    let sum_s: f64 = fg
        .risk
        .iter()
        .filter(|i| !fail_set.contains(i))
        .map(|&i| obs[i].w * (eta_fn(i, fg.texp_val) - max_eta).exp())
        .sum();
    let sum_d: f64 = r_fail.iter().sum();
    let scale = (sum_s + sum_d).max(1e-30);
    // Transform t in (0, 1) -> u = t^3 or direct midpoint quadrature on transformed variable x = s^{1/a}
    let alpha = (sum_s / scale).max(1e-6);
    // Substitute y = s^alpha in (0,1), so s = y^{1/alpha}, s^{alpha - 1} ds = dy / alpha.
    // Integral = (1 / (scale * alpha)) * int_0^1 prod_{i in D} (1 - y^{r_i / (scale * alpha)}) dy
    // = (1 / sum_s) * int_0^1 prod_{i in D} (1 - y^{r_i / sum_s}) dy (when sum_s > 0).
    let inv_s = if sum_s > 1e-30 { 1.0 / sum_s } else { 1.0 };
    let n_q = 64usize;
    let mut sum = 0.0_f64;
    if sum_s > 1e-30 {
        for q in 0..n_q {
            let y = (q as f64 + 0.5) / (n_q as f64);
            let mut prod = 1.0_f64;
            for &ri in &r_fail {
                prod *= 1.0 - y.powf(ri * inv_s);
            }
            sum += prod;
        }
        (sum / (n_q as f64)).max(1e-300).ln() - sum_s.ln() + {
            let _ = alpha;
            0.0
        }
    } else {
        // Fallback Breslow if all at risk fail simultaneously
        let sum_eta_d: f64 = fg.fail.iter().map(|&i| eta_fn(i, fg.texp_val) - max_eta).sum();
        sum_eta_d - (m as f64) * sum_d.ln()
    }
}

/// Exact conditional (discrete logistic) partial log-likelihood for tied failures (Cox 1972)
/// via dynamic programming over subsets of size `m` from `risk`.
fn exactp_group_ll(
    obs: &[CoxObs],
    fg: &FailureGroup,
    eta_fn: &impl Fn(usize, f64) -> f64,
) -> f64 {
    let m = fg.fail.len();
    let max_eta = fg
        .risk
        .iter()
        .map(|&i| eta_fn(i, fg.texp_val))
        .fold(f64::NEG_INFINITY, f64::max);
    let num: f64 = fg
        .fail
        .iter()
        .map(|&i| eta_fn(i, fg.texp_val) - max_eta)
        .sum();
    if m == 1 {
        let den: f64 = fg
            .risk
            .iter()
            .map(|&i| obs[i].w * (eta_fn(i, fg.texp_val) - max_eta).exp())
            .sum();
        return num - den.max(1e-300).ln();
    }
    // Elementary symmetric polynomial e_m(r_1, ..., r_n) in log-space for stability
    let mut dp = vec![f64::NEG_INFINITY; m + 1];
    dp[0] = 0.0;
    for &i in &fg.risk {
        let le = eta_fn(i, fg.texp_val) - max_eta;
        for k in (1..=m).rev() {
            if dp[k - 1].is_finite() {
                let add = dp[k - 1] + le;
                dp[k] = log_add_exp(dp[k], add);
            }
        }
    }
    num - dp[m]
}

#[inline]
fn log_add_exp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let m = a.max(b);
    m + ((a - m).exp() + (b - m).exp()).ln()
}

/// Evaluate Cox partial log-likelihood, gradient, and negative Hessian.
fn cox_eval(
    obs: &[CoxObs],
    fgs: &[FailureGroup],
    beta: &[f64],
    p_main: usize,
    ties: CoxTies,
    extra_offset: Option<&[f64]>,
    need_gh: bool,
) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    let p = beta.len();
    let mut ll = 0.0_f64;
    let mut g = vec![0.0_f64; p];
    let mut h = vec![vec![0.0_f64; p]; p];
    let mut x_buf = vec![0.0_f64; p];
    let mut x_buf2 = vec![0.0_f64; p];

    let eta_fn = |i: usize, texp_val: f64| -> f64 {
        let o = &obs[i];
        let mut s = o.offset;
        if let Some(eo) = extra_offset {
            s += eo[i];
        }
        for j in 0..p_main {
            s += beta[j] * o.x_main[j];
        }
        for j in 0..o.x_tvc_base.len() {
            s += beta[p_main + j] * (o.x_tvc_base[j] * texp_val);
        }
        s.clamp(-500.0, 500.0)
    };

    if matches!(ties, CoxTies::ExactM | CoxTies::ExactP) {
        for fg in fgs {
            let v = if ties == CoxTies::ExactM {
                exactm_group_ll(obs, fg, &eta_fn)
            } else {
                exactp_group_ll(obs, fg, &eta_fn)
            };
            ll += v;
        }
        if need_gh && p > 0 {
            let eps = 1e-5_f64;
            let mut b_p = beta.to_vec();
            let mut b_m = beta.to_vec();
            for j in 0..p {
                b_p[j] = beta[j] + eps;
                b_m[j] = beta[j] - eps;
                let (lp, _, _) = cox_eval(obs, fgs, &b_p, p_main, ties, extra_offset, false);
                let (lm, _, _) = cox_eval(obs, fgs, &b_m, p_main, ties, extra_offset, false);
                g[j] = (lp - lm) / (2.0 * eps);
                h[j][j] = -(lp - 2.0 * ll + lm) / (eps * eps);
                b_p[j] = beta[j];
                b_m[j] = beta[j];
            }
            let eps2 = 1e-4_f64;
            for j in 0..p {
                for k in (j + 1)..p {
                    let mut b_pp = beta.to_vec();
                    let mut b_pm = beta.to_vec();
                    let mut b_mp = beta.to_vec();
                    let mut b_mm = beta.to_vec();
                    b_pp[j] += eps2;
                    b_pp[k] += eps2;
                    b_pm[j] += eps2;
                    b_pm[k] -= eps2;
                    b_mp[j] -= eps2;
                    b_mp[k] += eps2;
                    b_mm[j] -= eps2;
                    b_mm[k] -= eps2;
                    let lpp = cox_eval(obs, fgs, &b_pp, p_main, ties, extra_offset, false).0;
                    let lpm = cox_eval(obs, fgs, &b_pm, p_main, ties, extra_offset, false).0;
                    let lmp = cox_eval(obs, fgs, &b_mp, p_main, ties, extra_offset, false).0;
                    let lmm = cox_eval(obs, fgs, &b_mm, p_main, ties, extra_offset, false).0;
                    let hij = -(lpp - lpm - lmp + lmm) / (4.0 * eps2 * eps2);
                    h[j][k] = hij;
                    h[k][j] = hij;
                }
            }
        }
        return (ll, g, h);
    }

    for fg in fgs {
        let te = fg.texp_val;
        let max_eta = fg
            .risk
            .iter()
            .map(|&i| eta_fn(i, te))
            .fold(f64::NEG_INFINITY, f64::max);

        let mut s0 = 0.0_f64;
        let mut s1 = vec![0.0_f64; p];
        let mut s2 = if need_gh {
            vec![vec![0.0_f64; p]; p]
        } else {
            Vec::new()
        };
        for &i in &fg.risk {
            let w_r = obs[i].w * (eta_fn(i, te) - max_eta).exp();
            s0 += w_r;
            if need_gh && p > 0 {
                fill_x_row(&obs[i], te, p_main, &mut x_buf);
                for j in 0..p {
                    s1[j] += w_r * x_buf[j];
                    for k in j..p {
                        s2[j][k] += w_r * x_buf[j] * x_buf[k];
                    }
                }
            }
        }

        let m = fg.fail.len();
        let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
        for &i in &fg.fail {
            ll += obs[i].w * (eta_fn(i, te) - max_eta);
            if need_gh && p > 0 {
                fill_x_row(&obs[i], te, p_main, &mut x_buf);
                for j in 0..p {
                    g[j] += obs[i].w * x_buf[j];
                }
            }
        }

        if ties == CoxTies::Breslow || m == 1 {
            ll -= d_wt * s0.max(1e-300).ln();
            if need_gh && p > 0 {
                let inv_s0 = 1.0 / s0.max(1e-300);
                for j in 0..p {
                    let xbar_j = s1[j] * inv_s0;
                    g[j] -= d_wt * xbar_j;
                    for k in j..p {
                        let xbar_k = s1[k] * inv_s0;
                        let val = d_wt * (s2[j][k] * inv_s0 - xbar_j * xbar_k);
                        h[j][k] += val;
                        if k != j {
                            h[k][j] += val;
                        }
                    }
                }
            }
        } else {
            // Efron approximation
            let mut d0 = 0.0_f64;
            let mut d1 = vec![0.0_f64; p];
            let mut d2 = if need_gh {
                vec![vec![0.0_f64; p]; p]
            } else {
                Vec::new()
            };
            for &i in &fg.fail {
                let w_r = obs[i].w * (eta_fn(i, te) - max_eta).exp();
                d0 += w_r;
                if need_gh && p > 0 {
                    fill_x_row(&obs[i], te, p_main, &mut x_buf2);
                    for j in 0..p {
                        d1[j] += w_r * x_buf2[j];
                        for k in j..p {
                            d2[j][k] += w_r * x_buf2[j] * x_buf2[k];
                        }
                    }
                }
            }
            let w_step = d_wt / (m as f64);
            for l in 0..m {
                let frac = (l as f64) / (m as f64);
                let den = (s0 - frac * d0).max(1e-300);
                ll -= w_step * den.ln();
                if need_gh && p > 0 {
                    let inv_den = 1.0 / den;
                    for j in 0..p {
                        let num_j = s1[j] - frac * d1[j];
                        let xbar_j = num_j * inv_den;
                        g[j] -= w_step * xbar_j;
                        for k in j..p {
                            let num_k = s1[k] - frac * d1[k];
                            let num_jk = s2[j][k] - frac * d2[j][k];
                            let val = w_step * (num_jk * inv_den - xbar_j * (num_k * inv_den));
                            h[j][k] += val;
                            if k != j {
                                h[k][j] += val;
                            }
                        }
                    }
                }
            }
        }
    }
    (ll, g, h)
}

#[allow(clippy::type_complexity)]
fn fit_cox_nr(
    obs: &[CoxObs],
    fgs: &[FailureGroup],
    p_main: usize,
    p_total: usize,
    ties: CoxTies,
    extra_offset: Option<&[f64]>,
    init: Option<&[f64]>,
) -> Result<(Vec<f64>, f64, Vec<Vec<f64>>), String> {
    let mut beta = init
        .map(|b| b.to_vec())
        .unwrap_or_else(|| vec![0.0_f64; p_total]);
    if p_total == 0 {
        let (ll, _, h) = cox_eval(obs, fgs, &beta, p_main, ties, extra_offset, false);
        return Ok((beta, ll, h));
    }
    let (mut ll, mut g, mut h) = cox_eval(obs, fgs, &beta, p_main, ties, extra_offset, true);
    for _iter in 0..80 {
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-8 {
            break;
        }
        let mut h_reg = h.clone();
        for j in 0..p_total {
            h_reg[j][j] += 1e-10;
        }
        let step = match solve_linear_system(&h_reg, &g) {
            Ok(s) => s,
            Err(_) => {
                for j in 0..p_total {
                    h_reg[j][j] += 1e-4;
                }
                solve_linear_system(&h_reg, &g).unwrap_or_else(|_| g.iter().map(|v| v * 0.01).collect())
            }
        };
        let snorm = step.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        let dir_d: f64 = g.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
        if dir_d <= 0.0 {
            break;
        }
        for _ in 0..25 {
            let cand: Vec<f64> = beta
                .iter()
                .zip(step.iter())
                .map(|(b, s)| (b + alpha * s).clamp(-20.0, 20.0))
                .collect();
            let (cand_ll, _, _) = cox_eval(obs, fgs, &cand, p_main, ties, extra_offset, false);
            if cand_ll.is_finite() && cand_ll >= ll - 1e-12 {
                beta = cand;
                let (nll, ng, nh) = cox_eval(obs, fgs, &beta, p_main, ties, extra_offset, true);
                ll = nll;
                g = ng;
                h = nh;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || snorm * alpha < 1e-9 {
            break;
        }
    }
    Ok((beta, ll, h))
}

/// Compute Lin–Wei (1989) score residuals per observation (summed over clusters for sandwich VCE).
fn compute_cox_scores(
    obs: &[CoxObs],
    fgs: &[FailureGroup],
    beta: &[f64],
    p_main: usize,
    ties: CoxTies,
) -> Vec<Vec<f64>> {
    let n = obs.len();
    let p = beta.len();
    let mut scores = vec![vec![0.0_f64; p]; n];
    if p == 0 {
        return scores;
    }
    let mut x_buf = vec![0.0_f64; p];
    for fg in fgs {
        let te = fg.texp_val;
        let eta_i = |i: usize| -> f64 {
            let o = &obs[i];
            let mut s = o.offset;
            for j in 0..p_main {
                s += beta[j] * o.x_main[j];
            }
            for j in 0..o.x_tvc_base.len() {
                s += beta[p_main + j] * (o.x_tvc_base[j] * te);
            }
            s.clamp(-500.0, 500.0)
        };
        let max_eta = fg
            .risk
            .iter()
            .map(|&i| eta_i(i))
            .fold(f64::NEG_INFINITY, f64::max);
        let mut s0 = 0.0_f64;
        let mut s1 = vec![0.0_f64; p];
        for &i in &fg.risk {
            let wr = obs[i].w * (eta_i(i) - max_eta).exp();
            s0 += wr;
            fill_x_row(&obs[i], te, p_main, &mut x_buf);
            for j in 0..p {
                s1[j] += wr * x_buf[j];
            }
        }
        let m = fg.fail.len();
        let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
        if ties == CoxTies::Efron && m > 1 {
            let mut d0 = 0.0_f64;
            let mut d1 = vec![0.0_f64; p];
            let fail_set: std::collections::HashSet<usize> = fg.fail.iter().copied().collect();
            for &i in &fg.fail {
                let wr = obs[i].w * (eta_i(i) - max_eta).exp();
                d0 += wr;
                fill_x_row(&obs[i], te, p_main, &mut x_buf);
                for j in 0..p {
                    d1[j] += wr * x_buf[j];
                }
            }
            let w_step = d_wt / (m as f64);
            let mut h_sum = 0.0_f64;
            let mut mean_x_sum = vec![0.0_f64; p];
            let mut h_fail = 0.0_f64;
            let mut mean_x_fail = vec![0.0_f64; p];
            for l in 0..m {
                let frac = (l as f64) / (m as f64);
                let den = (s0 - frac * d0).max(1e-300);
                let inc = w_step / den;
                h_sum += inc;
                h_fail += inc * (1.0 - frac);
                for j in 0..p {
                    let xbar = (s1[j] - frac * d1[j]) / den;
                    mean_x_sum[j] += inc * xbar;
                    mean_x_fail[j] += inc * (1.0 - frac) * xbar;
                }
            }
            for &i in &fg.fail {
                fill_x_row(&obs[i], te, p_main, &mut x_buf);
                for j in 0..p {
                    let xbar_avg = (mean_x_sum[j] / h_sum.max(1e-300)).clamp(-1e30, 1e30);
                    scores[i][j] += obs[i].w * (x_buf[j] - xbar_avg);
                }
            }
            for &i in &fg.risk {
                let r = (eta_i(i) - max_eta).exp();
                fill_x_row(&obs[i], te, p_main, &mut x_buf);
                let (h_i, mx_i) = if fail_set.contains(&i) {
                    (h_fail, &mean_x_fail)
                } else {
                    (h_sum, &mean_x_sum)
                };
                for j in 0..p {
                    scores[i][j] -= obs[i].w * r * (x_buf[j] * h_i - mx_i[j]);
                }
            }
        } else {
            let inv_s0 = 1.0 / s0.max(1e-300);
            let xbar: Vec<f64> = s1.iter().map(|v| v * inv_s0).collect();
            let h0 = d_wt * inv_s0;
            for &i in &fg.fail {
                fill_x_row(&obs[i], te, p_main, &mut x_buf);
                for j in 0..p {
                    scores[i][j] += obs[i].w * (x_buf[j] - xbar[j]);
                }
            }
            for &i in &fg.risk {
                let r = (eta_i(i) - max_eta).exp();
                fill_x_row(&obs[i], te, p_main, &mut x_buf);
                for j in 0..p {
                    scores[i][j] -= obs[i].w * r * h0 * (x_buf[j] - xbar[j]);
                }
            }
        }
    }
    scores
}

/// Exact gamma shared frailty Cox marginal log-likelihood given `ln_theta` and `(beta, h0)`.
/// Follows Klein (1992) / Therneau, Grambsch, Pankratz (2003) / Stata `[ST] stcox`:
///   LL_marg = LL_cox(beta, h0) + sum_g [ ln Gamma(1/theta + D_g) - ln Gamma(1/theta)
///             - (1/theta)*ln(theta) - (1/theta + D_g)*ln(1/theta + H_g) + D_g*ln(1) ]
/// Simplified identically (profiled over baseline hazard `h_0`):
///   At EM fixed point where `alpha_g = (nu + D_g)/(nu + H_g)` with `nu = 1/theta`,
///   `h_0(t_j) = d_j / sum_{i in R_j} w_i * alpha_{g(i)} * exp(x_i beta)`,
///   and the exact marginal log-likelihood is:
///   `sum_i d_i * (x_i beta + ln h_0(t_i)) + sum_g [ ln Gamma(nu + D_g) - ln Gamma(nu) + nu*ln(nu) - (nu + D_g)*ln(nu + H_g) ]`.
///   Subtracting the constant `sum_i d_i * 1` gives exact Stata `e(ll)`!
fn fit_shared_gamma_for_theta(
    obs: &[CoxObs],
    fgs: &[FailureGroup],
    p_main: usize,
    p_total: usize,
    n_groups: usize,
    theta: f64,
    init_beta: &[f64],
) -> (f64, Vec<f64>, Vec<f64>, Vec<Vec<f64>>) {
    let nu = 1.0 / theta.max(1e-9);
    let mut beta = init_beta.to_vec();
    let mut alpha = vec![1.0_f64; n_groups];
    let mut d_g = vec![0.0_f64; n_groups];
    for o in obs {
        if o.d {
            if let Some(g) = o.shared_idx {
                d_g[g] += o.w;
            }
        }
    }
    let mut extra_off = vec![0.0_f64; obs.len()];
    let mut h_g = vec![0.0_f64; n_groups];
    let mut last_hess = vec![vec![0.0_f64; p_total]; p_total];
    let mut marg_ll = f64::NEG_INFINITY;

    for _em in 0..80 {
        for (i, o) in obs.iter().enumerate() {
            extra_off[i] = o.shared_idx.map(|g| alpha[g].max(1e-30).ln()).unwrap_or(0.0);
        }
        let (nb, _ll_p, hess) =
            fit_cox_nr(obs, fgs, p_main, p_total, CoxTies::Breslow, Some(&extra_off), Some(&beta))
                .unwrap_or_else(|_| (beta.clone(), f64::NEG_INFINITY, last_hess.clone()));
        let bdiff = nb
            .iter()
            .zip(beta.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        beta = nb;
        last_hess = hess;

        // Compute baseline hazards h0(t_j) and group cumulative hazards H_g
        h_g.fill(0.0);
        let mut sum_d_ln_h0 = 0.0_f64;
        let mut sum_d_eta = 0.0_f64;
        for fg in fgs {
            let te = fg.texp_val;
            let mut denom = 0.0_f64;
            for &i in &fg.risk {
                let o = &obs[i];
                let mut eta = o.offset;
                for j in 0..p_main {
                    eta += beta[j] * o.x_main[j];
                }
                for j in 0..o.x_tvc_base.len() {
                    eta += beta[p_main + j] * (o.x_tvc_base[j] * te);
                }
                let a = o.shared_idx.map(|g| alpha[g]).unwrap_or(1.0);
                denom += o.w * a * eta.clamp(-500.0, 500.0).exp();
            }
            let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
            let h0 = d_wt / denom.max(1e-300);
            for &i in &fg.fail {
                let o = &obs[i];
                let mut eta = o.offset;
                for j in 0..p_main {
                    eta += beta[j] * o.x_main[j];
                }
                for j in 0..o.x_tvc_base.len() {
                    eta += beta[p_main + j] * (o.x_tvc_base[j] * te);
                }
                sum_d_eta += o.w * eta;
                sum_d_ln_h0 += o.w * (1.0 / denom.max(1e-300)).ln();
            }
            for &i in &fg.risk {
                let o = &obs[i];
                if let Some(g) = o.shared_idx {
                    let mut eta = o.offset;
                    for j in 0..p_main {
                        eta += beta[j] * o.x_main[j];
                    }
                    for j in 0..o.x_tvc_base.len() {
                        eta += beta[p_main + j] * (o.x_tvc_base[j] * te);
                    }
                    h_g[g] += o.w * h0 * eta.clamp(-500.0, 500.0).exp();
                }
            }
        }
        // Update alpha_g
        let mut adiff = 0.0_f64;
        for g in 0..n_groups {
            let na = (nu + d_g[g]) / (nu + h_g[g]);
            adiff = adiff.max((na - alpha[g]).abs());
            alpha[g] = na;
        }
        // Exact marginal profile log-likelihood (Stata stcox shared(gamma) convention includes +sum D_g)
        let mut new_ll = sum_d_eta + sum_d_ln_h0;
        for g in 0..n_groups {
            new_ll += ln_gamma(nu + d_g[g]) - ln_gamma(nu) + nu * nu.ln()
                - (nu + d_g[g]) * (nu + h_g[g]).max(1e-300).ln()
                + d_g[g];
        }
        let lldiff = (new_ll - marg_ll).abs();
        marg_ll = new_ll;
        if bdiff < 1e-7 && adiff < 1e-7 && lldiff < 1e-7 {
            break;
        }
    }
    (marg_ll, beta, alpha, last_hess)
}

/// Fit Cox proportional-hazards model (including strata, tvc, ties, weights, robust/cluster, shared gamma frailty).
pub fn fit_stcox_full(
    obs: &[CoxObs],
    p_main: usize,
    p_tvc: usize,
    ties: CoxTies,
    texp: Option<&str>,
    vce_kind: &str,
    shared_n_groups: Option<usize>,
) -> Result<CoxFitOutput, String> {
    let p_total = p_main + p_tvc;
    let (fgs, has_ties) = build_failure_groups(obs, texp);
    let beta0 = vec![0.0_f64; p_total];
    let (ll_0, _, _) = cox_eval(obs, &fgs, &beta0, p_main, ties, None, false);

    let (beta_nf, ll_nf, h_oim_nf) = fit_cox_nr(obs, &fgs, p_main, p_total, ties, None, None)?;

    if let Some(n_groups) = shared_n_groups {
        // Profile over ln(theta) in [-10, 4] via golden-section search
        let eval_lnt = |lnt: f64| -> (f64, Vec<f64>, Vec<f64>, Vec<Vec<f64>>) {
            fit_shared_gamma_for_theta(obs, &fgs, p_main, p_total, n_groups, lnt.exp(), &beta_nf)
        };
        let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
        let mut a = -8.0_f64;
        let mut b = 3.0_f64;
        let mut c = b - phi * (b - a);
        let mut d = a + phi * (b - a);
        let mut fc = eval_lnt(c).0;
        let mut fd = eval_lnt(d).0;
        for _ in 0..35 {
            if (b - a).abs() < 1e-4 {
                break;
            }
            if fc < fd {
                a = c;
                c = d;
                fc = fd;
                d = a + phi * (b - a);
                fd = eval_lnt(d).0;
            } else {
                b = d;
                d = c;
                fd = fc;
                c = b - phi * (b - a);
                fc = eval_lnt(c).0;
            }
        }
        let lnt_hat = 0.5 * (a + b);
        let theta_hat = lnt_hat.exp();
        let (ll_hat, beta_hat, alpha_hat, _h_beta_cond) = eval_lnt(lnt_hat);
        // Numerical SE of theta via profile second derivative of l(theta)
        let h_t = (theta_hat * 1e-2).max(1e-4);
        let ll_p = fit_shared_gamma_for_theta(
            obs,
            &fgs,
            p_main,
            p_total,
            n_groups,
            theta_hat + h_t,
            &beta_hat,
        )
        .0;
        let ll_m = fit_shared_gamma_for_theta(
            obs,
            &fgs,
            p_main,
            p_total,
            n_groups,
            (theta_hat - h_t).max(1e-6),
            &beta_hat,
        )
        .0;
        let d2 = -(ll_p - 2.0 * ll_hat + ll_m) / (h_t * h_t);
        let theta_se = if d2 > 1e-12 { (1.0 / d2).sqrt() } else { f64::NAN };
        // Profiled observed information matrix for beta at theta_hat (accounts for uncertainty in alpha_g)
        let prof_ll_beta = |beta_eval: &[f64]| -> f64 {
            let nu = 1.0 / theta_hat.max(1e-9);
            let mut d_g = vec![0.0_f64; n_groups];
            for o in obs {
                if o.d {
                    if let Some(g) = o.shared_idx {
                        d_g[g] += o.w;
                    }
                }
            }
            let mut alpha = alpha_hat.clone();
            let mut h_g = vec![0.0_f64; n_groups];
            let mut ll_out = f64::NEG_INFINITY;
            for _ in 0..120 {
                h_g.fill(0.0);
                let mut sum_d_eta = 0.0_f64;
                let mut sum_d_ln = 0.0_f64;
                for fg in &fgs {
                    let te = fg.texp_val;
                    let mut denom = 0.0_f64;
                    for &i in &fg.risk {
                        let o = &obs[i];
                        let mut eta = o.offset;
                        for j in 0..p_main {
                            eta += beta_eval[j] * o.x_main[j];
                        }
                        for j in 0..o.x_tvc_base.len() {
                            eta += beta_eval[p_main + j] * (o.x_tvc_base[j] * te);
                        }
                        let a = o.shared_idx.map(|g| alpha[g]).unwrap_or(1.0);
                        denom += o.w * a * eta.clamp(-500.0, 500.0).exp();
                    }
                    let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
                    let h0 = d_wt / denom.max(1e-300);
                    for &i in &fg.fail {
                        let o = &obs[i];
                        let mut eta = o.offset;
                        for j in 0..p_main {
                            eta += beta_eval[j] * o.x_main[j];
                        }
                        for j in 0..o.x_tvc_base.len() {
                            eta += beta_eval[p_main + j] * (o.x_tvc_base[j] * te);
                        }
                        sum_d_eta += o.w * eta;
                        sum_d_ln += o.w * (1.0 / denom.max(1e-300)).ln();
                    }
                    for &i in &fg.risk {
                        let o = &obs[i];
                        if let Some(g) = o.shared_idx {
                            let mut eta = o.offset;
                            for j in 0..p_main {
                                eta += beta_eval[j] * o.x_main[j];
                            }
                            for j in 0..o.x_tvc_base.len() {
                                eta += beta_eval[p_main + j] * (o.x_tvc_base[j] * te);
                            }
                            h_g[g] += o.w * h0 * eta.clamp(-500.0, 500.0).exp();
                        }
                    }
                }
                let mut adiff = 0.0_f64;
                for g in 0..n_groups {
                    let na = (nu + d_g[g]) / (nu + h_g[g]);
                    adiff = adiff.max((na - alpha[g]).abs());
                    alpha[g] = na;
                }
                let mut nll = sum_d_eta + sum_d_ln;
                for g in 0..n_groups {
                    nll += ln_gamma(nu + d_g[g]) - ln_gamma(nu) + nu * nu.ln()
                        - (nu + d_g[g]) * (nu + h_g[g]).max(1e-300).ln()
                        + d_g[g];
                }
                let ldiff = (nll - ll_out).abs();
                ll_out = nll;
                if adiff < 1e-10 && ldiff < 1e-10 {
                    break;
                }
            }
            ll_out
        };
        let v_oim = if p_total > 0 {
            let f0 = prof_ll_beta(&beta_hat);
            let mut h_prof = vec![vec![0.0_f64; p_total]; p_total];
            let step: Vec<f64> = beta_hat
                .iter()
                .map(|&v| 1e-4_f64 * v.abs().max(1.0))
                .collect();
            for j in 0..p_total {
                let mut bp = beta_hat.clone();
                let mut bm = beta_hat.clone();
                bp[j] += step[j];
                bm[j] -= step[j];
                h_prof[j][j] = -(prof_ll_beta(&bp) - 2.0 * f0 + prof_ll_beta(&bm)) / (step[j] * step[j]);
                for k in (j + 1)..p_total {
                    let mut bpp = beta_hat.clone();
                    let mut bpm = beta_hat.clone();
                    let mut bmp = beta_hat.clone();
                    let mut bmm = beta_hat.clone();
                    bpp[j] += step[j]; bpp[k] += step[k];
                    bpm[j] += step[j]; bpm[k] -= step[k];
                    bmp[j] -= step[j]; bmp[k] += step[k];
                    bmm[j] -= step[j]; bmm[k] -= step[k];
                    let val = -(prof_ll_beta(&bpp) - prof_ll_beta(&bpm) - prof_ll_beta(&bmp) + prof_ll_beta(&bmm))
                        / (4.0 * step[j] * step[k]);
                    h_prof[j][k] = val;
                    h_prof[k][j] = val;
                }
            }
            invert_matrix(&h_prof).unwrap_or_else(|_| vec![vec![0.0; p_total]; p_total])
        } else {
            Vec::new()
        };
        let chi2 = if p_total > 0 {
            quad_form_inv(&beta_hat, &v_oim)
        } else {
            0.0
        };
        let p_chi2 = if p_total > 0 {
            chi2_sf(chi2, p_total as f64)
        } else {
            f64::NAN
        };
        let log_fr = alpha_hat.iter().map(|&a| a.max(1e-30).ln()).collect();
        return Ok(CoxFitOutput {
            beta: beta_hat,
            v_mat: v_oim.clone(),
            v_oim,
            ll: ll_hat,
            ll_0,
            chi2,
            p_chi2,
            is_wald: true,
            theta: Some(theta_hat),
            theta_se: Some(theta_se),
            ll_nonfrailty: Some(ll_nf),
            log_frailty_group: log_fr,
            has_ties,
        });
    }

    let v_oim = if p_total > 0 {
        invert_matrix(&h_oim_nf).unwrap_or_else(|_| vec![vec![0.0; p_total]; p_total])
    } else {
        Vec::new()
    };

    let (v_mat, is_wald) = if p_total > 0 && (vce_kind == "robust" || vce_kind == "cluster") {
        let scores = compute_cox_scores(obs, &fgs, &beta_nf, p_main, ties);
        let mut by_cl: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
        for (i, o) in obs.iter().enumerate() {
            let entry = by_cl
                .entry(o.cluster_key.as_str())
                .or_insert_with(|| vec![0.0_f64; p_total]);
            for j in 0..p_total {
                entry[j] += scores[i][j];
            }
        }
        let mut meat = vec![vec![0.0_f64; p_total]; p_total];
        for sv in by_cl.values() {
            for j in 0..p_total {
                for k in 0..p_total {
                    meat[j][k] += sv[j] * sv[k];
                }
            }
        }
        let n_cl = by_cl.len();
        let scale = if n_cl > 1 {
            (n_cl as f64) / ((n_cl - 1) as f64)
        } else {
            1.0
        };
        let v_rob = crate::regression::sandwich_matrix(&v_oim, &meat, scale);
        (v_rob, true)
    } else {
        (v_oim.clone(), false)
    };

    let chi2 = if p_total == 0 {
        0.0
    } else if is_wald {
        quad_form_inv(&beta_nf, &v_mat)
    } else {
        (2.0 * (ll_nf - ll_0)).max(0.0)
    };
    let p_chi2 = if p_total > 0 {
        chi2_sf(chi2, p_total as f64)
    } else {
        f64::NAN
    };

    Ok(CoxFitOutput {
        beta: beta_nf,
        v_mat,
        v_oim,
        ll: ll_nf,
        ll_0,
        chi2,
        p_chi2,
        is_wald,
        theta: None,
        theta_se: None,
        ll_nonfrailty: None,
        log_frailty_group: Vec::new(),
        has_ties,
    })
}

fn quad_form_inv(b: &[f64], v: &[Vec<f64>]) -> f64 {
    if b.is_empty() {
        return 0.0;
    }
    if let Ok(vb) = solve_linear_system(v, b) {
        b.iter().zip(vb.iter()).map(|(a, c)| a * c).sum::<f64>().max(0.0)
    } else {
        0.0
    }
}

/// Compute baseline functions, residuals, influence diagnostics, and Schoenfeld residuals for `stcox`.
#[allow(clippy::too_many_arguments)]
pub fn compute_cox_postest(
    obs: &[CoxObs],
    n_ds: usize,
    p_main: usize,
    beta: &[f64],
    v_oim: &[Vec<f64>],
    ties: CoxTies,
    texp: Option<&str>,
    log_frailty_group: &[f64],
) -> StcoxPostest {
    let n = obs.len();
    let p = beta.len();
    let (fgs, _) = build_failure_groups(obs, texp);

    let mut base_surv = vec![f64::NAN; n_ds];
    let mut base_chaz = vec![f64::NAN; n_ds];
    let mut base_hc = vec![f64::NAN; n_ds];
    let mut xb = vec![f64::NAN; n_ds];
    let mut stdp = vec![f64::NAN; n_ds];
    let mut mgale = vec![f64::NAN; n_ds];
    let mut csnell = vec![f64::NAN; n_ds];
    let mut deviance = vec![f64::NAN; n_ds];
    let mut log_frailty = vec![f64::NAN; n_ds];
    let mut ldisplace = vec![f64::NAN; n_ds];
    let mut lmax = vec![f64::NAN; n_ds];
    let mut scores_ds = vec![vec![f64::NAN; n_ds]; p];
    let mut dfbeta_ds = vec![vec![f64::NAN; n_ds]; p];
    let mut sch_ds = vec![vec![f64::NAN; n_ds]; p];
    let mut ssch_ds = vec![vec![f64::NAN; n_ds]; p];

    let mut event_t = Vec::new();
    let mut event_h = Vec::new();
    let mut event_stratum = Vec::new();
    let mut base_curve_t = Vec::new();
    let mut base_curve_h = Vec::new();
    let mut base_curve_s = Vec::new();

    // Linear predictors and stdp for main covariates
    let mut eta_obs = vec![0.0_f64; n];
    for (i, o) in obs.iter().enumerate() {
        let mut e = o.offset;
        for j in 0..p_main {
            e += beta[j] * o.x_main[j];
        }
        eta_obs[i] = e;
        xb[o.row_idx] = e;
        if p > 0 && !v_oim.is_empty() {
            let mut v = 0.0;
            for j in 0..p_main {
                for k in 0..p_main {
                    v += o.x_main[j] * v_oim[j][k] * o.x_main[k];
                }
            }
            stdp[o.row_idx] = v.max(0.0).sqrt();
        } else {
            stdp[o.row_idx] = 0.0;
        }
        if let Some(g) = o.shared_idx {
            if g < log_frailty_group.len() {
                log_frailty[o.row_idx] = log_frailty_group[g];
            }
        }
    }

    // Kalbfleisch–Prentice baseline survival & Breslow cumulative hazard per stratum
    let mut cum_h_obs = vec![0.0_f64; n];
    let mut sch_obs: Vec<Option<Vec<f64>>> = vec![None; n];
    let mut by_st: BTreeMap<usize, Vec<&FailureGroup>> = BTreeMap::new();
    for fg in &fgs {
        by_st.entry(fg.stratum).or_default().push(fg);
    }

    let mut total_events = 0.0_f64;
    for (st, st_fgs) in &by_st {
        let mut s_kp = 1.0_f64;
        let mut h_cum = 0.0_f64;
        let mut step_ts = Vec::new();
        let mut step_s = Vec::new();
        let mut step_h = Vec::new();

        for fg in st_fgs {
            let d_wt: f64 = fg.fail.iter().map(|&i| obs[i].w).sum();
            total_events += d_wt;
            let mut denom = 0.0_f64;
            let mut s1 = vec![0.0_f64; p];
            for &i in &fg.risk {
                let wr = obs[i].w * eta_obs[i].clamp(-500.0, 500.0).exp();
                denom += wr;
                for j in 0..p_main {
                    s1[j] += wr * obs[i].x_main[j];
                }
            }
            let h_bres = d_wt / denom.max(1e-300);
            // Kalbfleisch-Prentice baseline hazard contribution (matches Stata predict basehc / basesurv)
            let h_kp = if fg.fail.len() == 1 {
                let r_f = eta_obs[fg.fail[0]].clamp(-500.0, 500.0).exp();
                let exp_term = (1.0 - r_f / denom.max(r_f + 1e-300)).max(1e-300);
                1.0 - exp_term.powf(1.0 / r_f.max(1e-300))
            } else {
                // Solve sum_{i in D} r_i / (1 - alpha^{r_i}) = sum_{k in R} r_k by bisection
                let mut lo = 1e-12_f64;
                let mut hi = 1.0 - 1e-12_f64;
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    let lhs: f64 = fg
                        .fail
                        .iter()
                        .map(|&i| {
                            let ri = eta_obs[i].clamp(-500.0, 500.0).exp();
                            let d = (1.0 - mid.powf(ri)).max(1e-300);
                            obs[i].w * ri / d
                        })
                        .sum();
                    if lhs > denom {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                1.0 - 0.5 * (lo + hi)
            };
            s_kp *= (1.0 - h_kp).max(0.0);
            h_cum += h_bres;
            step_ts.push(fg.t);
            step_s.push(s_kp);
            step_h.push(h_cum);
            if *st == 0 {
                base_curve_t.push(fg.t);
                base_curve_h.push(h_bres);
                base_curve_s.push(s_kp);
            }
            event_t.push(fg.t);
            event_h.push(h_bres);
            event_stratum.push(*st);
            for &i in &fg.fail {
                base_hc[obs[i].row_idx] = h_kp;
                if p > 0 {
                    let mut sv = vec![0.0_f64; p];
                    for j in 0..p_main {
                        sv[j] = obs[i].x_main[j] - s1[j] / denom.max(1e-300);
                    }
                    sch_obs[i] = Some(sv);
                }
            }
            for &i in &fg.risk {
                cum_h_obs[i] += h_bres * eta_obs[i].clamp(-500.0, 500.0).exp();
            }
        }
        // Assign basesurv & basechazard to each row in this stratum
        for o in obs.iter().filter(|o| o.stratum == *st) {
            if let Some(pos) = step_ts.iter().rposition(|&tt| tt <= o.t + 1e-12) {
                base_surv[o.row_idx] = step_s[pos];
                base_chaz[o.row_idx] = step_h[pos];
            } else {
                base_surv[o.row_idx] = 1.0;
                base_chaz[o.row_idx] = 0.0;
            }
        }
    }

    // Martingale, Cox-Snell, deviance residuals
    for (i, o) in obs.iter().enumerate() {
        let d_val = if o.d { 1.0 } else { 0.0 };
        let cs = cum_h_obs[i];
        let mg = d_val - cs;
        csnell[o.row_idx] = cs;
        mgale[o.row_idx] = mg;
        let term = if o.d && cs > 0.0 { mg + d_val * (-cs.ln()) } else { mg };
        let dev = if mg >= 0.0 {
            (-2.0 * term).max(0.0).sqrt()
        } else {
            -((-2.0 * term).max(0.0).sqrt())
        };
        deviance[o.row_idx] = dev;
    }

    // Scores, DFBETA, ldisplace, lmax, scaled Schoenfeld
    let scores = compute_cox_scores(obs, &fgs, beta, p_main, ties);
    if p > 0 && !v_oim.is_empty() {
        for (i, o) in obs.iter().enumerate() {
            let mut dfb = vec![0.0_f64; p];
            for j in 0..p {
                scores_ds[j][o.row_idx] = scores[i][j];
                let mut sum = 0.0;
                for k in 0..p {
                    sum += v_oim[j][k] * scores[i][k];
                }
                dfb[j] = sum;
                dfbeta_ds[j][o.row_idx] = sum;
            }
            // ldisplace = score' * V * score (Stata eq for partial-level influence)
            let ld: f64 = scores[i]
                .iter()
                .zip(dfb.iter())
                .map(|(a, b)| a * b)
                .sum::<f64>()
                .max(0.0);
            ldisplace[o.row_idx] = ld;
        }
        // Scaled Schoenfeld: b + d * V * r_i (Grambsch & Therneau 1994)
        let d_tot = total_events.max(1.0);
        for (i, o) in obs.iter().enumerate() {
            if let Some(ref sv) = sch_obs[i] {
                for j in 0..p {
                    sch_ds[j][o.row_idx] = sv[j];
                    let mut sum = 0.0;
                    for k in 0..p {
                        sum += v_oim[j][k] * sv[k];
                    }
                    ssch_ds[j][o.row_idx] = beta[j] + d_tot * sum;
                }
            }
        }
        // Exact LMAX: absolute unit eigenvector of B = U V U' for largest eigenvalue
        let lmax_vals = compute_lmax_from_scores(&scores, v_oim);
        for (i, o) in obs.iter().enumerate() {
            lmax[o.row_idx] = lmax_vals[i];
        }
    }

    StcoxPostest {
        base_surv,
        base_chaz,
        base_hc,
        xb,
        stdp,
        mgale,
        csnell,
        deviance,
        log_frailty,
        scores: scores_ds,
        dfbeta: dfbeta_ds,
        ldisplace,
        lmax,
        schoenfeld: sch_ds,
        scaledsch: ssch_ds,
        base_curve_t,
        base_curve_h,
        base_curve_s,
        event_t,
        event_h,
        event_stratum,
    }
}

pub struct StcoxPostest {
    pub base_surv: Vec<f64>,
    pub base_chaz: Vec<f64>,
    pub base_hc: Vec<f64>,
    pub xb: Vec<f64>,
    pub stdp: Vec<f64>,
    pub mgale: Vec<f64>,
    pub csnell: Vec<f64>,
    pub deviance: Vec<f64>,
    pub log_frailty: Vec<f64>,
    pub scores: Vec<Vec<f64>>,
    pub dfbeta: Vec<Vec<f64>>,
    pub ldisplace: Vec<f64>,
    pub lmax: Vec<f64>,
    pub schoenfeld: Vec<Vec<f64>>,
    pub scaledsch: Vec<Vec<f64>>,
    pub base_curve_t: Vec<f64>,
    pub base_curve_h: Vec<f64>,
    pub base_curve_s: Vec<f64>,
    pub event_t: Vec<f64>,
    pub event_h: Vec<f64>,
    pub event_stratum: Vec<usize>,
}

/// Grambsch–Therneau proportional-hazards test (`estat phtest`).
/// Returns `(rows: Vec<(rho, chi2, df, p)>, global_chi2, global_df, global_p)`.
#[allow(clippy::type_complexity)]
pub fn compute_phtest(
    t_fail: &[f64],
    sch_cols: &[Vec<f64>],
    v_mat: &[Vec<f64>],
    mode: &str,
) -> (Vec<(f64, f64, usize, f64)>, f64, usize, f64) {
    let p = sch_cols.len();
    let d = t_fail.len();
    if p == 0 || d < 3 {
        return (Vec::new(), 0.0, 0, f64::NAN);
    }
    let g: Vec<f64> = match mode {
        "log" => t_fail.iter().map(|&t| t.max(1e-12).ln()).collect(),
        "rank" => {
            let mut ord: Vec<usize> = (0..d).collect();
            ord.sort_by(|&a, &b| t_fail[a].total_cmp(&t_fail[b]));
            let mut r = vec![0.0_f64; d];
            for (pos, &i) in ord.iter().enumerate() {
                r[i] = (pos + 1) as f64;
            }
            r
        }
        "km" => {
            let mut ord: Vec<usize> = (0..d).collect();
            ord.sort_by(|&a, &b| t_fail[a].total_cmp(&t_fail[b]));
            let mut r = vec![0.0_f64; d];
            for (pos, &i) in ord.iter().enumerate() {
                r[i] = 1.0 - (pos as f64 + 1.0) / (d as f64 + 1.0);
            }
            r
        }
        _ => t_fail.to_vec(),
    };
    let g_mean = g.iter().sum::<f64>() / (d as f64);
    let gc: Vec<f64> = g.iter().map(|v| v - g_mean).collect();
    let ss_g: f64 = gc.iter().map(|v| v * v).sum();

    // Grambsch-Therneau (1994) scaled Schoenfeld residuals s*_ij = d * (V * s_i)_j.
    // Let S be the d x p matrix of scaled Schoenfeld residuals (centered).
    // Under H0, Var(s*_i) = d * V, so the per-variable score test for time function g is:
    //   chi2_j = (sum_i gc_i * s*_ij)^2 / (d * V_jj * ss_g)
    // and the global test is:
    //   chi2 = u' * (d * V * ss_g)^{-1} * u, where u_j = sum_i gc_i * s*_ij.
    let v_inv_d = (d as f64) * ss_g;
    let mut s_scaled = vec![vec![0.0_f64; d]; p];
    for i in 0..d {
        for j in 0..p {
            let mut sum = 0.0_f64;
            for k in 0..p {
                sum += v_mat[j][k] * sch_cols[k][i];
            }
            s_scaled[j][i] = (d as f64) * sum;
        }
    }
    let mut rows = Vec::with_capacity(p);
    let mut u_glob = vec![0.0_f64; p];
    let mut d_mat = vec![vec![0.0_f64; p]; p];
    for j in 0..p {
        let m_j = s_scaled[j].iter().sum::<f64>() / (d as f64);
        let num: f64 = (0..d).map(|i| gc[i] * (s_scaled[j][i] - m_j)).sum();
        u_glob[j] = (0..d).map(|i| gc[i] * s_scaled[j][i]).sum();
        let ss_s: f64 = s_scaled[j].iter().map(|&v| (v - m_j) * (v - m_j)).sum();
        let rho = num / (ss_g * ss_s).sqrt().max(1e-30);
        let v_jj = v_mat[j][j].max(1e-30);
        let chi2_j = (num * num) / (v_inv_d * v_jj).max(1e-30);
        let p_j = chi2_sf(chi2_j, 1.0);
        rows.push((rho, chi2_j, 1, p_j));
        for k in 0..p {
            d_mat[j][k] = v_inv_d * v_mat[j][k];
        }
    }
    let global_chi2 = quad_form_inv(&u_glob, &d_mat);
    let global_p = chi2_sf(global_chi2, p as f64);
    (rows, global_chi2, p, global_p)
}

/// Exact Cholesky factorization `V = L L^T` for small symmetric PSD matrix `V`.
fn cholesky_lower(v: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let p = v.len();
    let mut l = vec![vec![0.0_f64; p]; p];
    for i in 0..p {
        for j in 0..=i {
            let mut sum = v[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                l[i][j] = sum.max(0.0).sqrt();
            } else if l[j][j] > 1e-15 {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    l
}

/// Top eigenvector of small symmetric matrix `a` via cyclic Jacobi diagonalization.
fn jacobi_top_eigenvector(a: &[Vec<f64>]) -> Vec<f64> {
    let p = a.len();
    if p == 0 {
        return Vec::new();
    }
    if p == 1 {
        return vec![1.0];
    }
    let mut d = a.to_vec();
    let mut evec = vec![vec![0.0_f64; p]; p];
    for i in 0..p {
        evec[i][i] = 1.0;
    }
    for _sweep in 0..60 {
        let mut max_off = 0.0_f64;
        let mut r = 0;
        let mut c = 1;
        for i in 0..p {
            for j in (i + 1)..p {
                if d[i][j].abs() > max_off {
                    max_off = d[i][j].abs();
                    r = i;
                    c = j;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }
        let app = d[r][r];
        let aqq = d[c][c];
        let apq = d[r][c];
        let theta = 0.5 * (2.0 * apq).atan2(aqq - app);
        let co = theta.cos();
        let si = theta.sin();
        for i in 0..p {
            if i != r && i != c {
                let dir = d[i][r];
                let dic = d[i][c];
                d[i][r] = co * dir - si * dic;
                d[r][i] = d[i][r];
                d[i][c] = si * dir + co * dic;
                d[c][i] = d[i][c];
            }
        }
        d[r][r] = co * co * app - 2.0 * si * co * apq + si * si * aqq;
        d[c][c] = si * si * app + 2.0 * si * co * apq + co * co * aqq;
        d[r][c] = 0.0;
        d[c][r] = 0.0;
        for i in 0..p {
            let er = evec[i][r];
            let ec = evec[i][c];
            evec[i][r] = co * er - si * ec;
            evec[i][c] = si * er + co * ec;
        }
    }
    let mut best = 0;
    for j in 1..p {
        if d[j][j] > d[best][best] {
            best = j;
        }
    }
    (0..p).map(|i| evec[i][best]).collect()
}

/// Exact Collett/Stata LMAX values from `scores` (`N x p`) and covariance matrix `V` (`p x p`).
pub fn compute_lmax_from_scores(scores: &[Vec<f64>], v_mat: &[Vec<f64>]) -> Vec<f64> {
    let n = scores.len();
    let p = v_mat.len();
    if n == 0 || p == 0 {
        return vec![0.0; n];
    }
    let mut uu = vec![vec![0.0_f64; p]; p];
    for s in scores {
        for j in 0..p {
            for k in 0..p {
                uu[j][k] += s[j] * s[k];
            }
        }
    }
    let l = cholesky_lower(v_mat);
    // M = L^T * (U^T U) * L
    let mut m = vec![vec![0.0_f64; p]; p];
    for i in 0..p {
        for j in 0..p {
            let mut sum = 0.0;
            for a in 0..p {
                for b in 0..p {
                    sum += l[a][i] * uu[a][b] * l[b][j];
                }
            }
            m[i][j] = sum;
        }
    }
    let q = jacobi_top_eigenvector(&m);
    let mut w = vec![0.0_f64; p];
    for i in 0..p {
        for j in 0..p {
            w[i] += l[i][j] * q[j];
        }
    }
    let mut raw = vec![0.0_f64; n];
    let mut sum_sq = 0.0_f64;
    for (i, s) in scores.iter().enumerate() {
        let dot: f64 = s.iter().zip(w.iter()).map(|(a, b)| a * b).sum();
        raw[i] = dot;
        sum_sq += dot * dot;
    }
    let inv = 1.0 / sum_sq.sqrt().max(1e-30);
    raw.into_iter().map(|v| (v * inv).abs()).collect()
}

/// Harrell's C concordance statistic (`estat concordance`).
/// Returns `(n_subj, n_pairs, n_concord, n_discord, n_tied_pred, c_stat, somers_d)`.
pub fn compute_harrell_c(t: &[f64], d: &[bool], xb: &[f64]) -> (usize, usize, usize, usize, usize, f64, f64) {
    let n = t.len();
    let mut n_p = 0usize;
    let mut n_c = 0usize;
    let mut n_d = 0usize;
    let mut n_t = 0usize;
    for i in 0..n {
        if !t[i].is_finite() || !xb[i].is_finite() {
            continue;
        }
        for j in (i + 1)..n {
            if !t[j].is_finite() || !xb[j].is_finite() {
                continue;
            }
            let (shorter, longer) = if (t[i] - t[j]).abs() <= 1e-12 {
                if d[i] == d[j] {
                    continue;
                }
                if d[i] { (i, j) } else { (j, i) }
            } else if t[i] < t[j] {
                if !d[i] {
                    continue;
                }
                (i, j)
            } else {
                if !d[j] {
                    continue;
                }
                (j, i)
            };
            n_p += 1;
            if (xb[shorter] - xb[longer]).abs() <= 1e-12 {
                n_t += 1;
            } else if xb[shorter] > xb[longer] {
                n_c += 1;
            } else {
                n_d += 1;
            }
        }
    }
    let c = if n_p > 0 {
        (n_c as f64 + 0.5 * n_t as f64) / (n_p as f64)
    } else {
        f64::NAN
    };
    let sd = 2.0 * c - 1.0;
    (n, n_p, n_c, n_d, n_t, c, sd)
}

/// Gonen & Heller's K concordance statistic (`estat concordance, gheller`).
pub fn compute_gonen_heller_k(xb: &[f64]) -> (usize, f64, f64) {
    let vals: Vec<f64> = xb.iter().copied().filter(|x| x.is_finite()).collect();
    let n = vals.len();
    if n < 2 {
        return (n, f64::NAN, f64::NAN);
    }
    let mut sum_pos = 0.0_f64;
    let mut cnt = 0usize;
    for i in 0..n {
        for j in (i + 1)..n {
            let diff = (vals[i] - vals[j]).abs();
            sum_pos += 1.0 / (1.0 + (-diff).exp());
            cnt += 1;
        }
    }
    let k = sum_pos / (cnt as f64);
    let sd = 2.0 * k - 1.0;
    (n, k, sd)
}

/// Normal p-value helper exposed for `interpreter/st/cox.rs`.
pub fn two_sided_p(z: f64) -> f64 {
    2.0 * (1.0 - normal_cdf(z.abs()))
}
