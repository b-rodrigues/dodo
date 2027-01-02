//! Tier B `[ST]` nonparametric survival, life tables, and epidemiological rates.
//!
//! Covers:
//! - `ltable`: actuarial life table with Greenwood SEs & log–log CIs
//! - `stci`: percentiles (Brookmeyer–Crowley CIs & Collett SE), restricted mean, extended mean
//! - `stir`: incidence-rate comparison with mid-p and exact binomial p-values
//! - `stmc`: Mantel–Cox rate ratio controlling for analysis time
//! - `stmh`: Mantel–Haenszel stratified rate ratio, heterogeneity test, and trend test
//! - `stptime`: person-time, incidence rates, and SMRs
//! - `strate`: tabulated failure rates and SMRs
//! - `sts`: Kaplan–Meier / Nelson–Aalen / smoothed hazard + weighted log-rank tests
//! - `stphplot` / `stcoxkm`: PH-assumption diagnostic plots (SVG)

use std::collections::BTreeMap;

use crate::graphics::{GraphOptions, PlotKind, Series};
use crate::regression::{chi2_sf, ln_gamma, normal_inv_cdf};
use crate::st::{compute_km_table, KmStep, SurvObs};

// ---------------------------------------------------------------------------
// Exact Poisson / Binomial tail helpers (for `stir`, `stptime`, `strate`)
// ---------------------------------------------------------------------------

/// `log P(Binomial(n, p) = k)` stably via `ln_gamma`.
pub fn ln_binom_pmf(n: usize, k: usize, p: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if p <= 0.0 {
        return if k == 0 { 0.0 } else { f64::NEG_INFINITY };
    }
    if p >= 1.0 {
        return if k == n { 0.0 } else { f64::NEG_INFINITY };
    }
    let nf = n as f64;
    let kf = k as f64;
    ln_gamma(nf + 1.0) - ln_gamma(kf + 1.0) - ln_gamma(nf - kf + 1.0)
        + kf * p.ln()
        + (nf - kf) * (1.0 - p).ln()
}

/// Exact two-sided and one-sided binomial p-values plus mid-p values for
/// `K ~ Binomial(n, p)` given observed `k`.
pub fn binomial_tests(n: usize, k: usize, p: f64) -> (f64, f64, f64, f64, f64, f64) {
    let mut p_lo = 0.0_f64;
    let mut p_hi = 0.0_f64;
    let mut p_eq = 0.0_f64;
    for i in 0..=n {
        let pr = ln_binom_pmf(n, i, p).exp();
        if i < k {
            p_lo += pr;
        } else if i == k {
            p_eq = pr;
            p_lo += pr;
            p_hi += pr;
        } else {
            p_hi += pr;
        }
    }
    let p_lo_exact = p_lo.clamp(0.0, 1.0);
    let p_hi_exact = p_hi.clamp(0.0, 1.0);
    let p_two_exact = (2.0 * p_lo_exact.min(p_hi_exact)).clamp(0.0, 1.0);
    let p_lo_mid = (p_lo_exact - 0.5 * p_eq).clamp(0.0, 1.0);
    let p_hi_mid = (p_hi_exact - 0.5 * p_eq).clamp(0.0, 1.0);
    let p_two_mid = (2.0 * p_lo_mid.min(p_hi_mid)).clamp(0.0, 1.0);
    (p_lo_exact, p_hi_exact, p_two_exact, p_lo_mid, p_hi_mid, p_two_mid)
}

/// Exact Cornfield/Clopper-Pearson CI for `Binomial(d1 + d0, p)` -> IRR = `p/(1-p) * (y0/y1)`.
pub fn exact_irr_ci(d1: usize, d0: usize, y1: f64, y0: f64, level: f64) -> (f64, f64) {
    let n = d1 + d0;
    let alpha = 1.0 - level / 100.0;
    let half = alpha / 2.0;
    if n == 0 || y1 <= 0.0 || y0 <= 0.0 {
        return (f64::NAN, f64::NAN);
    }
    let p_lo = if d1 == 0 {
        0.0
    } else {
        let mut lo = 0.0_f64;
        let mut hi = 1.0_f64;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let mut sum = 0.0;
            for i in d1..=n {
                sum += ln_binom_pmf(n, i, mid).exp();
            }
            if sum < half {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let p_hi = if d1 == n {
        1.0
    } else {
        let mut lo = 0.0_f64;
        let mut hi = 1.0_f64;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let mut sum = 0.0;
            for i in 0..=d1 {
                sum += ln_binom_pmf(n, i, mid).exp();
            }
            if sum > half {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let scale = y0 / y1;
    let lb = if p_lo <= 0.0 {
        0.0
    } else {
        (p_lo / (1.0 - p_lo)) * scale
    };
    let ub = if p_hi >= 1.0 {
        f64::INFINITY
    } else {
        (p_hi / (1.0 - p_hi)) * scale
    };
    (lb, ub)
}

/// Quadratic-error (log-normal) CI for a failure rate or SMR (`d / denom`).
pub fn rate_ci(d: f64, denom: f64, level: f64) -> (f64, f64, f64) {
    if denom <= 0.0 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let rate = d / denom;
    if d <= 0.0 {
        return (0.0, f64::NAN, f64::NAN);
    }
    let z = normal_inv_cdf(0.5 + level / 200.0);
    let se_ln = 1.0 / d.sqrt();
    (rate, rate * (-z * se_ln).exp(), rate * (z * se_ln).exp())
}

// ---------------------------------------------------------------------------
// `ltable` — Actuarial life table
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct LtableRow {
    pub t_lo: f64,
    pub t_hi: Option<f64>,
    pub beg_total: f64,
    pub deaths: f64,
    pub lost: f64,
    pub surv: f64,
    pub se_s: f64,
    pub lb_s: f64,
    pub ub_s: f64,
    pub haz: f64,
    pub se_h: f64,
    pub lb_h: f64,
    pub ub_h: f64,
}

/// Compute actuarial life table for `(t, d, w)` records.
///
/// `breaks`: optional custom interval cutpoints (e.g. `[120, 180, 210, 240]`);
/// if `width` is `Some(w)`, intervals are multiples of `w`. If both are absent,
/// unit-width intervals starting at each observed time are used.
pub fn compute_ltable(
    records: &[(f64, bool, f64)],
    width: Option<f64>,
    breaks: Option<&[f64]>,
    noadjust: bool,
    level: f64,
) -> Vec<LtableRow> {
    if records.is_empty() {
        return Vec::new();
    }
    let z = normal_inv_cdf(0.5 + level / 200.0);

    let intervals: Vec<(f64, Option<f64>)> = if let Some(b) = breaks {
        let mut bs = b.to_vec();
        bs.sort_by(|a, b| a.total_cmp(b));
        bs.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
        let mut ivs = Vec::with_capacity(bs.len());
        for i in 0..bs.len() {
            if i + 1 < bs.len() {
                ivs.push((bs[i], Some(bs[i + 1])));
            } else {
                ivs.push((bs[i], None));
            }
        }
        ivs
    } else {
        let w = width.unwrap_or(1.0);
        let min_t = records.iter().map(|r| r.0).fold(f64::INFINITY, f64::min);
        let max_t = records.iter().map(|r| r.0).fold(f64::NEG_INFINITY, f64::max);
        let start = (min_t / w).floor() * w;
        let mut cur = start;
        let mut ivs = Vec::new();
        while cur <= max_t + 1e-12 {
            ivs.push((cur, Some(cur + w)));
            cur += w;
        }
        ivs
    };

    let mut surv = 1.0_f64;
    let mut greenwood = 0.0_f64;
    let mut out = Vec::new();

    for (t_lo, t_hi_opt) in intervals {
        let mut beg = 0.0_f64;
        let mut d = 0.0_f64;
        let mut m = 0.0_f64;
        for &(t, fail, w) in records {
            if t >= t_lo - 1e-12 {
                beg += w;
                let in_iv = match t_hi_opt {
                    Some(t_hi) => t < t_hi - 1e-12,
                    None => true,
                };
                if in_iv {
                    if fail {
                        d += w;
                    } else {
                        m += w;
                    }
                }
            }
        }
        if beg <= 0.0 || (d <= 0.0 && m <= 0.0) {
            continue;
        }
        let n_adj = if noadjust { beg } else { beg - 0.5 * m };
        let q = if n_adj > 0.0 { (d / n_adj).clamp(0.0, 1.0) } else { 0.0 };
        surv *= (1.0 - q).max(0.0);
        if n_adj > d && n_adj > 0.0 {
            greenwood += d / (n_adj * (n_adj - d));
        }
        let se_s = if surv > 0.0 && greenwood > 0.0 {
            surv * greenwood.sqrt()
        } else {
            f64::NAN
        };
        let (lb_s, ub_s) = if surv > 0.0 && surv < 1.0 && greenwood > 0.0 {
            let s_ln = greenwood.sqrt() / surv.ln().abs();
            let lb = surv.powf((z * s_ln).exp());
            let ub = surv.powf((-z * s_ln).exp());
            (lb.clamp(0.0, 1.0), ub.clamp(0.0, 1.0))
        } else {
            (f64::NAN, f64::NAN)
        };
        // Hazard rate and variance (Gehan 1969, Stata [ST] ltable Methods and formulas)
        let (haz, se_h, lb_h, ub_h) = match t_hi_opt {
            Some(t_hi) => {
                let h_len = (t_hi - t_lo).max(1e-12);
                let denom = n_adj - 0.5 * d;
                if denom > 0.0 {
                    let haz = (d / denom) / h_len;
                    let fac = (1.0 - (0.5 * h_len * haz).powi(2)).max(0.0);
                    let se = if d > 0.0 {
                        haz * (fac / d).sqrt()
                    } else {
                        f64::NAN
                    };
                    let lb = if se.is_finite() { (haz - z * se).max(0.0) } else { f64::NAN };
                    let ub = if se.is_finite() { haz + z * se } else { f64::NAN };
                    (haz, se, lb, ub)
                } else {
                    (f64::NAN, f64::NAN, f64::NAN, f64::NAN)
                }
            }
            None => (f64::NAN, f64::NAN, f64::NAN, f64::NAN),
        };
        out.push(LtableRow {
            t_lo,
            t_hi: t_hi_opt,
            beg_total: beg,
            deaths: d,
            lost: m,
            surv,
            se_s,
            lb_s,
            ub_s,
            haz,
            se_h,
            lb_h,
            ub_h,
        });
    }
    out
}

// ---------------------------------------------------------------------------
// `stci` — Confidence intervals for percentiles, restricted mean, extended mean
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct StciResult {
    pub n_sub: usize,
    pub est: f64,
    pub se: f64,
    pub lb: f64,
    pub ub: f64,
    pub censored_max: bool,
}

/// Compute `p`-th percentile (e.g. `p=50.0` for median) matching Stata 19 `[ST] stci`.
pub fn compute_stci_percentile(obs: &[SurvObs], p_pct: f64, level: f64) -> StciResult {
    let n_sub = {
        let mut s = std::collections::BTreeSet::new();
        for o in obs {
            s.insert(o.id_key.as_str());
        }
        s.len()
    };
    let km = compute_km_table(obs, level);
    let target = 1.0 - p_pct / 100.0;
    let est_idx = km.iter().position(|s| s.surv <= target + 1e-12);
    let est = est_idx.map(|i| km[i].t).unwrap_or(f64::NAN);

    // Brookmeyer–Crowley CI via log(-log S(t)) confidence bounds
    let lb = km
        .iter()
        .find(|s| s.lb_s.is_finite() && s.lb_s <= target + 1e-12)
        .map(|s| s.t)
        .unwrap_or(f64::NAN);
    let ub = km
        .iter()
        .find(|s| s.ub_s.is_finite() && s.ub_s <= target + 1e-12)
        .map(|s| s.t)
        .unwrap_or(f64::NAN);

    // Collett / Klein–Moeschberger SE for percentile: se(S(t_p)) / f_hat(t_p)
    // using nominal percentile target = 1 - p/100 (matches Stata 19 [ST] stci)
    let se = if let Some(idx) = est_idx {
        let se_s = km[idx].se_s;
        let s_hi = (target + 0.05).min(1.0);
        let s_lo = (target - 0.05).max(0.0);
        let u_pair = km
            .iter()
            .rev()
            .find(|s| (s.d > 0.0 || s.lost > 0.0) && s.surv >= s_hi - 1e-12)
            .map(|s| (s.t, s.surv))
            .or(if target + 0.05 <= 1.0 + 1e-12 {
                Some((0.0, 1.0))
            } else {
                None
            });
        let l_pair = km
            .iter()
            .find(|s| (s.d > 0.0 || s.lost > 0.0) && s.surv <= s_lo + 1e-12)
            .map(|s| (s.t, s.surv));
        match (u_pair, l_pair) {
            (Some((ut, us)), Some((lt, ls))) if lt > ut + 1e-12 => {
                let f_hat = (us - ls) / (lt - ut);
                if f_hat > 0.0 && se_s.is_finite() {
                    se_s / f_hat
                } else {
                    f64::NAN
                }
            }
            _ => f64::NAN,
        }
    } else {
        f64::NAN
    };

    let censored_max = km.last().map(|s| s.surv > 1e-12).unwrap_or(false);
    StciResult {
        n_sub,
        est,
        se,
        lb,
        ub,
        censored_max,
    }
}

/// Restricted mean survival time (area under KM curve) with Klein–Moeschberger SE.
pub fn compute_stci_rmean(obs: &[SurvObs], level: f64) -> StciResult {
    let n_sub = {
        let mut s = std::collections::BTreeSet::new();
        for o in obs {
            s.insert(o.id_key.as_str());
        }
        s.len()
    };
    let km = compute_km_table(obs, level);
    if km.is_empty() {
        return StciResult {
            n_sub,
            est: f64::NAN,
            se: f64::NAN,
            lb: f64::NAN,
            ub: f64::NAN,
            censored_max: false,
        };
    }
    let z = normal_inv_cdf(0.5 + level / 200.0);
    let max_t = km.last().unwrap().t;
    let mut rmean = 0.0_f64;
    let mut prev_t = 0.0_f64;
    let mut prev_s = 1.0_f64;
    for step in &km {
        rmean += prev_s * (step.t - prev_t);
        prev_t = step.t;
        prev_s = step.surv;
    }
    // Variance: sum_i (A_i^2 * d_i / (n_i * (n_i - d_i))) where A_i = int_{t_i}^{max_t} S(u) du
    let mut var = 0.0_f64;
    let mut fail_count = 0usize;
    for (i, step) in km.iter().enumerate() {
        if step.d <= 0.0 || step.n_risk <= step.d {
            continue;
        }
        fail_count += 1;
        let mut area_after = 0.0_f64;
        let mut pt = step.t;
        let mut ps = step.surv;
        for next in &km[(i + 1)..] {
            area_after += ps * (next.t - pt);
            pt = next.t;
            ps = next.surv;
        }
        area_after += ps * (max_t - pt);
        var += area_after * area_after * step.d / (step.n_risk * (step.n_risk - step.d));
    }
    let se = if fail_count == 0 {
        0.0
    } else {
        var.max(0.0).sqrt()
    };
    let censored_max = km.last().map(|s| s.surv > 1e-12).unwrap_or(false);
    let (lb, ub) = if se.is_finite() {
        (rmean - z * se, rmean + z * se)
    } else {
        (f64::NAN, f64::NAN)
    };
    StciResult {
        n_sub,
        est: rmean,
        se,
        lb,
        ub,
        censored_max,
    }
}

/// Extended mean survival time (exponentially extending KM tail to zero).
pub fn compute_stci_emean(obs: &[SurvObs], level: f64) -> (StciResult, Vec<KmStep>) {
    let rm = compute_stci_rmean(obs, level);
    let km = compute_km_table(obs, level);
    if km.is_empty() {
        return (rm, km);
    }
    let last = km.last().unwrap();
    if last.surv <= 1e-12 || last.t <= 0.0 {
        return (rm, km);
    }
    // Exponential tail matching S(t_max): S_tail(t) = exp(-lambda * t) with lambda = -ln(S(t_max)) / t_max
    let lambda = (-last.surv.ln()) / last.t;
    let tail_area = if lambda > 0.0 {
        last.surv / lambda
    } else {
        0.0
    };
    let emean = rm.est + tail_area;
    (
        StciResult {
            n_sub: rm.n_sub,
            est: emean,
            se: f64::NAN,
            lb: f64::NAN,
            ub: f64::NAN,
            censored_max: true,
        },
        km,
    )
}

// ---------------------------------------------------------------------------
// `sts test` — All weighted log-rank tests (`logrank`, `wilcoxon`, `tware`, `peto`, `fh(p q)`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub enum StsTestWeight {
    Logrank,
    Wilcoxon,
    TaroneWare,
    Peto,
    FlemingHarrington(f64, f64),
}

#[derive(Debug, Clone)]
pub struct StsTestResult {
    pub group_labels: Vec<String>,
    pub obs_events: Vec<f64>,
    pub exp_events: Vec<f64>,
    pub sum_rank: Vec<f64>,
    pub chi2: f64,
    pub df: usize,
    pub p: f64,
    pub chi2_tr: Option<f64>,
    pub df_tr: Option<usize>,
    pub p_tr: Option<f64>,
    #[allow(clippy::type_complexity)]
    pub by_stratum: Vec<(String, Vec<f64>, Vec<f64>, f64, usize, f64)>,
}

pub fn compute_sts_test(
    obs: &[SurvObs],
    group_keys: &[String],
    strata_keys: &[String],
    weight: &StsTestWeight,
    trend: bool,
    detail: bool,
) -> Result<StsTestResult, String> {
    let mut uniq_groups: Vec<String> = group_keys.to_vec();
    uniq_groups.sort();
    uniq_groups.dedup();
    // Numeric sort if all parse as f64
    if uniq_groups.iter().all(|s| s.parse::<f64>().is_ok()) {
        uniq_groups.sort_by(|a, b| {
            a.parse::<f64>()
                .unwrap_or(0.0)
                .total_cmp(&b.parse::<f64>().unwrap_or(0.0))
        });
    }
    let g_cnt = uniq_groups.len();
    if g_cnt < 2 {
        return Err("sts test requires at least 2 groups (r(459))".to_string());
    }
    let g_idx_map: BTreeMap<&str, usize> = uniq_groups
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();

    #[allow(clippy::type_complexity)]
    let mut strata: BTreeMap<String, Vec<(f64, f64, bool, f64, usize)>> = BTreeMap::new();
    for i in 0..obs.len() {
        let g = *g_idx_map.get(group_keys[i].as_str()).unwrap();
        strata
            .entry(strata_keys[i].clone())
            .or_default()
            .push((obs[i].t0, obs[i].t, obs[i].d, obs[i].w, g));
    }

    let mut u_tot = vec![0.0_f64; g_cnt];
    let mut v_tot = vec![vec![0.0_f64; g_cnt]; g_cnt];
    let mut obs_tot = vec![0.0_f64; g_cnt];
    let mut exp_tot = vec![0.0_f64; g_cnt];
    let mut by_stratum = Vec::new();

    for (s_label, s_recs) in &strata {
        let mut fail_times: Vec<f64> = s_recs
            .iter()
            .filter(|r| r.2)
            .map(|r| r.1)
            .collect();
        fail_times.sort_by(|a, b| a.total_cmp(b));
        fail_times.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

        let mut u_s = vec![0.0_f64; g_cnt];
        let mut v_s = vec![vec![0.0_f64; g_cnt]; g_cnt];
        let mut obs_s = vec![0.0_f64; g_cnt];
        let mut exp_s = vec![0.0_f64; g_cnt];

        // Running KM (for FH) and Peto-Peto S~ (for Peto)
        let mut s_prev = 1.0_f64;
        let mut s_peto = 1.0_f64;

        for &ti in &fail_times {
            let mut n_ij = vec![0.0_f64; g_cnt];
            let mut d_ij = vec![0.0_f64; g_cnt];
            for &(t0, t, d, w, g) in s_recs {
                if t0 < ti - 1e-12 && t >= ti - 1e-12 {
                    n_ij[g] += w;
                }
                if d && (t - ti).abs() <= 1e-12 {
                    d_ij[g] += w;
                }
            }
            let n_i: f64 = n_ij.iter().sum();
            let d_i: f64 = d_ij.iter().sum();
            if n_i <= 0.0 || d_i <= 0.0 {
                continue;
            }
            // Peto-Peto-Prentice S~(t_i) = prod_{j<=i} (1 - d_j / (n_j + 1))
            let s_peto_cur = s_peto * (1.0 - d_i / (n_i + 1.0));
            let w_i = match *weight {
                StsTestWeight::Logrank => 1.0,
                StsTestWeight::Wilcoxon => n_i,
                StsTestWeight::TaroneWare => n_i.sqrt(),
                StsTestWeight::Peto => s_peto_cur,
                StsTestWeight::FlemingHarrington(p, q) => {
                    s_prev.max(0.0).powf(p) * (1.0 - s_prev).max(0.0).powf(q)
                }
            };
            s_peto = s_peto_cur;
            s_prev *= (1.0 - d_i / n_i).max(0.0);

            for j in 0..g_cnt {
                let e_ij = d_i * (n_ij[j] / n_i);
                obs_s[j] += d_ij[j];
                exp_s[j] += e_ij;
                u_s[j] += w_i * (d_ij[j] - e_ij);
            }
            if n_i > 1.0 {
                let factor = w_i * w_i * d_i * (n_i - d_i) / (n_i * n_i * (n_i - 1.0));
                for j in 0..g_cnt {
                    for k in 0..g_cnt {
                        let delta = if j == k { n_i } else { 0.0 };
                        v_s[j][k] += factor * n_ij[j] * (delta - n_ij[k]);
                    }
                }
            }
        }
        for j in 0..g_cnt {
            obs_tot[j] += obs_s[j];
            exp_tot[j] += exp_s[j];
            u_tot[j] += u_s[j];
            for k in 0..g_cnt {
                v_tot[j][k] += v_s[j][k];
            }
        }
        if detail {
            let (c2, df, p) = quad_form_chi2(&u_s, &v_s);
            by_stratum.push((s_label.clone(), obs_s, exp_s, c2, df, p));
        }
    }

    let (chi2, df, p) = quad_form_chi2(&u_tot, &v_tot);
    let (chi2_tr, df_tr, p_tr) = if trend {
        let scores: Vec<f64> = uniq_groups
            .iter()
            .enumerate()
            .map(|(j, lbl)| lbl.parse::<f64>().unwrap_or(j as f64))
            .collect();
        let num: f64 = (0..g_cnt).map(|j| scores[j] * u_tot[j]).sum();
        let mut den = 0.0_f64;
        for j in 0..g_cnt {
            for k in 0..g_cnt {
                den += scores[j] * v_tot[j][k] * scores[k];
            }
        }
        let c2 = if den > 0.0 {
            (num * num / den).max(0.0)
        } else {
            0.0
        };
        (Some(c2), Some(1usize), Some(chi2_sf(c2, 1.0)))
    } else {
        (None, None, None)
    };

    Ok(StsTestResult {
        group_labels: uniq_groups,
        obs_events: obs_tot,
        exp_events: exp_tot,
        sum_rank: u_tot,
        chi2,
        df,
        p,
        chi2_tr,
        df_tr,
        p_tr,
        by_stratum,
    })
}

fn quad_form_chi2(u: &[f64], v: &[Vec<f64>]) -> (f64, usize, f64) {
    let g = u.len();
    if g < 2 {
        return (0.0, 0, f64::NAN);
    }
    let df = g - 1;
    let mut v_sub = vec![vec![0.0_f64; df]; df];
    for j in 0..df {
        for k in 0..df {
            v_sub[j][k] = v[j][k];
        }
    }
    let Ok(v_inv) = crate::regression::invert_matrix(&v_sub) else {
        return (0.0, df, f64::NAN);
    };
    let mut c2 = 0.0_f64;
    for j in 0..df {
        for k in 0..df {
            c2 += u[j] * v_inv[j][k] * u[k];
        }
    }
    let c2 = c2.max(0.0);
    (c2, df, chi2_sf(c2, df as f64))
}

// ---------------------------------------------------------------------------
// Kernel-smoothed hazard function (for `sts graph, hazard`)
// ---------------------------------------------------------------------------

pub fn compute_smoothed_hazard(
    steps: &[KmStep],
    kernel: &str,
    width_opt: Option<f64>,
    n_grid: usize,
) -> (Vec<f64>, Vec<f64>) {
    let events: Vec<(f64, f64)> = steps
        .iter()
        .filter(|s| s.d > 0.0 && s.n_risk > 0.0)
        .map(|s| (s.t, s.d / s.n_risk))
        .collect();
    if events.len() < 2 {
        return (Vec::new(), Vec::new());
    }
    let t_min = events.first().unwrap().0;
    let t_max = events.last().unwrap().0;
    let range = (t_max - t_min).max(1e-6);
    let b = width_opt.unwrap_or(0.2 * range).max(1e-6);
    let lo = t_min + 0.05 * range;
    let hi = t_max - 0.05 * range;
    let xs: Vec<f64> = (0..n_grid)
        .map(|i| lo + (hi - lo) * (i as f64) / ((n_grid.saturating_sub(1).max(1)) as f64))
        .collect();
    let ys: Vec<f64> = xs
        .iter()
        .map(|&t| {
            let mut sum = 0.0_f64;
            for &(tj, dh) in &events {
                let u = (t - tj) / b;
                let k = match kernel {
                    "gaussian" | "gauss" | "normal" => {
                        (-0.5 * u * u).exp() / (2.0 * std::f64::consts::PI).sqrt()
                    }
                    "biweight" => {
                        if u.abs() < 1.0 {
                            (15.0 / 16.0) * (1.0 - u * u).powi(2)
                        } else {
                            0.0
                        }
                    }
                    "rectangle" => {
                        if u.abs() < 1.0 {
                            0.5
                        } else {
                            0.0
                        }
                    }
                    _ => {
                        // epanechnikov / epan2 default
                        if u.abs() < 1.0 {
                            0.75 * (1.0 - u * u)
                        } else {
                            0.0
                        }
                    }
                };
                sum += k * dh;
            }
            (sum / b).max(0.0)
        })
        .collect();
    (xs, ys)
}

/// Build an SVG line/step plot for `sts graph`, optionally injecting risktable text.
pub fn render_sts_svg(
    series: &[Series],
    title: &str,
    x_title: &str,
    y_title: &str,
    extra_footer_lines: &[String],
) -> Result<String, String> {
    let opts = GraphOptions {
        title: Some(title.to_string()),
        xtitle: Some(x_title.to_string()),
        ytitle: Some(y_title.to_string()),
        ..Default::default()
    };
    let mut svg = crate::graphics::render_twoway_svg(series, x_title, &opts)?;
    if !extra_footer_lines.is_empty() {
        let mut add = String::new();
        for (i, line) in extra_footer_lines.iter().enumerate() {
            let y = 415 + i * 14;
            let esc = line
                .replace('&', "&amp;")
                .replace('<', "&lt;")
                .replace('>', "&gt;");
            add.push_str(&format!(
                "<text x=\"60\" y=\"{y}\" font-size=\"10\" fill=\"#222\">{esc}</text>\n"
            ));
        }
        if let Some(pos) = svg.rfind("</svg>") {
            svg.insert_str(pos, &add);
        }
    }
    Ok(svg)
}

/// Build a step-function series `(t, y)` from a KM curve starting at `(0, y0)`.
pub fn step_series(label: String, steps: &[KmStep], y0: f64, y_fn: impl Fn(&KmStep) -> f64) -> Series {
    let mut xs = Vec::with_capacity(steps.len() * 2 + 1);
    let mut ys = Vec::with_capacity(steps.len() * 2 + 1);
    xs.push(0.0);
    ys.push(y0);
    let mut cur_y = y0;
    for s in steps {
        xs.push(s.t);
        ys.push(cur_y);
        let ny = y_fn(s);
        xs.push(s.t);
        ys.push(ny);
        cur_y = ny;
    }
    Series {
        label,
        kind: PlotKind::Line,
        xs,
        ys,
    }
}
