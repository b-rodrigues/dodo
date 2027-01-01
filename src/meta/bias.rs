#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! `meta bias` (Egger, Harbord, Peters, Begg) and `meta trimfill`
//! (Duval & Tweedie 2000a/b nonparametric trim-and-fill).

use crate::errors::rc_err;
use crate::regression::normal_cdf;

use super::regress::{fit_meta_regress, MetaRegOptions, MetaRegResult};
use super::summarize::{pool_studies, PoolOptions, PoolResult};
use super::{MetaMethod, MetaModel};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BiasTestKind {
    Egger,
    Harbord,
    Peters,
    Begg,
}

impl BiasTestKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Egger => "egger",
            Self::Harbord => "harbord",
            Self::Peters => "peters",
            Self::Begg => "begg",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Self::Egger => "Egger",
            Self::Harbord => "Harbord",
            Self::Peters => "Peters",
            Self::Begg => "Begg",
        }
    }
}

#[derive(Debug, Clone)]
pub struct BiasRegResult {
    pub kind: BiasTestKind,
    pub reg: MetaRegResult,
    pub beta1: f64,
    pub se: f64,
    pub stat: f64,
    pub is_t: bool,
    pub df: usize,
    pub p: f64,
}

pub fn run_bias_regression(
    kind: BiasTestKind,
    es: &[f64],
    se: &[f64],
    binary_2x2: Option<(&[f64], &[f64], &[f64], &[f64])>,
    estype: &str,
    mod_cols: &[Vec<f64>],
    mod_names: &[String],
    opts: &MetaRegOptions,
) -> Result<BiasRegResult, String> {
    let k = es.len();
    let (y, se_eff, m_col, m_name, kept_rows) = match kind {
        BiasTestKind::Egger => (
            es.to_vec(),
            se.to_vec(),
            se.to_vec(),
            "_meta_se".to_string(),
            (0..k).collect::<Vec<usize>>(),
        ),
        BiasTestKind::Harbord => {
            let Some((a, b, c, d)) = binary_2x2 else {
                return Err(rc_err(
                    498,
                    "Harbord test requires two-group binary data declared with meta esize",
                ));
            };
            let mut yv = Vec::with_capacity(k);
            let mut sev = Vec::with_capacity(k);
            let mut mv = Vec::with_capacity(k);
            let mut kr = Vec::with_capacity(k);
            for i in 0..k {
                let n1 = a[i] + b[i];
                let n2 = c[i] + d[i];
                let nt = n1 + n2;
                let events = a[i] + c[i];
                let nonevents = b[i] + d[i];
                if nt <= 1.0 || events <= 0.0 || nonevents <= 0.0 {
                    continue;
                }
                let (zj, vj) = if estype == "lnrratio" {
                    let z = (a[i] * nt - events * n1) / nonevents;
                    let v = n1 * n2 * events / (nt * nonevents);
                    (z, v)
                } else {
                    let z = a[i] - events * n1 / nt;
                    let v = n1 * n2 * events * nonevents / (nt * nt * (nt - 1.0));
                    (z, v)
                };
                if vj <= 0.0 || !vj.is_finite() || !zj.is_finite() {
                    continue;
                }
                yv.push(zj / vj);
                sev.push(1.0 / vj.sqrt());
                mv.push(1.0 / vj.sqrt());
                kr.push(i);
            }
            if kr.len() < 3 || kr.len() <= 1 + mod_cols.len() {
                return Err(rc_err(498, "insufficient studies with nonzero score variance in Harbord test"));
            }
            (yv, sev, mv, "1/sqrt(V)".to_string(), kr)
        }
        BiasTestKind::Peters => {
            let Some((a, b, c, d)) = binary_2x2 else {
                return Err(rc_err(
                    498,
                    "Peters test requires two-group binary data declared with meta esize",
                ));
            };
            let mut yv = Vec::with_capacity(k);
            let mut sev = Vec::with_capacity(k);
            let mut mv = Vec::with_capacity(k);
            let mut kr = Vec::with_capacity(k);
            for i in 0..k {
                let n1 = a[i] + b[i];
                let n2 = c[i] + d[i];
                let nt = n1 + n2;
                let events = a[i] + c[i];
                let nonevents = b[i] + d[i];
                if nt <= 0.0 || events <= 0.0 || nonevents <= 0.0 {
                    continue;
                }
                let w = events * nonevents / nt;
                if w <= 0.0 || !w.is_finite() || !es[i].is_finite() {
                    continue;
                }
                yv.push(es[i]);
                sev.push(1.0 / w.sqrt());
                mv.push(1.0 / nt);
                kr.push(i);
            }
            if kr.len() < 3 || kr.len() <= 1 + mod_cols.len() {
                return Err(rc_err(498, "insufficient studies with nonzero weight in Peters test"));
            }
            (yv, sev, mv, "1/n".to_string(), kr)
        }
        BiasTestKind::Begg => unreachable!(),
    };

    let n_kept = kept_rows.len();
    let mut x = Vec::with_capacity(n_kept);
    for (li, &orig_i) in kept_rows.iter().enumerate() {
        let mut row = Vec::with_capacity(2 + mod_cols.len());
        row.push(m_col[li]);
        for mc in mod_cols {
            row.push(mc[orig_i]);
        }
        row.push(1.0);
        x.push(row);
    }
    let mut col_names = vec![m_name];
    col_names.extend(mod_names.iter().cloned());
    col_names.push("_cons".to_string());

    let mut reg_opts = opts.clone();
    reg_opts.noconstant = false;
    let reg = fit_meta_regress(
        &y,
        &se_eff,
        &x,
        col_names,
        mod_names.to_vec(),
        kept_rows,
        String::new(),
        "_meta_es".to_string(),
        "_meta_se".to_string(),
        &reg_opts,
    )?;

    Ok(BiasRegResult {
        kind,
        beta1: reg.b[0],
        se: reg.se[0],
        stat: reg.stats[0],
        is_t: reg.use_t,
        df: reg.df_r,
        p: reg.pvals[0],
        reg,
    })
}

#[derive(Debug, Clone)]
pub struct BeggResult {
    pub k: usize,
    pub score: f64,
    pub se_score: f64,
    pub z: f64,
    pub p: f64,
    pub tau_a: f64,
    pub tau_b: f64,
}

/// Begg & Mazumdar (1994) nonparametric rank correlation test.
pub fn run_begg_test(es: &[f64], se: &[f64]) -> Result<BeggResult, String> {
    let k = es.len();
    if k < 3 {
        return Err(rc_err(2001, "insufficient observations for Begg test"));
    }
    let v: Vec<f64> = se.iter().map(|s| s * s).collect();
    let w: Vec<f64> = v.iter().map(|&vi| 1.0 / vi).collect();
    let sw: f64 = w.iter().sum();
    let theta_iv: f64 = w.iter().zip(es.iter()).map(|(wi, yi)| wi * yi).sum::<f64>() / sw;
    let inv_sw = 1.0 / sw;
    let t_std: Vec<f64> = (0..k)
        .map(|i| {
            let vs = (v[i] - inv_sw).max(1e-18);
            (es[i] - theta_iv) / vs.sqrt()
        })
        .collect();

    // Kendall's score S and tie-adjusted variance
    let mut s = 0.0_f64;
    for i in 0..k {
        for j in (i + 1)..k {
            let dx = t_std[j] - t_std[i];
            let dy = v[j] - v[i];
            if dx != 0.0 && dy != 0.0 {
                if (dx > 0.0) == (dy > 0.0) {
                    s += 1.0;
                } else {
                    s -= 1.0;
                }
            }
        }
    }
    let n = k as f64;
    let n0 = n * (n - 1.0) / 2.0;
    let (v_var, t_ties) = tie_stats(&v);
    let (x_var, x_ties) = tie_stats(&t_std);
    let var_s = (n * (n - 1.0) * (2.0 * n + 5.0) - v_var - x_var) / 18.0;
    let se_score = var_s.max(1e-18).sqrt();
    let s_cc = if s > 0.0 {
        (s - 1.0).max(0.0)
    } else if s < 0.0 {
        (s + 1.0).min(0.0)
    } else {
        0.0
    };
    let z = s_cc / se_score;
    let p = 2.0 * (1.0 - normal_cdf(z.abs()));
    let tau_a = s / n0;
    let denom_b = ((n0 - t_ties) * (n0 - x_ties)).sqrt();
    let tau_b = if denom_b > 0.0 { s / denom_b } else { 0.0 };

    Ok(BeggResult {
        k,
        score: s,
        se_score,
        z,
        p,
        tau_a,
        tau_b,
    })
}

fn tie_stats(vals: &[f64]) -> (f64, f64) {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let mut vsum = 0.0;
    let mut tsum = 0.0;
    let mut i = 0;
    while i < s.len() {
        let mut j = i + 1;
        while j < s.len() && (s[j] - s[i]).abs() <= 1e-12 * s[i].abs().max(1.0) {
            j += 1;
        }
        let t = (j - i) as f64;
        if t > 1.0 {
            vsum += t * (t - 1.0) * (2.0 * t + 5.0);
            tsum += t * (t - 1.0) / 2.0;
        }
        i = j;
    }
    (vsum, tsum)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrimFillEstimator {
    Linear,
    Run,
    Quadratic,
}

impl TrimFillEstimator {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Linear => "linear",
            Self::Run => "run",
            Self::Quadratic => "quadratic",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Self::Linear => "Linear",
            Self::Run => "Run",
            Self::Quadratic => "Quadratic",
        }
    }
}

#[derive(Debug, Clone)]
pub struct TrimFillResult {
    pub k_obs: usize,
    pub k_imp: usize,
    pub k_tot: usize,
    pub side_left: bool,
    pub estimator: TrimFillEstimator,
    pub converged: bool,
    pub obs_pool: PoolResult,
    pub full_pool: PoolResult,
    pub imp_es: Vec<f64>,
    pub imp_se: Vec<f64>,
    pub iter_model: MetaModel,
    pub iter_method: MetaMethod,
    pub pool_model: MetaModel,
    pub pool_method: MetaMethod,
}

fn estimate_k0(centered: &[f64], estimator: TrimFillEstimator) -> usize {
    let k = centered.len();
    // Rank by absolute value ascending (1..=k)
    let mut order: Vec<usize> = (0..k).collect();
    order.sort_by(|&a, &b| centered[a].abs().total_cmp(&centered[b].abs()));
    let mut ranks = vec![0.0_f64; k];
    // Handle ties with average rank
    let mut i = 0;
    while i < k {
        let mut j = i + 1;
        while j < k && (centered[order[j]].abs() - centered[order[i]].abs()).abs() <= 1e-14 {
            j += 1;
        }
        let avg_r = 0.5 * ((i + 1) + j) as f64;
        for &idx in &order[i..j] {
            ranks[idx] = avg_r;
        }
        i = j;
    }

    match estimator {
        TrimFillEstimator::Run => {
            // Length of rightmost run of positive centered values in abs-rank order
            let mut max_neg_rank = 0.0_f64;
            for idx in 0..k {
                if centered[idx] < 0.0 && ranks[idx] > max_neg_rank {
                    max_neg_rank = ranks[idx];
                }
            }
            let gamma_star = (k as f64) - max_neg_rank;
            (gamma_star - 1.0).max(0.0).round() as usize
        }
        TrimFillEstimator::Linear => {
            let tk: f64 = (0..k)
                .filter(|&idx| centered[idx] > 0.0)
                .map(|idx| ranks[idx])
                .sum();
            let kf = k as f64;
            let l0 = (4.0 * tk - kf * (kf + 1.0)) / (2.0 * kf - 1.0);
            l0.round().max(0.0) as usize
        }
        TrimFillEstimator::Quadratic => {
            let tk: f64 = (0..k)
                .filter(|&idx| centered[idx] > 0.0)
                .map(|idx| ranks[idx])
                .sum();
            let kf = k as f64;
            let disc = (2.0 * kf * kf - 4.0 * tk + 0.25).max(0.0);
            let q0 = kf - 0.5 - disc.sqrt();
            q0.round().max(0.0) as usize
        }
    }
}

pub fn run_trimfill(
    es: &[f64],
    se: &[f64],
    estimator: TrimFillEstimator,
    side_override: Option<bool>, // Some(true) = left, Some(false) = right
    iter_model: MetaModel,
    iter_method: MetaMethod,
    pool_model: MetaModel,
    pool_method: MetaMethod,
    level: f64,
    max_iter: usize,
) -> Result<TrimFillResult, String> {
    let k = es.len();
    if k < 3 {
        return Err(rc_err(2001, "insufficient observations for meta trimfill"));
    }

    let side_left = if let Some(s) = side_override {
        s
    } else {
        // Default: traditional Egger slope sign (>0 => left, <0 => right)
        let egg_opts = MetaRegOptions {
            model: MetaModel::Fixed,
            method: MetaMethod::InvVariance,
            multiplicative: true,
            tdist: true,
            level,
            ..Default::default()
        };
        let egg = run_bias_regression(
            BiasTestKind::Egger,
            es,
            se,
            None,
            "Generic",
            &[],
            &[],
            &egg_opts,
        )?;
        egg.beta1 >= 0.0
    };

    let sign = if side_left { 1.0 } else { -1.0 };
    let mut pairs: Vec<(f64, f64)> = es
        .iter()
        .zip(se.iter())
        .map(|(&y, &s)| (sign * y, s))
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let y_s: Vec<f64> = pairs.iter().map(|p| p.0).collect();
    let se_s: Vec<f64> = pairs.iter().map(|p| p.1).collect();

    let iter_opts = PoolOptions {
        model: iter_model,
        method: iter_method,
        level,
        ..Default::default()
    };
    let pool_opts = PoolOptions {
        model: pool_model,
        method: pool_method,
        level,
        ..Default::default()
    };

    let mut k0 = 0usize;
    let mut theta_hat = pool_studies(&y_s, &se_s, &iter_opts)?.theta;
    let mut converged = false;
    for _ in 0..max_iter {
        let centered: Vec<f64> = y_s.iter().map(|&yi| yi - theta_hat).collect();
        let k0_new = estimate_k0(&centered, estimator).min(k - 1);
        let n_trim = k - k0_new;
        let th_new = pool_studies(&y_s[..n_trim], &se_s[..n_trim], &iter_opts)?.theta;
        if k0_new == k0 && (th_new - theta_hat).abs() < 1e-10 {
            theta_hat = th_new;
            converged = true;
            break;
        }
        k0 = k0_new;
        theta_hat = th_new;
    }

    let mut imp_es = Vec::with_capacity(k0);
    let mut imp_se = Vec::with_capacity(k0);
    for j in 0..k0 {
        let idx = k - 1 - j;
        imp_es.push(sign * (2.0 * theta_hat - y_s[idx]));
        imp_se.push(se_s[idx]);
    }

    let obs_pool = pool_studies(es, se, &pool_opts)?;
    let mut full_es = es.to_vec();
    let mut full_se = se.to_vec();
    full_es.extend(&imp_es);
    full_se.extend(&imp_se);
    let full_pool = pool_studies(&full_es, &full_se, &pool_opts)?;

    Ok(TrimFillResult {
        k_obs: k,
        k_imp: k0,
        k_tot: k + k0,
        side_left,
        estimator,
        converged,
        obs_pool,
        full_pool,
        imp_es,
        imp_se,
        iter_model,
        iter_method,
        pool_model,
        pool_method,
    })
}
