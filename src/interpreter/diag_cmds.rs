//! Diagnostic, nonparametric, agreement, spline, and ROC commands:
//! `lv`, `stem`, `ladder`, `gladder`, `qladder`, `pnorm`, `lnskew0`, `pcorr`, `median`,
//! `symmetry`, `runtest`, `nptrend`, `kap`, `kapwgt`, `tetrachoric`, `orthog`,
//! `makespline`, `mkspline`, `linktest`, `lroc`, `lsens`, `roctab`, `roccomp`.

use super::*;
use crate::output::{print, println};
use crate::regression::{
    chi2_sf, fit_ols, invert_matrix, jacobi_eigen_symmetric, ln_gamma, normal_cdf, normal_inv_cdf,
    t_two_sided_p,
};
use std::collections::BTreeSet;

type CentileRow = (Option<char>, f64, f64, f64, f64, f64, f64, f64);
type MedianData = (String, String, Vec<(f64, f64)>, Vec<(f64, String)>);
type TabulateCounts = (String, String, Vec<String>, Option<Vec<f64>>, Vec<Vec<usize>>);
type CuzickData = (String, String, Vec<f64>, Vec<f64>, Vec<(f64, String)>);
type RankSumData = (Vec<String>, Vec<String>, Vec<Vec<f64>>, Vec<f64>, Vec<(f64, String)>);
type SignRankData = (Vec<f64>, Vec<f64>, String, String, Vec<(f64, String)>);
type RocData = (Vec<String>, Vec<usize>, Vec<f64>, Vec<Vec<f64>>, Vec<(String, Vec<f64>, Vec<f64>)>);
type RocCompareData = (Vec<String>, Vec<f64>, Vec<Vec<f64>>, Vec<(String, Vec<f64>, Vec<f64>)>);

// ---------------------------------------------------------------------------
// Local mathematical and dataset helpers
// ---------------------------------------------------------------------------

fn diag_betacf(x: f64, a: f64, b: f64) -> f64 {
    const MAX_IT: usize = 200;
    const EPS: f64 = 3e-12;
    const FPMIN: f64 = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=MAX_IT {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

fn diag_reg_incomplete_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * diag_betacf(x, a, b) / a
    } else {
        1.0 - bt * diag_betacf(1.0 - x, b, a) / b
    }
}

fn diag_exact_binom_ci(k: f64, n: f64, level: f64) -> (f64, f64) {
    let alpha = (100.0 - level) / 100.0;
    let target = alpha / 2.0;
    let lb = if k <= 0.0 {
        0.0
    } else {
        let mut lo = 0.0_f64;
        let mut hi = 1.0_f64;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let p = diag_reg_incomplete_beta(mid, k, n - k + 1.0);
            if p < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let ub = if k >= n {
        1.0
    } else {
        let mut lo = 0.0_f64;
        let mut hi = 1.0_f64;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let p = 1.0 - diag_reg_incomplete_beta(mid, k + 1.0, n - k);
            if p > target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    (lb, ub)
}

fn diag_log_choose(n: i64, k: i64) -> f64 {
    if k < 0 || k > n {
        return f64::NEG_INFINITY;
    }
    let k = k.min(n - k);
    if k <= 50 {
        let mut s = 0.0_f64;
        for i in 0..k {
            s += ((n - i) as f64).ln() - ((i + 1) as f64).ln();
        }
        s
    } else {
        ln_gamma(n as f64 + 1.0) - ln_gamma(k as f64 + 1.0) - ln_gamma((n - k) as f64 + 1.0)
    }
}

fn diag_hypergeom_log_pmf(x: i64, m1: i64, m0: i64, n1: i64) -> f64 {
    diag_log_choose(m1, x) + diag_log_choose(m0, n1 - x) - diag_log_choose(m1 + m0, n1)
}

fn diag_fisher_exact(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
    let ai = a.round() as i64;
    let bi = b.round() as i64;
    let ci = c.round() as i64;
    let di = d.round() as i64;
    let m1 = ai + bi;
    let m0 = ci + di;
    let n1 = ai + ci;
    let x_min = (n1 - m0).max(0);
    let x_max = m1.min(n1);
    let p_obs = diag_hypergeom_log_pmf(ai, m1, m0, n1).exp();
    let mut p_lo = 0.0;
    let mut p_hi = 0.0;
    let mut p_two = 0.0;
    for x in x_min..=x_max {
        let px = diag_hypergeom_log_pmf(x, m1, m0, n1).exp();
        if x <= ai {
            p_lo += px;
        }
        if x >= ai {
            p_hi += px;
        }
        if px <= p_obs * (1.0 + 1e-10) {
            p_two += px;
        }
    }
    (p_lo.min(p_hi).min(1.0), p_two.min(1.0))
}

fn diag_skewness_pop(vals: &[f64]) -> Option<f64> {
    let n = vals.len();
    if n < 3 {
        return None;
    }
    let nf = n as f64;
    let mean = vals.iter().sum::<f64>() / nf;
    let mut m2 = 0.0;
    let mut m3 = 0.0;
    for &x in vals {
        let d = x - mean;
        let d2 = d * d;
        m2 += d2;
        m3 += d2 * d;
    }
    m2 /= nf;
    m3 /= nf;
    if m2 <= 0.0 || !m2.is_finite() || !m3.is_finite() {
        return None;
    }
    Some(m3 / m2.powf(1.5))
}

/// D'Agostino (1970) skewness target `g1` corresponding to standard normal `z` at sample size `n`.
fn diag_dagostino_g1_for_z(n: f64, z: f64) -> f64 {
    let beta2 = (3.0 * (n * n + 27.0 * n - 70.0) * (n + 1.0) * (n + 3.0))
        / ((n - 2.0) * (n + 5.0) * (n + 7.0) * (n + 9.0));
    let w2 = -1.0 + (2.0 * (beta2 - 1.0)).sqrt();
    let delta = 1.0 / (0.5 * w2.ln()).sqrt();
    let alpha = (2.0 / (w2 - 1.0)).sqrt();
    let y = alpha * (z / delta).sinh();
    y / (((n + 1.0) * (n + 3.0)) / (6.0 * (n - 2.0))).sqrt()
}

/// Exact D'Agostino-Belanger-D'Agostino + Royston (1991c) sktest chi2(2) and p-value.
/// Matches `exec_sktest` in `src/interpreter/summary.rs`.
fn diag_sktest_chi2(vals: &[f64], noadjust: bool) -> Option<(f64, f64, f64, f64)> {
    let n = vals.len();
    if n < 8 {
        return None;
    }
    let nf = n as f64;
    let mean = vals.iter().sum::<f64>() / nf;
    let m2 = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / nf;
    if m2 <= 0.0 || !m2.is_finite() {
        return None;
    }
    let m3 = vals.iter().map(|&x| (x - mean).powi(3)).sum::<f64>() / nf;
    let m4 = vals.iter().map(|&x| (x - mean).powi(4)).sum::<f64>() / nf;
    let g1 = m3 / m2.powf(1.5);
    let b2 = m4 / (m2 * m2);

    let y = g1 * (((nf + 1.0) * (nf + 3.0)) / (6.0 * (nf - 2.0))).sqrt();
    let beta2_g1 = (3.0 * (nf * nf + 27.0 * nf - 70.0) * (nf + 1.0) * (nf + 3.0))
        / ((nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf + 9.0));
    let w2 = -1.0 + (2.0 * (beta2_g1 - 1.0)).sqrt();
    let delta = 1.0 / (0.5 * w2.ln()).sqrt();
    let alpha = (2.0 / (w2 - 1.0)).sqrt();
    let ya = y / alpha;
    let z1 = delta * (ya + (ya * ya + 1.0).sqrt()).ln();
    let p_skew = 2.0 * (1.0 - normal_cdf(z1.abs()));

    let e_b2 = 3.0 * (nf - 1.0) / (nf + 1.0);
    let var_b2 =
        (24.0 * nf * (nf - 2.0) * (nf - 3.0)) / ((nf + 1.0).powi(2) * (nf + 3.0) * (nf + 5.0));
    let x_k = (b2 - e_b2) / var_b2.sqrt();
    let sqrt_beta1 = (6.0 * (nf * nf - 5.0 * nf + 2.0) / ((nf + 7.0) * (nf + 9.0)))
        * ((6.0 * (nf + 3.0) * (nf + 5.0)) / (nf * (nf - 2.0) * (nf - 3.0))).sqrt();
    let a_k = 6.0
        + (8.0 / sqrt_beta1)
            * (2.0 / sqrt_beta1 + (1.0 + 4.0 / (sqrt_beta1 * sqrt_beta1)).sqrt());
    let inner = (1.0 - 2.0 / a_k) / (1.0 + x_k * (2.0 / (a_k - 4.0)).sqrt());
    let cbrt_inner = inner.signum() * inner.abs().powf(1.0 / 3.0);
    let z2 = ((1.0 - 2.0 / (9.0 * a_k)) - cbrt_inner) / (2.0 / (9.0 * a_k)).sqrt();
    let p_kurt = 2.0 * (1.0 - normal_cdf(z2.abs()));

    let k2_raw = z1 * z1 + z2 * z2;
    let (chi2, p_chi2) = if noadjust {
        (k2_raw, (-0.5 * k2_raw).exp())
    } else {
        let ln_p_raw = -0.5 * k2_raw;
        let zc = {
            let t = (-2.0 * ln_p_raw).max(0.0).sqrt();
            let mut z = if t > 1.0 {
                t - (2.515517 + 0.802853 * t + 0.010328 * t * t)
                    / (1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t)
            } else {
                -normal_inv_cdf(ln_p_raw.exp().clamp(1e-15, 1.0 - 1e-15))
            };
            if t > 5.0 {
                let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
                for _ in 0..6 {
                    let f = crate::regression::ln_normal_cdf(-z) - ln_p_raw;
                    let lp = -0.5 * z * z - half_ln_2pi;
                    let deriv = -(lp - crate::regression::ln_normal_cdf(-z)).exp();
                    if !deriv.is_finite() || deriv.abs() < 1e-30 {
                        break;
                    }
                    let step = (f / deriv).clamp(-2.0, 2.0);
                    z -= step;
                    if step.abs() < 1e-12 {
                        break;
                    }
                }
            } else {
                z = -normal_inv_cdf(ln_p_raw.exp().clamp(1e-15, 1.0 - 1e-15));
            }
            z
        };
        let lnn = nf.ln();
        let zt = 0.55 * nf.powf(0.2) - 0.21;
        let a1 = (-5.0 + 3.46 * lnn) * (-1.37 * lnn).exp();
        let b1 = 1.0 + (0.854 - 0.148 * lnn) * (-0.55 * lnn).exp();
        let denom = 1.0 - 2.37 * lnn;
        let a2 = a1 - (2.13 / denom) * zt;
        let b2_r = 2.13 / denom + b1;
        let z_adj = if zc < -1.0 {
            zc
        } else if zc < zt {
            a1 + b1 * zc
        } else {
            a2 + b2_r * zc
        };
        let ln_p_adj = crate::regression::ln_normal_cdf(-z_adj).min(0.0);
        let p_adj = ln_p_adj.exp().clamp(0.0, 1.0);
        (-2.0 * ln_p_adj, p_adj)
    };
    Some((p_skew, p_kurt, chi2, p_chi2))
}

fn diag_next_uniform(rng: &mut crate::rng::Mt64) -> f64 {
    (rng.next_u64() >> 11) as f64 / 9_007_199_254_740_992.0
}

fn diag_set_or_add_var(
    ds: &mut Dataset,
    name: &str,
    storage_type: VariableType,
    values: Vec<Cell>,
    format: Option<&str>,
    label: Option<&str>,
    replace: bool,
) -> Result<(), String> {
    if let Some(col) = ds.variable_index(name) {
        if !replace {
            return Err(rc_err(110, format!("variable {name} already defined")));
        }
        ds.variables[col].storage_type = storage_type;
        ds.variables[col].format = format
            .unwrap_or_else(|| default_format(storage_type))
            .to_string();
        if let Some(lbl) = label {
            ds.variables[col].label = lbl.to_string();
        }
        for (row, v) in ds.rows.iter_mut().zip(values) {
            row[col] = crate::dataset::coerce_cell(v, storage_type);
        }
        Ok(())
    } else {
        ds.add_variable(name.to_string(), storage_type, values)?;
        if let Some(col) = ds.variable_index(name) {
            if let Some(fmt) = format {
                ds.variables[col].format = fmt.to_string();
            }
            if let Some(lbl) = label {
                ds.variables[col].label = lbl.to_string();
            }
        }
        Ok(())
    }
}

fn diag_parse_numlist(s: &str) -> Result<Vec<f64>, String> {
    let mut out = Vec::new();
    for tok in s.split(|c: char| c.is_whitespace() || c == ',').filter(|t| !t.is_empty()) {
        let v: f64 = tok
            .parse()
            .map_err(|_| format!("invalid number in numlist: {tok}"))?;
        out.push(v);
    }
    Ok(out)
}

fn diag_sorted_percentile(sorted: &[f64], p: f64) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return sorted[0];
    }
    let h = p / 100.0 * n as f64;
    let idx = h.floor() as usize;
    if (h - h.floor()).abs() < 1e-12 && idx >= 1 && idx < n {
        0.5 * (sorted[idx - 1] + sorted[idx])
    } else if idx >= n {
        sorted[n - 1]
    } else {
        sorted[idx]
    }
}

fn diag_midranks(vals: &[f64]) -> Vec<f64> {
    let n = vals.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| vals[a].partial_cmp(&vals[b]).unwrap_or(std::cmp::Ordering::Equal));
    let mut ranks = vec![0.0; n];
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && (vals[order[j]] - vals[order[i]]).abs() == 0.0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for k in i..j {
            ranks[order[k]] = avg_rank;
        }
        i = j;
    }
    ranks
}

fn diag_median_sorted(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 {
        sorted[n / 2]
    } else {
        0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
    }
}

fn diag_fmt_val_label(ds: &Dataset, var_name: &str, v: f64, nolabel: bool) -> String {
    let code_str = if (v - v.round()).abs() < 1e-12 {
        format!("{}", v.round() as i64)
    } else {
        coef_table::fmt_g(v, 9)
    };
    if !nolabel && (v - v.round()).abs() < 1e-12 {
        if let Some(lbl) = coef_table::lookup_value_label(Some(ds), var_name, &code_str) {
            return lbl;
        }
    }
    code_str
}

fn diag_fmt_no_lead_zero(x: f64, decimals: usize) -> String {
    let s = format!("{x:.decimals$}");
    if let Some(rest) = s.strip_prefix("0.") {
        format!(".{rest}")
    } else if let Some(rest) = s.strip_prefix("-0.") {
        format!("-.{rest}")
    } else {
        s
    }
}

/// 16-point Gauss-Legendre quadrature on [-1, 1] for bivariate normal CDF.
const GL16_X: [f64; 8] = [
    0.09501250983763744,
    0.2816035507792589,
    0.45801677765722737,
    0.6178762444026438,
    0.755404408355003,
    0.8656312023878318,
    0.9445750230732326,
    0.9894009349916499,
];
const GL16_W: [f64; 8] = [
    0.1894506104550685,
    0.18260341504492358,
    0.16915651939500254,
    0.14959598881657673,
    0.12462897125553388,
    0.09515851168249279,
    0.062253523938647894,
    0.027152459411754096,
];

/// Accurate bivariate normal CDF P(X <= h, Y <= k) with correlation `rho`.
fn diag_bvn_cdf(h: f64, k: f64, rho: f64) -> f64 {
    if rho.abs() < 1e-14 {
        return normal_cdf(h) * normal_cdf(k);
    }
    if rho >= 1.0 - 1e-14 {
        return normal_cdf(h.min(k));
    }
    if rho <= -1.0 + 1e-14 {
        return (normal_cdf(h) + normal_cdf(k) - 1.0).max(0.0);
    }
    // Split integral [0, rho] into 4 subintervals when |rho| is large for high accuracy near ±1.
    let n_sub = if rho.abs() > 0.9 {
        16usize
    } else if rho.abs() > 0.7 {
        6
    } else {
        2
    };
    let inv_2pi = 1.0 / (2.0 * std::f64::consts::PI);
    let mut sum = 0.0;
    for s in 0..n_sub {
        let a = rho * (s as f64) / (n_sub as f64);
        let b = rho * ((s + 1) as f64) / (n_sub as f64);
        let mid = 0.5 * (a + b);
        let half = 0.5 * (b - a);
        let mut sub_sum = 0.0;
        for i in 0..8 {
            for &sgn in &[-1.0_f64, 1.0_f64] {
                let r = mid + sgn * half * GL16_X[i];
                let omr2 = (1.0 - r * r).max(1e-15);
                let val = (-(h * h - 2.0 * r * h * k + k * k) / (2.0 * omr2)).exp()
                    * (inv_2pi / omr2.sqrt());
                sub_sum += GL16_W[i] * val;
            }
        }
        sum += half * sub_sum;
    }
    (normal_cdf(h) * normal_cdf(k) + sum).clamp(0.0, 1.0)
}

/// Compute ROC AUC and DeLong placement vectors `V10` (for positives) and `V01` (for negatives).
fn diag_roc_delong(pos: &[f64], neg: &[f64]) -> (f64, Vec<f64>, Vec<f64>) {
    let na = pos.len();
    let nn = neg.len();
    if na == 0 || nn == 0 {
        return (f64::NAN, Vec::new(), Vec::new());
    }
    let mut v10 = vec![0.0; na];
    let mut v01 = vec![0.0; nn];
    let mut total = 0.0;
    for (i, &x) in pos.iter().enumerate() {
        let mut si = 0.0;
        for (j, &y) in neg.iter().enumerate() {
            let psi = if x > y {
                1.0
            } else if x == y {
                0.5
            } else {
                0.0
            };
            si += psi;
            v01[j] += psi;
        }
        v10[i] = si / nn as f64;
        total += si;
    }
    for v in &mut v01 {
        *v /= na as f64;
    }
    let auc = total / (na as f64 * nn as f64);
    (auc, v10, v01)
}

fn diag_delong_se(auc: f64, v10: &[f64], v01: &[f64]) -> f64 {
    let na = v10.len();
    let nn = v01.len();
    if na < 2 || nn < 2 {
        return 0.0;
    }
    let s10 = v10.iter().map(|&v| (v - auc).powi(2)).sum::<f64>() / (na - 1) as f64;
    let s01 = v01.iter().map(|&v| (v - auc).powi(2)).sum::<f64>() / (nn - 1) as f64;
    (s10 / na as f64 + s01 / nn as f64).max(0.0).sqrt()
}

fn diag_roc_curve_points(pos: &[f64], neg: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let na = pos.len() as f64;
    let nn = neg.len() as f64;
    let mut cuts_set = BTreeSet::<u64>::new();
    for &v in pos.iter().chain(neg.iter()) {
        cuts_set.insert(v.to_bits());
    }
    let mut cuts: Vec<f64> = cuts_set.into_iter().map(f64::from_bits).collect();
    cuts.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
    let mut fpr = vec![0.0];
    let mut tpr = vec![0.0];
    for c in cuts {
        let tp = pos.iter().filter(|&&x| x >= c).count() as f64;
        let fp = neg.iter().filter(|&&y| y >= c).count() as f64;
        fpr.push(fp / nn);
        tpr.push(tp / na);
    }
    if *fpr.last().unwrap_or(&0.0) < 1.0 || *tpr.last().unwrap_or(&0.0) < 1.0 {
        fpr.push(1.0);
        tpr.push(1.0);
    }
    (fpr, tpr)
}

/// Evaluate Cox-de Boor B-spline basis functions of degree `p` at `x` for knot vector `t`.
fn diag_bspline_eval(x: f64, t: &[f64], p: usize, n_basis: usize) -> Vec<f64> {
    let m = t.len();
    let mut b = vec![0.0; m - 1];
    // Degree 0
    for i in 0..m - 1 {
        if (t[i] <= x && x < t[i + 1]) || (i == n_basis - 1 && x == t[i + 1]) {
            b[i] = 1.0;
        }
    }
    // Special case: x strictly equals rightmost boundary knot
    if (x - t[m - 1]).abs() == 0.0 && n_basis > 0 {
        b.fill(0.0);
        let mut idx = n_basis - 1;
        while idx > 0 && (t[idx] - t[idx + 1]).abs() == 0.0 {
            idx -= 1;
        }
        b[idx] = 1.0;
    }
    for d in 1..=p {
        let mut next = vec![0.0; m - 1 - d];
        for i in 0..next.len() {
            let d1 = t[i + d] - t[i];
            let d2 = t[i + d + 1] - t[i + 1];
            let left = if d1.abs() > 0.0 {
                (x - t[i]) / d1 * b[i]
            } else {
                0.0
            };
            let right = if d2.abs() > 0.0 {
                (t[i + d + 1] - x) / d2 * b[i + 1]
            } else {
                0.0
            };
            next[i] = left + right;
        }
        b = next;
    }
    b.truncate(n_basis);
    b
}

/// Restricted cubic spline (Harrell) basis term `j` (1-indexed for j >= 1).
fn diag_rcs_terms(x: f64, knots: &[f64]) -> Vec<f64> {
    let k = knots.len();
    if k < 3 {
        return vec![x];
    }
    let kn = knots[k - 1];
    let kn1 = knots[k - 2];
    let denom = (kn - kn1).max(1e-300);
    let scale = (kn - knots[0]).powi(2);
    let tp = |u: f64, t: f64| -> f64 {
        let d = u - t;
        if d > 0.0 {
            d * d * d
        } else {
            0.0
        }
    };
    let mut out = Vec::with_capacity(k - 1);
    out.push(x);
    for &tj in knots.iter().take(k - 2) {
        let val = tp(x, tj)
            - tp(x, kn1) * (kn - tj) / denom
            + tp(x, kn) * (kn1 - tj) / denom;
        out.push(val / scale);
    }
    out
}

/// Predict probability for a binary fitted regression model.
fn diag_predict_proba(reg: &FittedRegression, ds: &Dataset, row: usize) -> Option<f64> {
    let xb = reg.predict_xb(ds, row)?;
    let p = match reg.kind {
        ModelKind::Logit => {
            if xb >= 0.0 {
                let e = (-xb).exp();
                1.0 / (1.0 + e)
            } else {
                let e = xb.exp();
                e / (1.0 + e)
            }
        }
        ModelKind::Probit => normal_cdf(xb),
        ModelKind::Cloglog => 1.0 - (-xb.exp()).exp(),
        _ => return None,
    };
    Some(p.clamp(0.0, 1.0))
}

fn diag_default_roc_graph_svg(
    pos: &[f64],
    neg: &[f64],
    title: &str,
    xtitle: &str,
    ytitle: &str,
    norefline: bool,
) -> Result<String, String> {
    diag_default_roc_graph_svg_ex(pos, neg, title, None, xtitle, ytitle, norefline)
}

fn diag_default_roc_graph_svg_ex(
    pos: &[f64],
    neg: &[f64],
    title: &str,
    note: Option<&str>,
    xtitle: &str,
    ytitle: &str,
    norefline: bool,
) -> Result<String, String> {
    let (fpr, tpr) = diag_roc_curve_points(pos, neg);
    let mut series = vec![crate::graphics::Series {
        label: "ROC curve".to_string(),
        kind: crate::graphics::PlotKind::Connected,
        xs: fpr,
        ys: tpr,
    }];
    if !norefline {
        series.push(crate::graphics::Series {
            label: "Reference".to_string(),
            kind: crate::graphics::PlotKind::Line,
            xs: vec![0.0, 1.0],
            ys: vec![0.0, 1.0],
        });
    }
    let gopts = crate::graphics::GraphOptions {
        title: Some(title.to_string()),
        note: note.map(|s| s.to_string()),
        xtitle: Some(xtitle.to_string()),
        ytitle: Some(ytitle.to_string()),
        ..Default::default()
    };
    crate::graphics::render_twoway_svg(&series, xtitle, &gopts)
}

fn diag_parse_saving(opts_str: &str) -> Option<(String, bool)> {
    for opt in split_option_tokens(opts_str) {
        if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
            let (fname, sopts) = split_comma(&inner);
            let replace = sopts.to_ascii_lowercase().contains("replace");
            return Some((strip_quotes(fname.trim()).to_string(), replace));
        }
    }
    None
}

/// Matrix generalized inverse via symmetric eigendecomposition (for Stuart-Maxwell).
fn diag_sym_pinv(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    let (evals, evecs) = jacobi_eigen_symmetric(a);
    let max_ev = evals.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
    let tol = 1e-12 * max_ev.max(1.0);
    let mut out = vec![vec![0.0; n]; n];
    for (k, &lam) in evals.iter().enumerate() {
        if lam.abs() <= tol {
            continue;
        }
        let inv_lam = 1.0 / lam;
        for i in 0..n {
            for j in 0..n {
                out[i][j] += evecs[i][k] * inv_lam * evecs[j][k];
            }
        }
    }
    out
}

/// Approximate matrix rank via symmetric eigenvalues.
fn diag_sym_rank(a: &[Vec<f64>]) -> usize {
    let (evals, _) = jacobi_eigen_symmetric(a);
    let max_ev = evals.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
    let tol = 1e-12 * max_ev.max(1.0);
    evals.iter().filter(|&&v| v.abs() > tol).count()
}

/// Order statistic `x_(d)` where `d` is 1-based and may be a half-integer.
fn diag_order_stat(sorted: &[f64], d: f64) -> f64 {
    let i = d.floor() as usize;
    if (d - d.floor()).abs() < 1e-9 {
        sorted[i.saturating_sub(1).min(sorted.len() - 1)]
    } else {
        let lo = sorted[i.saturating_sub(1).min(sorted.len() - 1)];
        let hi = sorted[i.min(sorted.len() - 1)];
        0.5 * (lo + hi)
    }
}

fn diag_fmt_num(x: f64, fmt: &str, custom_fmt: bool) -> String {
    if custom_fmt {
        format_cell_with_stata_fmt(&Cell::Number(x), fmt)
    } else {
        coef_table::fmt_g(x, 9)
    }
}

fn diag_fmt_depth(d: f64) -> String {
    if (d - d.floor()).abs() < 1e-9 {
        format!("{}", d as usize)
    } else {
        format!("{d:.1}")
    }
}

fn diag_is_fixed_fmt(fmt: &str) -> bool {
    let f = fmt.trim();
    f.ends_with('f') || f.ends_with('F') || f.ends_with('e') || f.ends_with('E')
}

impl Interpreter {
    // =======================================================================
    // 1. lv — Letter-value displays
    // =======================================================================
    pub(super) fn exec_lv(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut generate = false;
        let mut tail_opt: Option<usize> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "generate" || low == "gen" {
                generate = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["tail"]) {
                let t: usize = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid tail({inner})")))?;
                tail_opt = Some(t);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;

        let var_data: Vec<(String, String, String, Vec<f64>)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cols: Vec<usize> = if varlist_str.trim().is_empty() {
                ds.variables
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| !matches!(v.storage_type, VariableType::FixedString(_) | VariableType::LongString))
                    .map(|(i, _)| i)
                    .collect()
            } else {
                expand_varlist_columns(ds, &varlist_str)?
            };
            let mut out = Vec::with_capacity(cols.len());
            for c in cols {
                let mut vals: Vec<f64> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .filter_map(|(_, row)| row[c].as_number())
                    .collect();
                vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                out.push((
                    ds.variables[c].name.clone(),
                    ds.variables[c].label.clone(),
                    ds.variables[c].format.clone(),
                    vals,
                ));
            }
            out
        };

        const LETTERS: [(char, usize); 10] = [
            ('M', 2),
            ('F', 4),
            ('E', 8),
            ('D', 16),
            ('C', 32),
            ('B', 64),
            ('A', 128),
            ('Z', 256),
            ('Y', 512),
            ('X', 1024),
        ];

        let mut last_gen: Option<Vec<(f64, f64, f64, f64)>> = None;
        self.r_results.clear();

        for (vname, vlabel, vfmt, sorted) in &var_data {
            let n = sorted.len();
            if n == 0 {
                continue;
            }
            let nf = n as f64;
            let use_custom_fmt = diag_is_fixed_fmt(vfmt);
            let min_val = sorted[0];
            let max_val = sorted[n - 1];
            let mut d = (n + 1) as f64 / 2.0;
            let median = diag_order_stat(sorted, d);

            let mut rows: Vec<CentileRow> = Vec::new();
            let mut gen_rows: Vec<(f64, f64, f64, f64)> = vec![(f64::NAN, f64::NAN, f64::NAN, f64::NAN); 11];
            gen_rows[0] = (median, f64::NAN, f64::NAN, f64::NAN);

            self.r_results.insert("N".to_string(), Cell::Number(nf));
            self.r_results.insert("min".to_string(), Cell::Number(min_val));
            self.r_results.insert("max".to_string(), Cell::Number(max_val));
            self.r_results.insert("median".to_string(), Cell::Number(median));

            let max_tail = tail_opt.unwrap_or(1024);
            let mut fl = min_val;
            let mut fu = max_val;

            for (idx, &(letter, tail_area)) in LETTERS.iter().enumerate().skip(1) {
                if tail_area > max_tail {
                    break;
                }
                d = (d.floor() + 1.0) / 2.0;
                if d <= 1.0 && tail_opt.is_none() {
                    break;
                }
                let lo = diag_order_stat(sorted, d);
                let hi = diag_order_stat(sorted, nf + 1.0 - d);
                let mid = 0.5 * (lo + hi);
                let spread = hi - lo;
                let p = if d > 1.0 {
                    (d - 1.0 / 3.0) / (nf + 1.0 / 3.0)
                } else {
                    0.695 / (nf + 0.390)
                };
                let z = normal_inv_cdf(p);
                let psigma = spread / (-2.0 * z);
                rows.push((Some(letter), d, lo, mid, hi, spread, psigma, z * z));
                if idx < 10 {
                    gen_rows[idx] = (mid, spread, psigma, z * z);
                }
                self.r_results
                    .insert(format!("l_{letter}"), Cell::Number(lo));
                self.r_results
                    .insert(format!("u_{letter}"), Cell::Number(hi));
                if letter == 'F' {
                    fl = lo;
                    fu = hi;
                }
            }

            // Depth 1 (min/max)
            let mid_1 = 0.5 * (min_val + max_val);
            let spread_1 = max_val - min_val;
            let z1 = normal_inv_cdf(0.695 / (nf + 0.390));
            let psigma_1 = spread_1 / (-2.0 * z1);
            rows.push((None, 1.0, min_val, mid_1, max_val, spread_1, psigma_1, z1 * z1));
            gen_rows[10] = (mid_1, spread_1, psigma_1, z1 * z1);

            let iqr = fu - fl;
            let inner_lo = fl - 1.5 * iqr;
            let inner_hi = fu + 1.5 * iqr;
            let outer_lo = fl - 3.0 * iqr;
            let outer_hi = fu + 3.0 * iqr;
            let n_in_lo = sorted.iter().filter(|&&x| x < inner_lo).count();
            let n_in_hi = sorted.iter().filter(|&&x| x > inner_hi).count();
            let n_out_lo = sorted.iter().filter(|&&x| x < outer_lo).count();
            let n_out_hi = sorted.iter().filter(|&&x| x > outer_hi).count();

            if !quiet {
                let header_title = if vlabel.is_empty() {
                    vname.clone()
                } else {
                    vlabel.clone()
                };
                println!("#  {n:>6}                {header_title}");
                println!();
                let m_depth = diag_fmt_depth((n + 1) as f64 / 2.0);
                let m_str = diag_fmt_num(median, vfmt, use_custom_fmt);
                println!(
                    "M  {m_depth:>6}                {m_str:>10}                {:>10}  {:>11}",
                    "spread", "pseudosigma"
                );
                for &(let_opt, depth, lo, mid, hi, spread, psigma, _z2) in &rows {
                    let lc = let_opt.map(|c| c.to_string()).unwrap_or_default();
                    let ds_str = diag_fmt_depth(depth);
                    let lo_s = diag_fmt_num(lo, vfmt, use_custom_fmt);
                    let mid_s = diag_fmt_num(mid, vfmt, use_custom_fmt);
                    let hi_s = diag_fmt_num(hi, vfmt, use_custom_fmt);
                    let sp_s = diag_fmt_num(spread, vfmt, use_custom_fmt);
                    let ps_s = diag_fmt_num(psigma, vfmt, use_custom_fmt);
                    println!("{lc:<1}  {ds_str:>6}  {lo_s:>10}  {mid_s:>10}  {hi_s:>10}  {sp_s:>10}  {ps_s:>11}");
                }
                println!();
                println!(
                    "{:>48}  {:>9}  {:>9}",
                    "", "# below", "# above"
                );
                let ilo_s = diag_fmt_num(inner_lo, vfmt, use_custom_fmt);
                let ihi_s = diag_fmt_num(inner_hi, vfmt, use_custom_fmt);
                let olo_s = diag_fmt_num(outer_lo, vfmt, use_custom_fmt);
                let ohi_s = diag_fmt_num(outer_hi, vfmt, use_custom_fmt);
                println!(
                    "{:<12}  {ilo_s:>10}              {ihi_s:>10}  {n_in_lo:>9}  {n_in_hi:>9}",
                    "inner fence"
                );
                println!(
                    "{:<12}  {olo_s:>10}              {ohi_s:>10}  {n_out_lo:>9}  {n_out_hi:>9}",
                    "outer fence"
                );
            }
            last_gen = Some(gen_rows);
        }

        if generate {
            if let Some(gen_rows) = last_gen {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let nrows = ds.row_count();
                let mut mids = vec![Cell::Missing; nrows];
                let mut spreads = vec![Cell::Missing; nrows];
                let mut psigmas = vec![Cell::Missing; nrows];
                let mut z2s = vec![Cell::Missing; nrows];
                for i in 0..nrows.min(11) {
                    let (m, s, p, z2) = gen_rows[i];
                    if m.is_finite() {
                        mids[i] = Cell::Number(m);
                    }
                    if s.is_finite() {
                        spreads[i] = Cell::Number(s);
                    }
                    if p.is_finite() {
                        psigmas[i] = Cell::Number(p);
                    }
                    if z2.is_finite() {
                        z2s[i] = Cell::Number(z2);
                    }
                }
                diag_set_or_add_var(ds, "_mid", VariableType::Float, mids, None, None, true)?;
                diag_set_or_add_var(ds, "_spread", VariableType::Float, spreads, None, None, true)?;
                diag_set_or_add_var(ds, "_psigma", VariableType::Float, psigmas, None, None, true)?;
                diag_set_or_add_var(ds, "_z2", VariableType::Float, z2s, None, None, true)?;
            }
        }
        Ok(())
    }

    // =======================================================================
    // 2. stem — Stem-and-leaf displays
    // =======================================================================
    pub(super) fn exec_stem(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut prune = false;
        let mut round_val: Option<f64> = None;
        let mut trunc_val: Option<f64> = None;
        let mut digits_opt: Option<usize> = None;
        let mut lines_opt: Option<usize> = None;
        let mut width_opt: Option<usize> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "prune" {
                prune = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["round"]) {
                let v: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid round({inner})")))?;
                round_val = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["truncate", "trunc"]) {
                let v: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid truncate({inner})")))?;
                trunc_val = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["digits"]) {
                let d: usize = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid digits({inner})")))?;
                digits_opt = Some(d);
            } else if let Some(inner) = parse_paren_option(&opt, &["lines"]) {
                let l: usize = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid lines({inner})")))?;
                lines_opt = Some(l);
            } else if let Some(inner) = parse_paren_option(&opt, &["width"]) {
                let w: usize = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid width({inner})")))?;
                width_opt = Some(w);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if lines_opt.is_some() && width_opt.is_some() {
            return Err(rc_err(198, "may not specify both lines() and width()"));
        }

        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (vname, vlabel, raw_vals): (String, String, Vec<f64>) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() != 1 {
                return Err(rc_err(198, "stem requires exactly one variable"));
            }
            let c = cols[0];
            let mask = self.selected_mask(ds, &qualifiers)?;
            let vals: Vec<f64> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|&(r, _)| mask[r])
                .filter_map(|(_, row)| row[c].as_number())
                .collect();
            (ds.variables[c].name.clone(), ds.variables[c].label.clone(), vals)
        };
        if raw_vals.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let digits = digits_opt.unwrap_or(1).max(1);
        let span = 10_i64.pow(digits as u32) as usize;
        let unit = round_val.or(trunc_val).unwrap_or(1.0);
        let scaled: Vec<i64> = raw_vals
            .iter()
            .map(|&v| {
                let u = v / unit;
                if trunc_val.is_some() {
                    u.trunc() as i64
                } else {
                    u.round() as i64
                }
            })
            .collect();

        let (lines, width) = if let Some(l) = lines_opt {
            if l == 0 || !span.is_multiple_of(l) {
                return Err(rc_err(198, format!("lines({l}) must divide {span}")));
            }
            (l, span / l)
        } else if let Some(w) = width_opt {
            if w == 0 || !span.is_multiple_of(w) {
                return Err(rc_err(198, format!("width({w}) must divide {span}")));
            }
            (span / w, w)
        } else if digits == 1 {
            let min_v = *scaled.iter().min().unwrap();
            let max_v = *scaled.iter().max().unwrap();
            let range = (max_v - min_v).max(1) as f64;
            let n_stems_1 = range / 10.0;
            if n_stems_1 <= 4.0 {
                (5, 2)
            } else if n_stems_1 <= 8.0 {
                (2, 5)
            } else {
                (1, 10)
            }
        } else {
            (1, span)
        };

        let stem_suffix = |sub: usize| -> String {
            if digits > 1 {
                "*".repeat(digits)
            } else {
                match lines {
                    1 => "*".to_string(),
                    2 => if sub == 0 { "*" } else { "." }.to_string(),
                    5 => ["*", "t", "f", "s", "."][sub].to_string(),
                    10 => format!("{sub}"),
                    _ => "*".to_string(),
                }
            }
        };

        let mut bins: HashMap<(i64, usize), Vec<i64>> = HashMap::new();
        let mut min_idx = i64::MAX;
        let mut max_idx = i64::MIN;
        let span_i = span as i64;
        let width_i = width as i64;
        for &v in &scaled {
            let stem_base = v.div_euclid(span_i);
            let leaf = v.rem_euclid(span_i);
            let sub = (leaf / width_i) as usize;
            let gidx = stem_base * lines as i64 + sub as i64;
            if gidx < min_idx {
                min_idx = gidx;
            }
            if gidx > max_idx {
                max_idx = gidx;
            }
            bins.entry((stem_base, sub)).or_default().push(leaf);
        }

        if !quiet {
            if vlabel.is_empty() {
                println!("Stem-and-leaf plot for {vname}");
            } else {
                println!("Stem-and-leaf plot for {vname} ({vlabel})");
            }
            if let Some(rv) = round_val {
                if (rv - 1.0).abs() > 1e-12 {
                    println!("{vname} rounded to nearest multiple of {}", coef_table::fmt_g(rv, 9));
                    println!("plot in units of {}", coef_table::fmt_g(rv, 9));
                }
            } else if let Some(tv) = trunc_val {
                if (tv - 1.0).abs() > 1e-12 {
                    println!("{vname} truncated to multiple of {}", coef_table::fmt_g(tv, 9));
                    println!("plot in units of {}", coef_table::fmt_g(tv, 9));
                }
            }
            println!();
            for gidx in min_idx..=max_idx {
                let stem_base = gidx.div_euclid(lines as i64);
                let sub = gidx.rem_euclid(lines as i64) as usize;
                let leaves_opt = bins.get_mut(&(stem_base, sub));
                if prune && leaves_opt.as_ref().is_none_or(|v| v.is_empty()) {
                    continue;
                }
                let s_lbl = format!("{stem_base}{}", stem_suffix(sub));
                let leaf_str = if let Some(leaves) = leaves_opt {
                    leaves.sort();
                    if digits == 1 {
                        leaves.iter().map(|l| format!("{l}")).collect::<String>()
                    } else {
                        let full = leaves
                            .iter()
                            .map(|l| format!("{l:0digits$}"))
                            .collect::<Vec<_>>()
                            .join(",");
                        if full.len() > 64 {
                            let mut truncated = String::new();
                            for (i, l) in leaves.iter().enumerate() {
                                let part = format!("{l:0digits$}");
                                if i > 0 && truncated.len() + 1 + part.len() > 60 {
                                    truncated.push_str(&format!(", ... ({})", leaves.len()));
                                    break;
                                }
                                if i > 0 {
                                    truncated.push(',');
                                }
                                truncated.push_str(&part);
                            }
                            truncated
                        } else {
                            full
                        }
                    }
                } else {
                    String::new()
                };
                if leaf_str.is_empty() {
                    println!("{s_lbl:>5}");
                } else {
                    println!("{s_lbl:>5}    {leaf_str}");
                }
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("width".to_string(), Cell::Number(width as f64));
        self.r_results
            .insert("digits".to_string(), Cell::Number(digits as f64));
        if let Some(rv) = round_val {
            self.r_results
                .insert("round".to_string(), Cell::String(coef_table::fmt_g(rv, 9)));
        }
        if let Some(tv) = trunc_val {
            self.r_results
                .insert("truncate".to_string(), Cell::String(coef_table::fmt_g(tv, 9)));
        }
        Ok(())
    }

    // =======================================================================
    // 3. ladder, gladder, qladder
    // =======================================================================
    pub(super) fn exec_ladder(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noadjust = false;
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noadjust") {
                noadjust = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (vname, vals): (String, Vec<f64>) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() != 1 {
                return Err(rc_err(198, "ladder requires exactly one variable"));
            }
            let c = cols[0];
            let mask = self.selected_mask(ds, &qualifiers)?;
            let v: Vec<f64> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|&(r, _)| mask[r])
                .filter_map(|(_, row)| row[c].as_number())
                .collect();
            (ds.variables[c].name.clone(), v)
        };
        if vals.len() < 8 {
            return Err(rc_err(2000, "too few observations for ladder"));
        }

        type TransFn = fn(f64) -> Option<f64>;
        let specs: [(&str, String, &str, &str, TransFn); 9] = [
            ("Cubic", format!("{vname}^3"), "cubic", "P_cubic", |x| Some(x * x * x)),
            ("Square", format!("{vname}^2"), "square", "P_square", |x| Some(x * x)),
            ("Identity", vname.clone(), "ident", "P_ident", Some),
            (
                "Square root",
                format!("sqrt({vname})"),
                "sqrt",
                "P_sqrt",
                |x| if x >= 0.0 { Some(x.sqrt()) } else { None },
            ),
            (
                "Log",
                format!("log({vname})"),
                "log",
                "P_log",
                |x| if x > 0.0 { Some(x.ln()) } else { None },
            ),
            (
                "1/(Square root)",
                format!("1/sqrt({vname})"),
                "invs",
                "P_invs",
                |x| if x > 0.0 { Some(1.0 / x.sqrt()) } else { None },
            ),
            (
                "Inverse",
                format!("1/{vname}"),
                "inv",
                "P_inv",
                |x| if x != 0.0 { Some(1.0 / x) } else { None },
            ),
            (
                "1/Square",
                format!("1/({vname}^2)"),
                "invsq",
                "P_invsq",
                |x| if x != 0.0 { Some(1.0 / (x * x)) } else { None },
            ),
            (
                "1/Cubic",
                format!("1/({vname}^3)"),
                "invcub",
                "P_invcub",
                |x| if x != 0.0 { Some(1.0 / (x * x * x)) } else { None },
            ),
        ];

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(vals.len() as f64));
        let mut best_p = -1.0_f64;
        let mut best_fn: Option<TransFn> = None;

        if !quiet {
            println!("Transformation         Formula               chi2(2)       Prob > chi2");
            println!("{}", "-".repeat(70));
        }
        for (label, formula, r_chi, r_p, tf) in &specs {
            let tvals: Vec<f64> = vals.iter().filter_map(|&x| tf(x)).collect();
            if tvals.len() < 8 || tvals.len() != vals.len() {
                if !quiet {
                    println!("{label:<22} {formula:<20}        .            .");
                }
                continue;
            }
            if let Some((_ps, _pk, chi2, p)) = diag_sktest_chi2(&tvals, noadjust) {
                if !quiet {
                    println!("{label:<22} {formula:<20}  {chi2:>6.2}          {p:>5.3}");
                }
                self.r_results.insert((*r_chi).to_string(), Cell::Number(chi2));
                self.r_results.insert((*r_p).to_string(), Cell::Number(p));
                if p > best_p {
                    best_p = p;
                    best_fn = Some(*tf);
                }
            }
        }
        if let (Some(gname), Some(tf)) = (gen_var, best_fn) {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(&vname)?;
            let new_vals: Vec<Cell> = ds
                .rows
                .iter()
                .map(|row| match row[col].as_number().and_then(tf) {
                    Some(v) if v.is_finite() => Cell::Number(v),
                    _ => Cell::Missing,
                })
                .collect();
            diag_set_or_add_var(ds, &gname, VariableType::Float, new_vals, None, None, false)?;
        }
        Ok(())
    }

    pub(super) fn exec_gladder(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (gopts, saving) = self.parse_graph_options(opts);
        let mut show_normal = true;
        let mut l1title_override: Option<String> = None;
        let mut caption_override: Option<String> = None;
        let mut hide_xlabels = false;
        let mut hide_ylabels = false;
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if low == "nonormal" || low == "nonorm" {
                show_normal = false;
            } else if low == "normal" || low == "norm" {
                show_normal = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["l1title", "l1"]) {
                l1title_override = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["caption", "cap"]) {
                caption_override = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["xlabel", "xlab", "xla"]) {
                if inner.trim().eq_ignore_ascii_case("none") {
                    hide_xlabels = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["ylabel", "ylab", "yla"]) {
                if inner.trim().eq_ignore_ascii_case("none") {
                    hide_ylabels = true;
                }
            }
        }
        let svg = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.is_empty() {
                return Err(rc_err(102, "varlist required"));
            }
            if cols.len() > 1 {
                return Err(rc_err(103, "too many variables specified"));
            }
            let col = cols[0];
            if is_string_type(ds.variables[col].storage_type) {
                return Err(rc_err(109, "type mismatch"));
            }
            let vals: Vec<f64> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|&(r, _)| mask[r])
                .filter_map(|(_, row)| row[col].as_number())
                .filter(|v| v.is_finite())
                .collect();
            if vals.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let var_meta = &ds.variables[col];
            let default_xtitle = if var_meta.label.trim().is_empty() {
                var_meta.name.clone()
            } else {
                var_meta.label.clone()
            };
            let default_ytitle = match gopts.hist_mode {
                crate::graphics::HistMode::Density => "Density",
                crate::graphics::HistMode::Frequency => "Frequency",
                crate::graphics::HistMode::Fraction => "Fraction",
                crate::graphics::HistMode::Percent => "Percent",
            };
            let gladder_opts = crate::graphics::GladderOptions {
                title: gopts.title.clone(),
                xtitle: gopts.xtitle.clone().unwrap_or(default_xtitle),
                ytitle: l1title_override
                    .or(gopts.ytitle.clone())
                    .unwrap_or_else(|| default_ytitle.to_string()),
                caption: caption_override
                    .unwrap_or_else(|| "Histograms by transformation".to_string()),
                hist_mode: gopts.hist_mode,
                bins: gopts.bins,
                show_normal,
                hide_xlabels,
                hide_ylabels,
            };
            crate::graphics::render_gladder_svg(&vals, &gladder_opts)?
        };
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(gladder histogram matrix rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_qladder(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (_gopts, saving) = self.parse_graph_options(opts);
        let svg = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            let col = *cols.first().ok_or("qladder requires a variable")?;
            let mut vals: Vec<f64> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|&(r, _)| mask[r])
                .filter_map(|(_, row)| row[col].as_number())
                .collect();
            vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let n = vals.len() as f64;
            let qx: Vec<f64> = (1..=vals.len())
                .map(|i| normal_inv_cdf((i as f64 - 0.5) / n))
                .collect();
            let series = vec![crate::graphics::Series {
                label: ds.variables[col].name.clone(),
                kind: crate::graphics::PlotKind::Scatter,
                xs: qx,
                ys: vals,
            }];
            let gopts = crate::graphics::GraphOptions {
                title: Some(format!("Quantile-normal plot for {}", ds.variables[col].name)),
                xtitle: Some("Inverse normal".to_string()),
                ytitle: Some(ds.variables[col].name.clone()),
                ..Default::default()
            };
            crate::graphics::render_twoway_svg(&series, "Inverse normal", &gopts)?
        };
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(qladder quantile plot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_pnorm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (mut gopts, saving) = self.parse_graph_options(opts);
        for opt in split_option_tokens(opts) {
            if opt.eq_ignore_ascii_case("grid") {
                for gv in [0.05_f64, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95] {
                    if !gopts.xlines.contains(&gv) {
                        gopts.xlines.push(gv);
                    }
                    if !gopts.ylines.contains(&gv) {
                        gopts.ylines.push(gv);
                    }
                }
            }
        }
        let svg = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.is_empty() {
                return Err(rc_err(102, "varlist required"));
            }
            if cols.len() > 1 {
                return Err(rc_err(103, "too many variables specified"));
            }
            let col = cols[0];
            if is_string_type(ds.variables[col].storage_type) {
                return Err(rc_err(109, "type mismatch"));
            }
            let vname = ds.variables[col].name.clone();
            let mut vals: Vec<f64> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|&(r, _)| mask[r])
                .filter_map(|(_, row)| row[col].as_number())
                .filter(|v| v.is_finite())
                .collect();
            if vals.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let n = vals.len();
            if n < 2 {
                return Err(rc_err(2001, "insufficient observations"));
            }
            vals.sort_by(|a, b| a.total_cmp(b));
            let nf = n as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let ss: f64 = vals
                .iter()
                .map(|&x| {
                    let d = x - mean;
                    d * d
                })
                .sum();
            let sd = (ss / (nf - 1.0)).sqrt();
            if sd == 0.0 || !sd.is_finite() {
                return Err(rc_err(2000, "no observations: variable is constant"));
            }
            let mut xs = Vec::with_capacity(n);
            let mut ys = Vec::with_capacity(n);
            for (i, &x) in vals.iter().enumerate() {
                let z = (x - mean) / sd;
                xs.push(normal_cdf(z).clamp(0.0, 1.0));
                ys.push((i + 1) as f64 / (nf + 1.0));
            }
            let default_xtitle = format!("Normal F[({vname} - m)/s]");
            if gopts.xtitle.is_none() {
                gopts.xtitle = Some(default_xtitle.clone());
            }
            if gopts.ytitle.is_none() {
                gopts.ytitle = Some("Empirical P[i] = i/(N+1)".to_string());
            }
            let x_label = gopts.xtitle.clone().unwrap_or(default_xtitle);
            let series = vec![
                crate::graphics::Series {
                    label: "Reference".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: vec![0.0, 1.0],
                    ys: vec![0.0, 1.0],
                },
                crate::graphics::Series {
                    label: vname,
                    kind: crate::graphics::PlotKind::Scatter,
                    xs,
                    ys,
                },
            ];
            gopts.series_styles = vec![
                crate::graphics::SeriesStyle {
                    color: Some("#90353b".to_string()),
                    fill_opacity: None,
                    dasharray: None,
                    stroke_width: Some(1.5),
                    ..Default::default()
                },
                crate::graphics::SeriesStyle {
                    color: Some("#1a476f".to_string()),
                    fill_opacity: None,
                    dasharray: None,
                    stroke_width: Some(1.0),
                    ..Default::default()
                },
            ];
            crate::graphics::render_twoway_svg(&series, &x_label, &gopts)?
        };
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(pnorm plot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    pub(super) fn exec_qnorm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (mut gopts, saving) = self.parse_graph_options(opts);
        let svg = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.is_empty() {
                return Err(rc_err(102, "varlist required"));
            }
            if cols.len() > 1 {
                return Err(rc_err(103, "too many variables specified"));
            }
            let col = cols[0];
            if is_string_type(ds.variables[col].storage_type) {
                return Err(rc_err(109, "type mismatch"));
            }
            let vname = ds.variables[col].name.clone();
            let mut vals: Vec<f64> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|(r, _)| mask[*r])
                .filter_map(|(_, row)| row[col].as_number())
                .filter(|v| v.is_finite())
                .collect();
            if vals.len() < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }
            vals.sort_by(|a, b| a.total_cmp(b));
            let n = vals.len();
            let nf = n as f64;
            let mean: f64 = vals.iter().sum::<f64>() / nf;
            let ss: f64 = vals.iter().map(|x| (x - mean) * (x - mean)).sum();
            let sd = (ss / (nf - 1.0)).sqrt();
            if sd == 0.0 || !sd.is_finite() {
                return Err(rc_err(2000, "no observations: variable is constant"));
            }
            let mut xs = Vec::with_capacity(n);
            let mut ys = Vec::with_capacity(n);
            for (i, &x) in vals.iter().enumerate() {
                let p = ((i + 1) as f64 / (nf + 1.0)).clamp(1e-9, 1.0 - 1e-9);
                xs.push(mean + sd * crate::regression::normal_inv_cdf(p));
                ys.push(x);
            }
            let min_v = vals[0].min(xs[0]);
            let max_v = vals[n - 1].max(xs[n - 1]);
            if gopts.xtitle.is_none() {
                gopts.xtitle = Some("Inverse Normal".to_string());
            }
            if gopts.ytitle.is_none() {
                gopts.ytitle = Some(vname.clone());
            }
            let x_label = gopts.xtitle.clone().unwrap_or_else(|| "Inverse Normal".to_string());
            let series = vec![
                crate::graphics::Series {
                    label: "Reference".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: vec![min_v, max_v],
                    ys: vec![min_v, max_v],
                },
                crate::graphics::Series {
                    label: vname,
                    kind: crate::graphics::PlotKind::Scatter,
                    xs,
                    ys,
                },
            ];
            crate::graphics::render_twoway_svg(&series, &x_label, &gopts)?
        };
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(qnorm plot rendered; use `graph export file.svg, replace` to save)");
        }
        Ok(())
    }

    // =======================================================================
    // 4. lnskew0 — Zero-skewness log transform
    // =======================================================================
    pub(super) fn exec_lnskew0(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut delta = 0.02_f64;
        let mut zero = 0.001_f64;
        let mut level_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["delta"]) {
                delta = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid delta({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["zero"]) {
                zero = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid zero({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(rc_err(198, "level() must be between 10 and 99.99"));
                }
                level_opt = Some(lv);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let (lhs, rhs_full) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "lnskew0 requires newvar = exp"))?;
        let newvar = lhs.trim().to_string();
        if newvar.is_empty() {
            return Err(rc_err(198, "lnskew0 requires a new variable name"));
        }
        let (exp_str, qualifiers) = split_qualifiers(rhs_full)?;
        let exp_str = exp_str.trim().to_string();

        let (row_vals, n_obs, min_x, max_x): (Vec<Option<f64>>, usize, f64, f64) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if ds.variable_index(&newvar).is_some() {
                return Err(rc_err(110, format!("variable {newvar} already defined")));
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut vals = Vec::with_capacity(ds.row_count());
            let mut cnt = 0usize;
            let mut mn = f64::INFINITY;
            let mut mx = f64::NEG_INFINITY;
            for (r, &sel) in mask.iter().take(ds.row_count()).enumerate() {
                if !sel {
                    vals.push(None);
                    continue;
                }
                let env = self.row_env(ds, r);
                match evaluate(&exp_str, &env)?.as_number() {
                    Some(v) if v.is_finite() => {
                        vals.push(Some(v));
                        cnt += 1;
                        if v < mn {
                            mn = v;
                        }
                        if v > mx {
                            mx = v;
                        }
                    }
                    _ => vals.push(None),
                }
            }
            (vals, cnt, mn, mx)
        };
        if n_obs < 3 {
            return Err(rc_err(2000, "insufficient observations"));
        }
        let xs: Vec<f64> = row_vals.iter().filter_map(|&v| v).collect();
        let orig_skew = diag_skewness_pop(&xs).unwrap_or(0.0);
        let sign = if orig_skew >= 0.0 { 1.0 } else { -1.0 };
        let sx: Vec<f64> = xs.iter().map(|&v| sign * v).collect();
        let s_min = sx.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        let _ = (min_x, max_x);

        let eval_skew = |k: f64| -> Option<f64> {
            let mut logs = Vec::with_capacity(sx.len());
            for &v in &sx {
                let d = v - k;
                if d <= 0.0 || !d.is_finite() {
                    return None;
                }
                logs.push(d.ln());
            }
            diag_skewness_pop(&logs)
        };

        // Solve eval_skew(k) = target using Newton in t = ln(s_min - k) with bisection fallback.
        let solve_for_target = |target: f64, k_init: f64, tol_f: f64| -> Option<f64> {
            let mut t = (s_min - k_init).max(1e-6).ln();
            for _ in 0..80 {
                let k = s_min - t.exp();
                let f = eval_skew(k)? - target;
                if f.abs() <= tol_f {
                    return Some(k);
                }
                let k2 = s_min - (t + delta).exp();
                let f2 = eval_skew(k2)? - target;
                let df = (f2 - f) / delta;
                if df.abs() < 1e-14 || !df.is_finite() {
                    break;
                }
                let step = (f / df).clamp(-3.0, 3.0);
                t -= step;
                t = t.clamp(-30.0, 30.0);
            }
            // Fallback bisection on t
            let mut lo = -25.0_f64;
            let mut hi = 25.0_f64;
            let f_lo = eval_skew(s_min - lo.exp())? - target;
            let f_hi = eval_skew(s_min - hi.exp())? - target;
            if f_lo * f_hi > 0.0 {
                return None;
            }
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                let fm = eval_skew(s_min - mid.exp())? - target;
                if fm.abs() <= tol_f.min(1e-9) {
                    return Some(s_min - mid.exp());
                }
                if fm * f_lo < 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            Some(s_min - (0.5 * (lo + hi)).exp())
        };

        let k_hat = solve_for_target(0.0, s_min - 1.0, zero.min(1e-5))
            .ok_or_else(|| "lnskew0 failed to converge".to_string())?;
        let final_skew = eval_skew(k_hat).unwrap_or(0.0);

        let ci_bounds: Option<(Option<f64>, Option<f64>, f64)> = if let Some(lv) = level_opt {
            if n_obs > 7 {
                let alpha = 1.0 - lv / 100.0;
                let zc = normal_inv_cdf(1.0 - alpha / 2.0);
                let g_hi = diag_dagostino_g1_for_z(n_obs as f64, zc);
                let g_lo = diag_dagostino_g1_for_z(n_obs as f64, -zc);
                let kl = solve_for_target(g_hi, k_hat, 1e-6);
                let ku = solve_for_target(g_lo, k_hat, 1e-6);
                Some((kl, ku, lv))
            } else {
                None
            }
        } else {
            None
        };

        let k_str = format!("{k_hat:.6}");
        let trans_hdr = if sign > 0.0 {
            format!("ln({exp_str}-k)")
        } else {
            format!("ln(-{exp_str}-k)")
        };
        let var_label = if sign > 0.0 {
            if k_hat >= 0.0 {
                format!("ln({exp_str}-{k_str})")
            } else {
                format!("ln({exp_str}+{:.6})", -k_hat)
            }
        } else {
            format!("ln(-{exp_str}-{k_str})")
        };

        let new_vals: Vec<Cell> = row_vals
            .into_iter()
            .map(|opt| match opt {
                Some(v) => {
                    let d = sign * v - k_hat;
                    if d > 0.0 {
                        Cell::Number(d.ln())
                    } else {
                        Cell::Missing
                    }
                }
                None => Cell::Missing,
            })
            .collect();
        {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            diag_set_or_add_var(
                ds,
                &newvar,
                VariableType::Float,
                new_vals,
                Some("%9.0g"),
                Some(&var_label),
                false,
            )?;
        }

        if !quiet {
            let lv_disp = level_opt.unwrap_or(self.level);
            println!(
                "        Transform               k      [{}% conf. interval]         Skewness",
                coef_table::fmt_level(lv_disp)
            );
            println!("{}", "-".repeat(78));
            let skew_str = if final_skew.abs() < 1e-3 && final_skew != 0.0 {
                format!("{final_skew:.2e}")
            } else {
                coef_table::fmt_g(final_skew, 9)
            };
            match &ci_bounds {
                Some((kl_opt, ku_opt, _)) => {
                    let kl_s = kl_opt
                        .map(|v| coef_table::fmt_g(v, 9))
                        .unwrap_or_else(|| ".".to_string());
                    let ku_s = ku_opt
                        .map(|v| coef_table::fmt_g(v, 9))
                        .unwrap_or_else(|| ".".to_string());
                    println!(
                        "{trans_hdr:>17}  {:>14}   {kl_s:>11} {ku_s:>11}   {skew_str:>12}",
                        coef_table::fmt_g(k_hat, 9)
                    );
                }
                None => {
                    println!(
                        "{trans_hdr:>17}  {:>14}      (not calculated)     {skew_str:>12}",
                        coef_table::fmt_g(k_hat, 9)
                    );
                }
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("gamma".to_string(), Cell::Number(k_hat));
        self.r_results
            .insert("skewness".to_string(), Cell::Number(final_skew));
        if let Some((kl_opt, ku_opt, _)) = ci_bounds {
            if let Some(kl) = kl_opt {
                self.r_results.insert("lb".to_string(), Cell::Number(kl));
            }
            if let Some(ku) = ku_opt {
                self.r_results.insert("ub".to_string(), Cell::Number(ku));
            }
        }
        Ok(())
    }

    // =======================================================================
    // 4b. bcskew0 — Zero-skewness Box–Cox transform
    // =======================================================================
    pub(super) fn exec_bcskew0(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut delta = 0.01_f64;
        let mut zero = 0.001_f64;
        let mut level_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["delta"]) {
                delta = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid delta({inner})")))?;
                if !delta.is_finite() || delta <= 0.0 {
                    return Err(rc_err(198, "delta() must be positive"));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["zero"]) {
                zero = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid zero({inner})")))?;
                if !zero.is_finite() || zero <= 0.0 {
                    return Err(rc_err(198, "zero() must be positive"));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(rc_err(198, "level() must be between 10 and 99.99"));
                }
                level_opt = Some(lv);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let (lhs, rhs_full) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "bcskew0 requires newvar = exp"))?;
        let newvar = lhs.trim().to_string();
        if newvar.is_empty() {
            return Err(rc_err(198, "bcskew0 requires a new variable name"));
        }
        let (exp_str, qualifiers) = split_qualifiers(rhs_full)?;
        let exp_str = exp_str.trim().to_string();

        let (row_vals, n_obs): (Vec<Option<f64>>, usize) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if ds.variable_index(&newvar).is_some() {
                return Err(rc_err(110, format!("variable {newvar} already defined")));
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut vals = Vec::with_capacity(ds.row_count());
            let mut cnt = 0usize;
            for (r, &sel) in mask.iter().take(ds.row_count()).enumerate() {
                if !sel {
                    vals.push(None);
                    continue;
                }
                let env = self.row_env(ds, r);
                match evaluate(&exp_str, &env)?.as_number() {
                    Some(v) if v.is_finite() => {
                        if v <= 0.0 {
                            return Err(rc_err(
                                411,
                                format!("{exp_str} must be strictly positive"),
                            ));
                        }
                        vals.push(Some(v));
                        cnt += 1;
                    }
                    _ => vals.push(None),
                }
            }
            (vals, cnt)
        };
        if n_obs < 3 {
            return Err(rc_err(2000, "insufficient observations"));
        }
        let xs: Vec<f64> = row_vals.iter().filter_map(|&v| v).collect();

        let bc_val = |x: f64, lam: f64| -> f64 {
            if lam.abs() < 1e-8 {
                x.ln()
            } else {
                (x.powf(lam) - 1.0) / lam
            }
        };
        let eval_skew = |lam: f64| -> Option<f64> {
            let mut ys = Vec::with_capacity(xs.len());
            for &x in &xs {
                let y = bc_val(x, lam);
                if !y.is_finite() {
                    return None;
                }
                ys.push(y);
            }
            diag_skewness_pop(&ys)
        };

        // Match Stata's [R] bcskew0 Newton solver with uncentered forward difference `delta`
        // and stopping tolerance `|skewness - target| <= zero`, with bisection fallback.
        let solve_for_target = |target: f64, lam_init: f64| -> Option<f64> {
            let mut lam = lam_init;
            for _ in 0..80 {
                let f = eval_skew(lam)? - target;
                if !f.is_finite() {
                    break;
                }
                if f.abs() <= zero {
                    return Some(lam);
                }
                let f2 = eval_skew(lam + delta)? - target;
                let df = (f2 - f) / delta;
                if !df.is_finite() || df.abs() < 1e-14 {
                    break;
                }
                let step = (f / df).clamp(-5.0, 5.0);
                lam -= step;
                if !lam.is_finite() {
                    break;
                }
            }
            // Fallback bisection bracket search around lam_init
            let mut lo = lam_init - 1.0;
            let mut hi = lam_init + 1.0;
            let mut f_lo = eval_skew(lo).map(|s| s - target);
            let mut f_hi = eval_skew(hi).map(|s| s - target);
            for _ in 0..20 {
                match (f_lo, f_hi) {
                    (Some(fl), Some(fh)) if fl * fh <= 0.0 => break,
                    _ => {
                        let span = (hi - lo).min(50.0);
                        lo = (lo - span).max(-200.0);
                        hi = (hi + span).min(200.0);
                        f_lo = eval_skew(lo).map(|s| s - target);
                        f_hi = eval_skew(hi).map(|s| s - target);
                    }
                }
            }
            let mut fl = f_lo?;
            let fh = f_hi?;
            if fl * fh > 0.0 {
                return None;
            }
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                let fm = eval_skew(mid)? - target;
                if fm.abs() <= zero {
                    return Some(mid);
                }
                if fm * fl < 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                    fl = fm;
                }
            }
            Some(0.5 * (lo + hi))
        };

        let lam_hat = solve_for_target(0.0, 1.0)
            .ok_or_else(|| "bcskew0 failed to converge".to_string())?;
        let final_skew = eval_skew(lam_hat).unwrap_or(0.0);

        let ci_bounds: Option<(Option<f64>, Option<f64>, f64)> = if let Some(lv) = level_opt {
            if n_obs > 7 {
                let alpha = 1.0 - lv / 100.0;
                let zc = normal_inv_cdf(1.0 - alpha / 2.0);
                let g_hi = diag_dagostino_g1_for_z(n_obs as f64, zc);
                let g_lo = diag_dagostino_g1_for_z(n_obs as f64, -zc);
                let lb = solve_for_target(g_lo, lam_hat);
                let ub = solve_for_target(g_hi, lam_hat);
                Some((lb, ub, lv))
            } else {
                None
            }
        } else {
            None
        };

        let l_str = coef_table::fmt_g(lam_hat, 9);
        let trans_hdr = format!("({exp_str}^L-1)/L");
        let var_label = format!("({exp_str}^{l_str}-1)/{l_str}");

        let new_vals: Vec<Cell> = row_vals
            .into_iter()
            .map(|opt| match opt {
                Some(v) => {
                    let y = bc_val(v, lam_hat);
                    if y.is_finite() {
                        Cell::Number(y)
                    } else {
                        Cell::Missing
                    }
                }
                None => Cell::Missing,
            })
            .collect();
        {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            diag_set_or_add_var(
                ds,
                &newvar,
                VariableType::Float,
                new_vals,
                Some("%9.0g"),
                Some(&var_label),
                false,
            )?;
        }

        if !quiet {
            let lv_disp = level_opt.unwrap_or(self.level);
            println!(
                "        Transform               L      [{}% conf. interval]         Skewness",
                coef_table::fmt_level(lv_disp)
            );
            println!("{}", "-".repeat(78));
            let skew_str = coef_table::fmt_g(final_skew, 9);
            match &ci_bounds {
                Some((lb_opt, ub_opt, _)) => {
                    let lb_s = lb_opt
                        .map(|v| coef_table::fmt_g(v, 9))
                        .unwrap_or_else(|| ".".to_string());
                    let ub_s = ub_opt
                        .map(|v| coef_table::fmt_g(v, 9))
                        .unwrap_or_else(|| ".".to_string());
                    println!(
                        "{trans_hdr:>17}  {:>14}   {lb_s:>11} {ub_s:>11}   {skew_str:>12}",
                        coef_table::fmt_g(lam_hat, 9)
                    );
                }
                None => {
                    println!(
                        "{trans_hdr:>17}  {:>14}      (not calculated)     {skew_str:>12}",
                        coef_table::fmt_g(lam_hat, 9)
                    );
                }
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("lambda".to_string(), Cell::Number(lam_hat));
        self.r_results
            .insert("skewness".to_string(), Cell::Number(final_skew));
        if let Some(lv) = level_opt {
            self.r_results.insert("level".to_string(), Cell::Number(lv));
        }
        if let Some((lb_opt, ub_opt, _)) = ci_bounds {
            if let Some(lb) = lb_opt {
                self.r_results.insert("lb".to_string(), Cell::Number(lb));
            }
            if let Some(ub) = ub_opt {
                self.r_results.insert("ub".to_string(), Cell::Number(ub));
            }
        }
        Ok(())
    }

    // =======================================================================
    // 5. pcorr — Partial and semipartial correlation coefficients
    // =======================================================================
    pub(super) fn exec_pcorr(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let raw_tokens = split_names(&var_str);
        if raw_tokens.len() < 2 {
            return Err(rc_err(198, "pcorr requires varname and at least one other variable"));
        }
        let depvar = raw_tokens[0].clone();
        let rhs_tokens = raw_tokens[1..].to_vec();

        let (fitted, n_obs, df) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let f = fit_ols(ds, &depvar, &rhs_tokens, &mask, false, VceMode::Ols, None)?;
            let n = f.n_obs;
            let d = f.df_r;
            (f, n, d)
        };
        if df == 0 {
            return Err(rc_err(2001, "insufficient degrees of freedom"));
        }
        let df_f = df as f64;
        let pnames = fitted.param_names();
        let mut p_corr = Vec::new();
        let mut sp_corr = Vec::new();
        let mut keep_names = Vec::new();
        let mut rows_out = Vec::new();
        for (i, nm) in pnames.iter().enumerate() {
            if nm == "_cons" {
                continue;
            }
            let b = fitted.coefs[i];
            let se = fitted.ses[i];
            let t = if se > 0.0 && se.is_finite() { b / se } else { 0.0 };
            let rp = t / (t * t + df_f).sqrt();
            let rsp = t.signum() * ((t * t * (1.0 - fitted.r2)) / df_f).max(0.0).sqrt();
            let pval = t_two_sided_p(t.abs(), df_f);
            p_corr.push(rp);
            sp_corr.push(rsp);
            keep_names.push(nm.clone());
            rows_out.push((nm.clone(), rp, rsp, rp * rp, rsp * rsp, pval));
        }

        if !quiet {
            println!("(obs={n_obs})");
            println!();
            println!("Partial and semipartial correlations of {depvar} with");
            println!();
            println!("               Partial   Semipartial       Partial   Semipartial   Significance");
            println!("   Variable      corr.         corr.       corr.^2       corr.^2          value");
            println!("{}", "-".repeat(79));
            for (nm, rp, rsp, rp2, rsp2, pval) in &rows_out {
                println!(
                    "{nm:>11}    {rp:>7.4}       {rsp:>7.4}       {rp2:>7.4}       {rsp2:>7.4}         {pval:>6.4}"
                );
            }
        }

        let k = keep_names.len();
        let mut mp = StataMatrix::new(1, k, p_corr);
        mp.col_names = keep_names.clone();
        mp.row_names = vec!["r".to_string()];
        let mut msp = StataMatrix::new(1, k, sp_corr);
        msp.col_names = keep_names;
        msp.row_names = vec!["r".to_string()];

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_results.insert("df".to_string(), Cell::Number(df_f));
        self.r_matrices.clear();
        self.r_matrices.insert("p_corr".to_string(), mp);
        self.r_matrices.insert("sp_corr".to_string(), msp);
        Ok(())
    }

    // =======================================================================
    // 6. median — K-sample nonparametric median test
    // =======================================================================
    pub(super) fn exec_median(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut exact = false;
        let mut medianties = "below".to_string();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if low == "exact" {
                exact = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["medianties"]) {
                medianties = inner.trim().to_ascii_lowercase();
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let by_var = by_var.ok_or_else(|| rc_err(198, "option by() required"))?;
        let (var_str, qualifiers) = split_qualifiers(main)?;

        let (vname, gname, pairs, group_labels): MedianData = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vcols = expand_varlist_columns(ds, &var_str)?;
            if vcols.len() != 1 {
                return Err(rc_err(198, "median requires exactly one variable"));
            }
            let vc = vcols[0];
            let gc = ds.column_index(&by_var)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut ps = Vec::new();
            let mut gset = BTreeSet::<u64>::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let (Some(xv), Some(gv)) =
                    (ds.rows[r][vc].as_number(), ds.rows[r][gc].as_number())
                {
                    ps.push((xv, gv));
                    gset.insert(gv.to_bits());
                }
            }
            let mut gvals: Vec<f64> = gset.into_iter().map(f64::from_bits).collect();
            gvals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let glabels = gvals
                .into_iter()
                .map(|g| {
                    let lbl = diag_fmt_val_label(ds, &ds.variables[gc].name, g, false);
                    (g, lbl)
                })
                .collect();
            (
                ds.variables[vc].name.clone(),
                ds.variables[gc].name.clone(),
                ps,
                glabels,
            )
        };
        if pairs.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let k = group_labels.len();
        if k < 2 {
            return Err(rc_err(420, "more than 1 group required"));
        }

        let mut all_x: Vec<f64> = pairs.iter().map(|&(x, _)| x).collect();
        all_x.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let med = diag_median_sorted(&all_x);

        let mut c_no = vec![0usize; k];
        let mut c_yes = vec![0usize; k];
        let mut rng = self.rng_state.borrow_mut();
        for &(x, g) in &pairs {
            let gi = group_labels
                .iter()
                .position(|(gv, _)| (*gv - g).abs() == 0.0)
                .unwrap();
            let above = if x > med {
                true
            } else if x < med {
                false
            } else {
                match medianties.as_str() {
                    "above" => true,
                    "drop" => continue,
                    "split" => diag_next_uniform(&mut rng) >= 0.5,
                    _ => false, // "below" (default)
                }
            };
            if above {
                c_yes[gi] += 1;
            } else {
                c_no[gi] += 1;
            }
        }
        drop(rng);

        let r_no: usize = c_no.iter().sum();
        let r_yes: usize = c_yes.iter().sum();
        let total = r_no + r_yes;
        let col_tot: Vec<usize> = (0..k).map(|j| c_no[j] + c_yes[j]).collect();

        // Pearson chi2
        let mut chi2 = 0.0;
        let tf = total as f64;
        for j in 0..k {
            let e0 = (r_no as f64) * (col_tot[j] as f64) / tf;
            let e1 = (r_yes as f64) * (col_tot[j] as f64) / tf;
            if e0 > 0.0 {
                chi2 += (c_no[j] as f64 - e0).powi(2) / e0;
            }
            if e1 > 0.0 {
                chi2 += (c_yes[j] as f64 - e1).powi(2) / e1;
            }
        }
        let df = (k - 1) as f64;
        let p_chi2 = chi2_sf(chi2, df);

        let (chi2_cc, p_cc, p_exact, p1_exact) = if k == 2 {
            let a = c_no[0] as f64;
            let b = c_no[1] as f64;
            let c = c_yes[0] as f64;
            let d = c_yes[1] as f64;
            let denom = (r_no as f64) * (r_yes as f64) * (col_tot[0] as f64) * (col_tot[1] as f64);
            let cc = if denom > 0.0 {
                let num = ((a * d - b * c).abs() - 0.5 * tf).max(0.0);
                num * num * tf / denom
            } else {
                0.0
            };
            let pc = chi2_sf(cc, 1.0);
            let (p1, p2) = if exact {
                diag_fisher_exact(a, b, c, d)
            } else {
                (f64::NAN, f64::NAN)
            };
            (Some(cc), Some(pc), p2, p1)
        } else {
            (None, None, f64::NAN, f64::NAN)
        };

        if !quiet {
            println!();
            println!("Median test");
            println!();
            println!("Greater than     {gname}");
            print!("the median     ");
            for (_, lbl) in &group_labels {
                print!(" {lbl:>9}");
            }
            println!("      Total");
            println!("{}", "-".repeat(16 + k * 10 + 11));
            print!("{:>13}  ", "no");
            for &v in &c_no {
                print!(" {v:>9}");
            }
            println!("   {r_no:>9}");
            print!("{:>13}  ", "yes");
            for &v in &c_yes {
                print!(" {v:>9}");
            }
            println!("   {r_yes:>9}");
            println!("{}", "-".repeat(16 + k * 10 + 11));
            print!("{:>13}  ", "Total");
            for &v in &col_tot {
                print!(" {v:>9}");
            }
            println!("   {total:>9}");
            println!();
            println!("   Pearson chi2({}) = {chi2:>8.4}   Pr = {p_chi2:>5.3}", k - 1);
            if exact && p_exact.is_finite() {
                println!("           Fisher's exact =                 {p_exact:>5.3}");
                println!("   1-sided Fisher's exact =                 {p1_exact:>5.3}");
            }
            if let (Some(cc), Some(pc)) = (chi2_cc, p_cc) {
                println!("Continuity corrected:");
                println!("   Pearson chi2({}) = {cc:>8.4}   Pr = {pc:>5.3}", k - 1);
            }
        }
        let _ = vname;

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(tf));
        self.r_results
            .insert("groups".to_string(), Cell::Number(k as f64));
        self.r_results.insert("p50".to_string(), Cell::Number(med));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("p".to_string(), Cell::Number(p_chi2));
        if let (Some(cc), Some(pc)) = (chi2_cc, p_cc) {
            self.r_results.insert("chi2_cc".to_string(), Cell::Number(cc));
            self.r_results.insert("p_cc".to_string(), Cell::Number(pc));
        }
        if exact && p_exact.is_finite() {
            self.r_results
                .insert("p_exact".to_string(), Cell::Number(p_exact));
            self.r_results
                .insert("p1_exact".to_string(), Cell::Number(p1_exact));
        }
        Ok(())
    }

    // =======================================================================
    // 7. symmetry / symmi — Symmetry and marginal homogeneity tests
    // =======================================================================
    fn parse_symmetry_options(
        options: &str,
    ) -> Result<(bool, bool, bool, bool, bool, bool), String> {
        let mut contrib = false;
        let mut exact = false;
        let mut mh = false;
        let mut notable = false;
        let mut trend = false;
        let mut cc = false;
        for opt in split_option_tokens(options) {
            match opt.to_ascii_lowercase().as_str() {
                "contrib" => contrib = true,
                "exact" => exact = true,
                "mh" => mh = true,
                "notable" => notable = true,
                "trend" => trend = true,
                "cc" => cc = true,
                _ => return Err(rc_err(198, format!("option {opt} not allowed"))),
            }
        }
        Ok((contrib, exact, mh, notable, trend, cc))
    }

    pub(super) fn exec_symmetry(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (contrib, exact, mh, notable, trend, cc) = Self::parse_symmetry_options(options)?;
        let (main_no_w, weight_spec) = split_weight_clause(main)?;
        if let Some((wkind, _)) = &weight_spec {
            if *wkind != WeightKind::FWeight {
                return Err(rc_err(101, "only fweights are allowed"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let (rname, cname, levels, numeric_scores, counts): TabulateCounts = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() != 2 {
                return Err(rc_err(198, "symmetry requires two variables"));
            }
            let (rc, cc_col) = (cols[0], cols[1]);
            let r_is_str = is_string_type(ds.variables[rc].storage_type);
            let c_is_str = is_string_type(ds.variables[cc_col].storage_type);
            if r_is_str != c_is_str {
                return Err(rc_err(109, "type mismatch"));
            }
            if r_is_str && trend {
                return Err(rc_err(109, "trend requires numeric variables"));
            }
            let w_col = match &weight_spec {
                Some((_, wvar)) => Some(ds.column_index(wvar)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let rn = ds.variables[rc].name.clone();
            let cn = ds.variables[cc_col].name.clone();

            let row_weight = |r: usize| -> Result<Option<usize>, String> {
                match w_col {
                    None => Ok(Some(1usize)),
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(w) => {
                            if !w.is_finite() || w < 0.0 || (w - w.round()).abs() > 1e-9 {
                                return Err(rc_err(401, "may not use noninteger frequency weights"));
                            }
                            let wi = w.round() as usize;
                            if wi == 0 { Ok(None) } else { Ok(Some(wi)) }
                        }
                        None => Ok(None),
                    },
                }
            };

            if r_is_str {
                let mut lset = BTreeSet::<String>::new();
                let mut obs: Vec<(String, String, usize)> = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let Some(w) = row_weight(r)? else { continue };
                    if let (Cell::String(a), Cell::String(b)) =
                        (&ds.rows[r][rc], &ds.rows[r][cc_col])
                    {
                        if a.is_empty() || b.is_empty() {
                            continue;
                        }
                        lset.insert(a.clone());
                        lset.insert(b.clone());
                        obs.push((a.clone(), b.clone(), w));
                    }
                }
                let lbls: Vec<String> = lset.into_iter().collect();
                let k = lbls.len();
                let mut tab = vec![vec![0usize; k]; k];
                for (a, b, w) in obs {
                    let i = lbls.iter().position(|v| v == &a).unwrap();
                    let j = lbls.iter().position(|v| v == &b).unwrap();
                    tab[i][j] += w;
                }
                (rn, cn, lbls, None, tab)
            } else {
                let mut lset = BTreeSet::<u64>::new();
                let mut obs: Vec<(f64, f64, usize)> = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let Some(w) = row_weight(r)? else { continue };
                    if let (Some(a), Some(b)) = (
                        ds.rows[r][rc].as_number(),
                        ds.rows[r][cc_col].as_number(),
                    ) {
                        lset.insert(a.to_bits());
                        lset.insert(b.to_bits());
                        obs.push((a, b, w));
                    }
                }
                let mut lvals: Vec<f64> = lset.into_iter().map(f64::from_bits).collect();
                lvals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let k = lvals.len();
                let mut tab = vec![vec![0usize; k]; k];
                for (a, b, w) in obs {
                    let i = lvals.iter().position(|&v| (v - a).abs() == 0.0).unwrap();
                    let j = lvals.iter().position(|&v| (v - b).abs() == 0.0).unwrap();
                    tab[i][j] += w;
                }
                let lbls: Vec<String> = lvals
                    .iter()
                    .map(|&v| diag_fmt_val_label(ds, &rn, v, false))
                    .collect();
                (rn, cn, lbls, Some(lvals), tab)
            }
        };

        self.run_symmetry_table(
            &rname,
            &cname,
            &levels,
            numeric_scores.as_deref(),
            &counts,
            contrib,
            exact,
            mh,
            notable,
            trend,
            cc,
            quiet,
        )
    }

    pub(super) fn exec_symmi(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (contrib, exact, mh, notable, trend, cc) = Self::parse_symmetry_options(options)?;
        let raw_rows: Vec<&str> = main.split('\\').collect();
        if raw_rows.len() < 2 {
            return Err(rc_err(198, "symmi requires at least a 2x2 table"));
        }
        let mut counts: Vec<Vec<usize>> = Vec::with_capacity(raw_rows.len());
        let mut expected_cols: Option<usize> = None;
        for row_str in raw_rows {
            let toks: Vec<&str> = row_str.split_whitespace().collect();
            if toks.is_empty() {
                return Err(rc_err(198, "empty row in symmi table"));
            }
            match expected_cols {
                None => expected_cols = Some(toks.len()),
                Some(n) if toks.len() != n => {
                    return Err(rc_err(503, "matrix must be square"));
                }
                _ => {}
            }
            let mut row = Vec::with_capacity(toks.len());
            for tok in toks {
                let v: f64 = tok
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid count '{tok}' in symmi")))?;
                if !v.is_finite() || v < 0.0 || (v - v.round()).abs() > 1e-9 {
                    return Err(rc_err(198, format!("invalid count '{tok}' in symmi")));
                }
                row.push(v.round() as usize);
            }
            counts.push(row);
        }
        let k = counts.len();
        if expected_cols != Some(k) {
            return Err(rc_err(503, "matrix must be square"));
        }
        let levels: Vec<String> = (1..=k).map(|i| i.to_string()).collect();
        let scores: Vec<f64> = (1..=k).map(|i| i as f64).collect();
        self.run_symmetry_table(
            "Row",
            "Col",
            &levels,
            Some(&scores),
            &counts,
            contrib,
            exact,
            mh,
            notable,
            trend,
            cc,
            quiet,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn run_symmetry_table(
        &mut self,
        rname: &str,
        cname: &str,
        levels: &[String],
        numeric_scores: Option<&[f64]>,
        counts: &[Vec<usize>],
        contrib: bool,
        exact: bool,
        mh: bool,
        notable: bool,
        trend: bool,
        cc: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let k = levels.len();
        if k < 2 {
            return Err(rc_err(420, "table must be at least 2x2"));
        }
        let row_tot: Vec<usize> = (0..k).map(|i| counts[i].iter().sum()).collect();
        let col_tot: Vec<usize> = (0..k).map(|j| (0..k).map(|i| counts[i][j]).sum()).collect();
        let total: usize = row_tot.iter().sum();

        // Bowker asymptotic symmetry
        let mut chi2_sym = 0.0;
        let mut df_sym = 0usize;
        let mut contribs: Vec<(usize, usize, f64)> = Vec::new();
        for (i, row) in counts.iter().enumerate().take(k) {
            for (offset, &cij) in row[i + 1..k].iter().enumerate() {
                let j = i + 1 + offset;
                let n1 = cij as f64;
                let n2 = counts[j][i] as f64;
                let s = n1 + n2;
                if s > 0.0 {
                    let c = (n1 - n2).powi(2) / s;
                    chi2_sym += c;
                    df_sym += 1;
                    contribs.push((i + 1, j + 1, c));
                } else {
                    contribs.push((i + 1, j + 1, 0.0));
                }
            }
        }
        let p_sym = if df_sym > 0 {
            chi2_sf(chi2_sym, df_sym as f64)
        } else {
            f64::NAN
        };

        // Stuart-Maxwell marginal homogeneity
        let d: Vec<f64> = (0..k)
            .map(|i| row_tot[i] as f64 - col_tot[i] as f64)
            .collect();
        let mut vmat = vec![vec![0.0; k]; k];
        for i in 0..k {
            vmat[i][i] = row_tot[i] as f64 + col_tot[i] as f64 - 2.0 * counts[i][i] as f64;
            for j in 0..k {
                if i != j {
                    vmat[i][j] = -(counts[i][j] as f64 + counts[j][i] as f64);
                }
            }
        }
        let v_pinv = diag_sym_pinv(&vmat);
        let mut chi2_sm = 0.0;
        for i in 0..k {
            for j in 0..k {
                chi2_sm += d[i] * v_pinv[i][j] * d[j];
            }
        }
        let df_sm = diag_sym_rank(&vmat).min(k - 1);
        let p_sm = if df_sm > 0 {
            chi2_sf(chi2_sm.max(0.0), df_sm as f64)
        } else {
            f64::NAN
        };

        // Bickeböller and no-diagonals marginal homogeneity
        let mut chi2_bick = 0.0;
        let mut chi2_nod_raw = 0.0;
        for i in 0..k {
            let ri = row_tot[i] as f64;
            let ci = col_tot[i] as f64;
            if ri + ci > 0.0 {
                chi2_bick += (ri - ci).powi(2) / (ri + ci);
            }
            let r_nd = ri - counts[i][i] as f64;
            let c_nd = ci - counts[i][i] as f64;
            if r_nd + c_nd > 0.0 {
                chi2_nod_raw += (r_nd - c_nd).powi(2) / (r_nd + c_nd);
            }
        }
        let chi2_nod = ((k - 1) as f64 / k as f64) * chi2_nod_raw;
        let p_bick = chi2_sf(chi2_bick, (k - 1) as f64);
        let p_nod = chi2_sf(chi2_nod, (k - 1) as f64);

        // Breslow-Day test for linear trend in the (log) RR
        let (chi2_t, p_trend) = if trend {
            let scores = numeric_scores
                .ok_or_else(|| rc_err(109, "trend requires numeric variables"))?;
            let mut num = 0.0_f64;
            let mut den = 0.0_f64;
            for i in 0..k {
                for j in (i + 1)..k {
                    let n1 = counts[i][j] as f64;
                    let n2 = counts[j][i] as f64;
                    let dx = scores[j] - scores[i];
                    num += (n1 - n2) * dx;
                    den += (n1 + n2) * dx * dx;
                }
            }
            let cc_val = if cc {
                let step = scores[1] - scores[0];
                let eq_spaced = step > 0.0
                    && (1..k - 1).all(|i| {
                        ((scores[i + 1] - scores[i]) - step).abs()
                            <= 1e-9 * step.abs().max(1.0)
                    });
                if eq_spaced {
                    0.5 * step
                } else {
                    return Err(rc_err(198, "cc requires equally spaced exposure levels"));
                }
            } else {
                0.0
            };
            let ct = if den > 0.0 {
                (num.abs() - cc_val).max(0.0).powi(2) / den
            } else {
                f64::NAN
            };
            let pt = if ct.is_finite() {
                chi2_sf(ct, 1.0)
            } else {
                f64::NAN
            };
            (ct, pt)
        } else {
            (f64::NAN, f64::NAN)
        };

        // Exact symmetry test: product of Binomial(N_ij, 0.5)
        let p_exact = if exact {
            let mut pair_ns: Vec<i64> = Vec::new();
            let mut pair_obs: Vec<i64> = Vec::new();
            let mut total_states: u128 = 1;
            for (i, row) in counts.iter().enumerate().take(k) {
                for (offset, &cij) in row[i + 1..k].iter().enumerate() {
                    let j = i + 1 + offset;
                    let nij = (cij + counts[j][i]) as i64;
                    if nij > 0 {
                        pair_ns.push(nij);
                        pair_obs.push(cij as i64);
                        total_states = total_states.saturating_mul((nij + 1) as u128);
                    }
                }
            }
            if pair_ns.is_empty() {
                1.0
            } else {
                let ln2 = std::f64::consts::LN_2;
                let pmfs: Vec<Vec<f64>> = pair_ns
                    .iter()
                    .map(|&n| {
                        let base = -(n as f64) * ln2;
                        (0..=n).map(|a| (diag_log_choose(n, a) + base).exp()).collect()
                    })
                    .collect();
                let p_obs: f64 = pmfs
                    .iter()
                    .zip(pair_obs.iter())
                    .map(|(v, &a)| v[a as usize])
                    .product();
                if total_states <= 5_000_000 {
                    // Exact recursive sum
                    let thresh = p_obs * (1.0 + 1e-12);
                    // Precompute suffix max pmfs for fast pruning of strictly greater branches
                    let np = pmfs.len();
                    let mut suffix_max = vec![1.0; np + 1];
                    for idx in (0..np).rev() {
                        let m = pmfs[idx].iter().copied().fold(0.0_f64, f64::max);
                        suffix_max[idx] = suffix_max[idx + 1] * m;
                    }
                    fn dfs(
                        idx: usize,
                        cur_p: f64,
                        pmfs: &[Vec<f64>],
                        suffix_max: &[f64],
                        thresh: f64,
                        sum: &mut f64,
                    ) {
                        if idx == pmfs.len() {
                            if cur_p <= thresh {
                                *sum += cur_p;
                            }
                            return;
                        }
                        if cur_p * suffix_max[idx] <= thresh {
                            *sum += cur_p;
                            return;
                        }
                        for &pv in &pmfs[idx] {
                            let nxt = cur_p * pv;
                            if nxt > 0.0 {
                                dfs(idx + 1, nxt, pmfs, suffix_max, thresh, sum);
                            }
                        }
                    }
                    let mut sum = 0.0;
                    dfs(0, 1.0, &pmfs, &suffix_max, thresh, &mut sum);
                    sum.min(1.0)
                } else {
                    // Monte Carlo fallback for very high-dimensional tables
                    let mut rng = self.rng_state.borrow_mut();
                    let reps = 100_000usize;
                    let mut hits = 0usize;
                    for _ in 0..reps {
                        let mut pv = 1.0;
                        for (p_idx, &n) in pair_ns.iter().enumerate() {
                            let mut a = 0usize;
                            for _ in 0..n {
                                if diag_next_uniform(&mut rng) < 0.5 {
                                    a += 1;
                                }
                            }
                            pv *= pmfs[p_idx][a];
                        }
                        if pv <= p_obs * (1.0 + 1e-12) {
                            hits += 1;
                        }
                    }
                    hits as f64 / reps as f64
                }
            }
        } else {
            f64::NAN
        };

        if !quiet {
            if !notable {
                println!();
                println!("             {cname}");
                print!("{rname:>10}  ");
                for lbl in levels {
                    print!(" {lbl:>9}");
                }
                println!("       Total");
                println!("{}", "-".repeat(12 + k * 10 + 12));
                for i in 0..k {
                    print!("{:>10}  ", levels[i]);
                    for &v in &counts[i] {
                        print!(" {v:>9}");
                    }
                    println!("   {:>9}", row_tot[i]);
                }
                println!("{}", "-".repeat(12 + k * 10 + 12));
                print!("{:>10}  ", "Total");
                for &v in &col_tot {
                    print!(" {v:>9}");
                }
                println!("   {total:>9}");
                println!();
            }
            if contrib {
                println!("Symmetry contributions:");
                for (i, j, c) in &contribs {
                    println!("  n{i}_{j} & n{j}_{i}    {c:>8.4}");
                }
                println!();
            }
            println!(
                "Symmetry (asymptotic)                 {chi2_sym:>8.2}   {df_sym:>4}   {p_sym:>6.4}"
            );
            println!(
                "Marginal homogeneity (Stuart-Maxwell) {chi2_sm:>8.2}   {df_sm:>4}   {p_sm:>6.4}"
            );
            if mh {
                println!(
                    "Marginal homogeneity (Bickenboller)   {chi2_bick:>8.2}   {:>4}   {p_bick:>6.4}",
                    k - 1
                );
                println!(
                    "Marginal homogeneity (no diagonals)   {chi2_nod:>8.2}   {:>4}   {p_nod:>6.4}",
                    k - 1
                );
            }
            if trend {
                println!(
                    "Linear trend in the (log) RR          {chi2_t:>8.2}   {:>4}   {p_trend:>6.4}",
                    1
                );
            }
            if exact && p_exact.is_finite() {
                println!(
                    "Symmetry (exact significance probability)            {p_exact:>6.4}"
                );
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("N_pair".to_string(), Cell::Number(total as f64));
        self.r_results
            .insert("N".to_string(), Cell::Number(total as f64));
        self.r_results
            .insert("chi2".to_string(), Cell::Number(chi2_sym));
        self.r_results
            .insert("df".to_string(), Cell::Number(df_sym as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_sym));
        self.r_results
            .insert("chi2_sm".to_string(), Cell::Number(chi2_sm));
        self.r_results
            .insert("df_sm".to_string(), Cell::Number(df_sm as f64));
        self.r_results
            .insert("p_sm".to_string(), Cell::Number(p_sm));
        if mh {
            self.r_results
                .insert("chi2_b".to_string(), Cell::Number(chi2_bick));
            self.r_results
                .insert("df_b".to_string(), Cell::Number((k - 1) as f64));
            self.r_results
                .insert("p_b".to_string(), Cell::Number(p_bick));
            self.r_results
                .insert("chi2_nd".to_string(), Cell::Number(chi2_nod));
            self.r_results
                .insert("df_nd".to_string(), Cell::Number((k - 1) as f64));
            self.r_results
                .insert("p_nd".to_string(), Cell::Number(p_nod));
        }
        if trend {
            self.r_results
                .insert("chi2_t".to_string(), Cell::Number(chi2_t));
            self.r_results
                .insert("p_trend".to_string(), Cell::Number(p_trend));
        }
        if exact && p_exact.is_finite() {
            self.r_results
                .insert("p_exact".to_string(), Cell::Number(p_exact));
        }
        Ok(())
    }

    // =======================================================================
    // 8. runtest — Wald-Wolfowitz runs test for random order
    // =======================================================================
    pub(super) fn exec_runtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut continuity = false;
        let mut drop_ties = false;
        let mut split_ties = false;
        let mut use_mean = false;
        let mut thresh_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "continuity" || low == "cont" {
                continuity = true;
            } else if low == "drop" {
                drop_ties = true;
            } else if low == "split" {
                split_ties = true;
            } else if low == "mean" {
                use_mean = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["threshold", "thresh"]) {
                let v: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid threshold({inner})")))?;
                thresh_opt = Some(v);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (vname, raw_seq): (String, Vec<Option<f64>>) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() != 1 {
                return Err(rc_err(198, "runtest requires exactly one variable"));
            }
            let c = cols[0];
            let mask = self.selected_mask(ds, &qualifiers)?;
            let seq: Vec<Option<f64>> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|&(r, _)| mask[r])
                .map(|(_, row)| row[c].as_number())
                .collect();
            (ds.variables[c].name.clone(), seq)
        };

        // Trim leading and trailing missing values; reject interior missing values.
        let first = raw_seq
            .iter()
            .position(|v| v.is_some())
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let last = raw_seq.iter().rposition(|v| v.is_some()).unwrap();
        let mut vals = Vec::with_capacity(last - first + 1);
        for item in &raw_seq[first..=last] {
            match item {
                Some(v) => vals.push(*v),
                None => {
                    return Err(rc_err(
                        416,
                        "missing values encountered in interior of series",
                    ))
                }
            }
        }

        let thresh = if let Some(t) = thresh_opt {
            t
        } else if use_mean {
            vals.iter().sum::<f64>() / vals.len() as f64
        } else {
            let mut s = vals.clone();
            s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            diag_median_sorted(&s)
        };

        let mut flags = Vec::with_capacity(vals.len());
        let mut rng = self.rng_state.borrow_mut();
        for &v in &vals {
            if v > thresh {
                flags.push(true);
            } else if v < thresh {
                flags.push(false);
            } else if drop_ties {
                continue;
            } else if split_ties {
                flags.push(diag_next_uniform(&mut rng) >= 0.5);
            } else {
                flags.push(false);
            }
        }
        drop(rng);

        let n = flags.len();
        if n < 2 {
            return Err(rc_err(2000, "insufficient observations"));
        }
        let n_above = flags.iter().filter(|&&b| b).count();
        let n_below = n - n_above;
        let mut n_runs = 1usize;
        for i in 1..n {
            if flags[i] != flags[i - 1] {
                n_runs += 1;
            }
        }

        let nf = n as f64;
        let n0 = n_below as f64;
        let n1 = n_above as f64;
        let mu = 2.0 * n0 * n1 / nf + 1.0;
        let var = 2.0 * n0 * n1 * (2.0 * n0 * n1 - nf) / (nf * nf * (nf - 1.0));
        let diff = if continuity {
            let d = n_runs as f64 - mu;
            if d > 0.0 {
                d - 0.5
            } else if d < 0.0 {
                d + 0.5
            } else {
                0.0
            }
        } else {
            n_runs as f64 - mu
        };
        let z = if var > 0.0 { diff / var.sqrt() } else { f64::NAN };
        let p = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };

        let t_str = coef_table::fmt_g(thresh, 9);
        if !quiet {
            println!(" N({vname} <= {t_str}) = {n_below}");
            println!("  N({vname} > {t_str}) = {n_above}");
            println!("           obs = {n}");
            println!("       N(runs) = {n_runs}");
            println!("             z = {z:.2}");
            println!("      Prob>|z| = {}", diag_fmt_no_lead_zero(p, 2));
        }

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(nf));
        self.r_results
            .insert("N_below".to_string(), Cell::Number(n0));
        self.r_results
            .insert("N_above".to_string(), Cell::Number(n1));
        self.r_results
            .insert("n_runs".to_string(), Cell::Number(n_runs as f64));
        self.r_results.insert("mean".to_string(), Cell::Number(mu));
        self.r_results.insert("Var".to_string(), Cell::Number(var));
        self.r_results.insert("z".to_string(), Cell::Number(z));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        Ok(())
    }

    // =======================================================================
    // 9. nptrend — Cochran-Armitage, Jonckheere-Terpstra, linear, Cuzick
    // =======================================================================
    pub(super) fn exec_nptrend(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut group_var: Option<String> = None;
        let mut test_kind: Option<&str> = None;
        let mut score_resp: Option<Vec<f64>> = None;
        let mut score_grp: Option<Vec<f64>> = None;
        let mut exact = false;
        let mut exact_enumerate = false;
        let mut exact_show = false;
        let mut exact_reps: usize = 10_000;
        let mut exact_dots: usize = 100;
        let mut exact_seed: Option<u64> = None;
        let mut nolabel = false;
        let mut notable = false;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["group", "by"]) {
                group_var = Some(inner.trim().to_string());
            } else if low == "carmitage" {
                test_kind = Some("carmitage");
            } else if low == "jterpstra" {
                test_kind = Some("jterpstra");
            } else if low == "linear" {
                test_kind = Some("linear");
            } else if low == "cuzick" {
                test_kind = Some("cuzick");
            } else if let Some(inner) = parse_paren_option(&opt, &["scoreresponse"]) {
                score_resp = Some(diag_parse_numlist(&inner)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["scoregroup"]) {
                score_grp = Some(diag_parse_numlist(&inner)?);
            } else if low == "exact" {
                exact = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["exact"]) {
                exact = true;
                let (first, sub_opts) = split_comma(&inner);
                let first_low = first.trim().to_ascii_lowercase();
                if first_low.starts_with("enum") {
                    exact_enumerate = true;
                } else if first_low.starts_with("monte") || first_low == "mc" {
                    exact_enumerate = false;
                }
                let tokens = if sub_opts.trim().is_empty() {
                    split_option_tokens(&inner)
                } else {
                    split_option_tokens(sub_opts)
                };
                for sub in tokens {
                    let sl = sub.to_ascii_lowercase();
                    if sl.starts_with("enum") {
                        exact_enumerate = true;
                    } else if sl.starts_with("monte") || sl == "mc" {
                        exact_enumerate = false;
                    } else if sl == "show" {
                        exact_show = true;
                    } else if let Some(rv) = parse_paren_option(&sub, &["reps"]) {
                        exact_reps = rv
                            .trim()
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid reps({rv})")))?;
                    } else if let Some(dv) = parse_paren_option(&sub, &["dots"]) {
                        exact_dots = dv
                            .trim()
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid dots({dv})")))?;
                    } else if let Some(sv) = parse_paren_option(&sub, &["rseed", "seed"]) {
                        exact_seed = Some(
                            sv.trim()
                                .parse()
                                .map_err(|_| rc_err(198, format!("invalid rseed({sv})")))?,
                        );
                    }
                }
            } else if low == "nolabel" {
                nolabel = true;
            } else if low == "notable" {
                notable = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let group_var = group_var.ok_or_else(|| rc_err(198, "option group() required"))?;
        let test_kind = test_kind.unwrap_or("cuzick");
        let (var_str, qualifiers) = split_qualifiers(main)?;

        let (y_name, g_name, raw_y, raw_g, g_labels): CuzickData = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() != 1 {
                return Err(rc_err(198, "nptrend requires exactly one response variable"));
            }
            let yc = cols[0];
            let gc = ds.column_index(&group_var)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut ys = Vec::new();
            let mut gs = Vec::new();
            let mut gset = BTreeSet::<u64>::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let (Some(yv), Some(gv)) =
                    (ds.rows[r][yc].as_number(), ds.rows[r][gc].as_number())
                {
                    ys.push(yv);
                    gs.push(gv);
                    gset.insert(gv.to_bits());
                }
            }
            let mut gu: Vec<f64> = gset.into_iter().map(f64::from_bits).collect();
            gu.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let gn = ds.variables[gc].name.clone();
            let gl: Vec<(f64, String)> = gu
                .into_iter()
                .map(|v| (v, diag_fmt_val_label(ds, &gn, v, nolabel)))
                .collect();
            (ds.variables[yc].name.clone(), gn, ys, gs, gl)
        };

        let n = raw_y.len();
        let k_grp = g_labels.len();
        if n < 2 || k_grp < 2 {
            return Err(rc_err(2000, "insufficient observations or groups"));
        }

        // Map unique sorted response values if scoreresponse() given
        let mut y_uniq_set = BTreeSet::<u64>::new();
        for &v in &raw_y {
            y_uniq_set.insert(v.to_bits());
        }
        let mut y_uniq: Vec<f64> = y_uniq_set.into_iter().map(f64::from_bits).collect();
        y_uniq.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let n_resp = y_uniq.len();

        let y_scores: Vec<f64> = if let Some(ref sr) = score_resp {
            if sr.len() != n_resp {
                return Err(rc_err(
                    198,
                    "scoreresponse() length must match number of response levels",
                ));
            }
            raw_y
                .iter()
                .map(|&v| {
                    let idx = y_uniq.iter().position(|&u| (u - v).abs() == 0.0).unwrap();
                    sr[idx]
                })
                .collect()
        } else {
            raw_y.clone()
        };

        let g_score_vals: Vec<f64> = if let Some(ref sg) = score_grp {
            if sg.len() != k_grp {
                return Err(rc_err(
                    198,
                    "scoregroup() length must match number of groups",
                ));
            }
            sg.clone()
        } else {
            g_labels.iter().map(|&(v, _)| v).collect()
        };

        let g_idx: Vec<usize> = raw_g
            .iter()
            .map(|&g| {
                g_labels
                    .iter()
                    .position(|&(gv, _)| (gv - g).abs() == 0.0)
                    .unwrap()
            })
            .collect();
        let g_scores: Vec<f64> = g_idx.iter().map(|&i| g_score_vals[i]).collect();

        // Compute test statistic & SE
        let nf = n as f64;
        let gbar = g_scores.iter().sum::<f64>() / nf;
        let sgg: f64 = g_scores.iter().map(|&g| (g - gbar).powi(2)).sum();

        let resp_for_stat: Vec<f64> = if test_kind == "cuzick" {
            diag_midranks(&y_scores)
        } else {
            y_scores.clone()
        };

        let (stat, se, z, p_asym, dep_chi2, dep_df, dep_p, title) = match test_kind {
            "carmitage" => {
                let ybar = y_scores.iter().sum::<f64>() / nf;
                let syy: f64 = y_scores.iter().map(|&y| (y - ybar).powi(2)).sum();
                let sgy: f64 = g_scores
                    .iter()
                    .zip(y_scores.iter())
                    .map(|(&g, &y)| (g - gbar) * (y - ybar))
                    .sum();
                let st = sgy / sgg;
                let se_v = ((syy / nf) / sgg).max(0.0).sqrt();
                let zv = if se_v > 0.0 { st / se_v } else { f64::NAN };
                let pv = if zv.is_finite() {
                    2.0 * (1.0 - normal_cdf(zv.abs()))
                } else {
                    f64::NAN
                };
                // Departure from trend chi2(k-2)
                let (dc, dd, dp) = if k_grp >= 3 && n_resp == 2 {
                    let mut ss_bet = 0.0;
                    for gi in 0..k_grp {
                        let vals_g: Vec<f64> = y_scores
                            .iter()
                            .enumerate()
                            .filter(|&(i, _)| g_idx[i] == gi)
                            .map(|(_, &y)| y)
                            .collect();
                        if !vals_g.is_empty() {
                            let mg = vals_g.iter().sum::<f64>() / vals_g.len() as f64;
                            ss_bet += vals_g.len() as f64 * (mg - ybar).powi(2);
                        }
                    }
                    let chi2_all = if syy > 0.0 { ss_bet / (syy / nf) } else { 0.0 };
                    let chi2_d = (chi2_all - zv * zv).max(0.0);
                    let df_d = k_grp - 2;
                    (Some(chi2_d), Some(df_d), Some(chi2_sf(chi2_d, df_d as f64)))
                } else {
                    (None, None, None)
                };
                (st, se_v, zv, pv, dc, dd, dp, "Cochran-Armitage test for trend")
            }
            "jterpstra" => {
                // T = sum_{j < j'} (C_{jj'} - D_{jj'}) per [R] nptrend Methods and formulas.
                let mut grp_counts = vec![0usize; k_grp];
                let mut grp_ys: Vec<Vec<f64>> = vec![Vec::new(); k_grp];
                for i in 0..n {
                    grp_counts[g_idx[i]] += 1;
                    grp_ys[g_idx[i]].push(y_scores[i]);
                }
                let mut jt = 0.0;
                for a in 0..k_grp {
                    for b in (a + 1)..k_grp {
                        for &ya in &grp_ys[a] {
                            for &yb in &grp_ys[b] {
                                if yb > ya {
                                    jt += 1.0;
                                } else if yb < ya {
                                    jt -= 1.0;
                                }
                            }
                        }
                    }
                }
                // Exact tie-corrected variance for T = sum(C - D).
                let mut tie_counts = Vec::<usize>::new();
                let mut sy = y_scores.clone();
                sy.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let mut i = 0;
                while i < n {
                    let mut j = i + 1;
                    while j < n && (sy[j] - sy[i]).abs() == 0.0 {
                        j += 1;
                    }
                    tie_counts.push(j - i);
                    i = j;
                }
                let t1 = (nf * (nf - 1.0) * (2.0 * nf + 5.0)
                    - grp_counts
                        .iter()
                        .map(|&c| {
                            let cf = c as f64;
                            cf * (cf - 1.0) * (2.0 * cf + 5.0)
                        })
                        .sum::<f64>()
                    - tie_counts
                        .iter()
                        .map(|&t| {
                            let tf = t as f64;
                            tf * (tf - 1.0) * (2.0 * tf + 5.0)
                        })
                        .sum::<f64>())
                    / 18.0;
                let t2 = if nf > 1.0 {
                    grp_counts
                        .iter()
                        .map(|&c| {
                            let cf = c as f64;
                            cf * (cf - 1.0)
                        })
                        .sum::<f64>()
                        * tie_counts
                            .iter()
                            .map(|&t| {
                                let tf = t as f64;
                                tf * (tf - 1.0)
                            })
                            .sum::<f64>()
                        / (2.0 * nf * (nf - 1.0))
                } else {
                    0.0
                };
                let t3 = if nf > 2.0 {
                    grp_counts
                        .iter()
                        .map(|&c| {
                            let cf = c as f64;
                            cf * (cf - 1.0) * (cf - 2.0)
                        })
                        .sum::<f64>()
                        * tie_counts
                            .iter()
                            .map(|&t| {
                                let tf = t as f64;
                                tf * (tf - 1.0) * (tf - 2.0)
                            })
                            .sum::<f64>()
                        / (9.0 * nf * (nf - 1.0) * (nf - 2.0))
                } else {
                    0.0
                };
                let var = (t1 + t2 + t3).max(0.0);
                let se_v = var.sqrt();
                let zv = if se_v > 0.0 { jt / se_v } else { f64::NAN };
                let pv = if zv.is_finite() {
                    2.0 * (1.0 - normal_cdf(zv.abs()))
                } else {
                    f64::NAN
                };
                (
                    jt,
                    se_v,
                    zv,
                    pv,
                    None,
                    None,
                    None,
                    "Jonckheere-Terpstra test for trend",
                )
            }
            "linear" | "cuzick" => {
                let ybar = resp_for_stat.iter().sum::<f64>() / nf;
                let syy: f64 = resp_for_stat.iter().map(|&y| (y - ybar).powi(2)).sum();
                let sgy: f64 = g_scores
                    .iter()
                    .zip(resp_for_stat.iter())
                    .map(|(&g, &y)| (g - gbar) * (y - ybar))
                    .sum();
                let st = sgy / nf;
                let var_t = (syy * sgg / (nf * nf * (nf - 1.0))).max(0.0);
                let se_v = var_t.sqrt();
                let zv = if se_v > 0.0 { st / se_v } else { f64::NAN };
                let pv = if zv.is_finite() {
                    2.0 * (1.0 - normal_cdf(zv.abs()))
                } else {
                    f64::NAN
                };
                let ttl = if test_kind == "linear" {
                    "Linear-by-linear test for trend"
                } else {
                    "Cuzick's test with rank scores"
                };
                (st, se_v, zv, pv, None, None, None, ttl)
            }
            _ => unreachable!(),
        };

        // Optional exact permutation test (Monte Carlo or complete enumeration).
        let mut rng_state_str: Option<String> = None;
        let mut actual_n_perm: usize = exact_reps;
        let mc_res = if exact && exact_enumerate {
            // Sort responses ascending and enumerate all distinct multiset permutations of group labels.
            let mut y_order: Vec<usize> = (0..n).collect();
            y_order.sort_by(|&a, &b| {
                resp_for_stat[a]
                    .partial_cmp(&resp_for_stat[b])
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            let y_sorted: Vec<f64> = y_order.iter().map(|&i| resp_for_stat[i]).collect();
            let ybar_s = y_sorted.iter().sum::<f64>() / nf;
            let y_sorted_c: Vec<f64> = y_sorted.iter().map(|&y| y - ybar_s).collect();
            // Build tie-block ranges for fast O(n * k) JT C - D evaluation.
            let mut tie_blocks: Vec<(usize, usize)> = Vec::new();
            let mut bi = 0usize;
            while bi < n {
                let mut bj = bi + 1;
                while bj < n && (y_sorted[bj] - y_sorted[bi]).abs() == 0.0 {
                    bj += 1;
                }
                tie_blocks.push((bi, bj));
                bi = bj;
            }
            let mut perm_g = g_idx.clone();
            perm_g.sort_unstable();
            let mut grp_counts = vec![0usize; k_grp];
            for &g in &perm_g {
                grp_counts[g] += 1;
            }
            let mut total_log = ln_gamma(n as f64 + 1.0);
            for &c in &grp_counts {
                total_log -= ln_gamma(c as f64 + 1.0);
            }
            let total_est = total_log.exp();
            if !quiet {
                if total_est <= 1e9 {
                    println!(
                        "(enumerating all {} possible permutations)",
                        coef_table::fmt_int_commas(total_est.round() as usize)
                    );
                } else {
                    println!("(enumerating all {total_est:.2e} possible permutations)");
                }
            }
            let mut c_lower = 0usize;
            let mut c_upper = 0usize;
            let mut n_enum = 0usize;
            let eps = 1e-12 * stat.abs().max(1.0);
            let mut seen = vec![0i64; k_grp];
            let mut blk_cnt = vec![0i64; k_grp];
            loop {
                let t_perm = if test_kind == "carmitage" {
                    let sgy_p: f64 = perm_g
                        .iter()
                        .zip(y_sorted_c.iter())
                        .map(|(&g, &yc)| (g_score_vals[g] - gbar) * yc)
                        .sum();
                    sgy_p / sgg
                } else if test_kind == "jterpstra" {
                    // Since y_sorted is non-decreasing, for each tie block [start, end),
                    // every earlier block has strictly smaller y. For obs in this block with group g:
                    //   concordant = sum_{h < g} seen[h]
                    //   discordant = sum_{h > g} seen[h]
                    seen.fill(0);
                    let mut cd = 0i64;
                    for &(start, end) in &tie_blocks {
                        blk_cnt.fill(0);
                        for &g in &perm_g[start..end] {
                            blk_cnt[g] += 1;
                            let less: i64 = seen[..g].iter().sum();
                            let greater: i64 = seen[g + 1..k_grp].iter().sum();
                            cd += less - greater;
                        }
                        for h in 0..k_grp {
                            seen[h] += blk_cnt[h];
                        }
                    }
                    cd as f64
                } else {
                    let sgy_p: f64 = perm_g
                        .iter()
                        .zip(y_sorted_c.iter())
                        .map(|(&g, &yc)| (g_score_vals[g] - gbar) * yc)
                        .sum();
                    sgy_p / nf
                };
                if t_perm <= stat + eps {
                    c_lower += 1;
                }
                if t_perm >= stat - eps {
                    c_upper += 1;
                }
                n_enum += 1;
                let _ = exact_dots;
                // Advance to next distinct lexicographic permutation of perm_g.
                let mut i = n.saturating_sub(1);
                while i > 0 && perm_g[i - 1] >= perm_g[i] {
                    i -= 1;
                }
                if i == 0 {
                    break;
                }
                let mut j = n - 1;
                while perm_g[j] <= perm_g[i - 1] {
                    j -= 1;
                }
                perm_g.swap(i - 1, j);
                perm_g[i..].reverse();
            }
            actual_n_perm = n_enum;
            let rn = n_enum as f64;
            let p_lo = c_lower as f64 / rn;
            let p_hi = c_upper as f64 / rn;
            let p_two = (2.0 * p_lo.min(p_hi)).min(1.0);
            Some((
                c_lower, c_upper, p_lo, p_hi, p_two, 0.0, 0.0, 0.0, p_lo, p_lo, p_hi, p_hi,
                p_two, p_two,
            ))
        } else if exact {
            let mut local_rng = match exact_seed {
                Some(s) => crate::rng::Mt64::new(s),
                None => self.rng_state.borrow().clone(),
            };
            rng_state_str = Some(local_rng.to_state_string());
            let ybar_s = resp_for_stat.iter().sum::<f64>() / nf;
            let g_centered: Vec<f64> = g_scores.iter().map(|&g| g - gbar).collect();
            let mut perm = resp_for_stat.clone();
            let mut c_lower = 0usize;
            let mut c_upper = 0usize;
            let eps = 1e-12 * stat.abs().max(1.0);
            for rep in 0..exact_reps {
                // Fisher-Yates shuffle
                for i in (1..n).rev() {
                    let j = (diag_next_uniform(&mut local_rng) * (i + 1) as f64) as usize;
                    perm.swap(i, j.min(i));
                }
                let t_perm = if test_kind == "carmitage" {
                    let sgy_p: f64 = g_centered
                        .iter()
                        .zip(perm.iter())
                        .map(|(&gc, &y)| gc * (y - ybar_s))
                        .sum();
                    sgy_p / sgg
                } else if test_kind == "jterpstra" {
                    let mut jt_p = 0.0;
                    for i in 0..n {
                        for j in 0..n {
                            if g_idx[i] < g_idx[j] {
                                if perm[j] > perm[i] {
                                    jt_p += 1.0;
                                } else if perm[j] < perm[i] {
                                    jt_p -= 1.0;
                                }
                            }
                        }
                    }
                    jt_p
                } else {
                    g_centered
                        .iter()
                        .zip(perm.iter())
                        .map(|(&gc, &y)| gc * (y - ybar_s))
                        .sum::<f64>()
                        / nf
                };
                if t_perm <= stat + eps {
                    c_lower += 1;
                }
                if t_perm >= stat - eps {
                    c_upper += 1;
                }
                let _ = (rep, exact_dots);
            }
            if exact_seed.is_none() {
                *self.rng_state.borrow_mut() = local_rng;
            }
            let rn = exact_reps as f64;
            let p_lo = c_lower as f64 / rn;
            let p_hi = c_upper as f64 / rn;
            let p_two = (2.0 * p_lo.min(p_hi)).min(1.0);
            let se_lo = (p_lo * (1.0 - p_lo) / rn).sqrt();
            let se_hi = (p_hi * (1.0 - p_hi) / rn).sqrt();
            let se_two = (p_two * (1.0 - p_two) / rn).sqrt();
            let (lb_lo, ub_lo) = diag_exact_binom_ci(c_lower as f64, rn, 95.0);
            let (lb_hi, ub_hi) = diag_exact_binom_ci(c_upper as f64, rn, 95.0);
            let (lb_two, ub_two) =
                diag_exact_binom_ci((c_lower.min(c_upper) * 2).min(exact_reps) as f64, rn, 95.0);
            Some((
                c_lower, c_upper, p_lo, p_hi, p_two, se_lo, se_hi, se_two, lb_lo, ub_lo, lb_hi,
                ub_hi, lb_two, ub_two,
            ))
        } else {
            None
        };

        if !quiet {
            if let Some((c_lo, c_hi, p_lo, p_hi, p_two, se_lo, se_hi, se_two, lb_lo, ub_lo, lb_hi, ub_hi, lb_two, ub_two)) =
                &mc_res
            {
                if exact_show && !exact_enumerate {
                    let perm_var = if test_kind == "carmitage" && n_resp == 2 {
                        &y_name
                    } else {
                        &g_name
                    };
                    println!(
                        "Monte Carlo permutation results                     Number of observations = {n:>7}"
                    );
                    println!(
                        "Permutation variable: {perm_var:<25}     Number of permutations = {:>7}",
                        coef_table::fmt_int_commas(exact_reps)
                    );
                    println!();
                    println!("                                                                    Monte Carlo error");
                    println!("{}", "-".repeat(86));
                    println!(
                        "            T    T(obs)        Test        c        n        p   SE(p)   [95% CI(p)]"
                    );
                    println!("{}", "-".repeat(86));
                    println!(
                        "        _pm_1 {:>9}       lower {:>8} {:>8}  {}  {}  {}  {}",
                        coef_table::fmt_g(stat, 9),
                        c_lo,
                        exact_reps,
                        diag_fmt_no_lead_zero(*p_lo, 4),
                        diag_fmt_no_lead_zero(*se_lo, 4),
                        diag_fmt_no_lead_zero(*lb_lo, 4),
                        diag_fmt_no_lead_zero(*ub_lo, 4),
                    );
                    println!(
                        "                              upper {:>8} {:>8}  {}  {}  {}  {}",
                        c_hi,
                        exact_reps,
                        diag_fmt_no_lead_zero(*p_hi, 4),
                        diag_fmt_no_lead_zero(*se_hi, 4),
                        diag_fmt_no_lead_zero(*lb_hi, 4),
                        diag_fmt_no_lead_zero(*ub_hi, 4),
                    );
                    println!(
                        "                          two-sided                    {}  {}  {}  {}",
                        diag_fmt_no_lead_zero(*p_two, 4),
                        diag_fmt_no_lead_zero(*se_two, 4),
                        diag_fmt_no_lead_zero(*lb_two, 4),
                        diag_fmt_no_lead_zero(*ub_two, 4),
                    );
                    println!("{}", "-".repeat(86));
                }
            }
            println!("{title}");
            println!("   Number of observations = {n:>9}");
            println!("         Number of groups = {k_grp:>9}");
            println!("Number of response levels = {n_resp:>9}");
            if !notable {
                println!();
                println!("                                         Mean");
                println!("                                     response       Number");
                println!("        Group      Group score          score       of obs");
                println!("{}", "-".repeat(58));
                println!("{g_name:>13}");
                for (gi, (_, lbl)) in g_labels.iter().enumerate() {
                    let gs_v = g_score_vals[gi];
                    let ys_g: Vec<f64> = y_scores
                        .iter()
                        .enumerate()
                        .filter(|&(i, _)| g_idx[i] == gi)
                        .map(|(_, &y)| y)
                        .collect();
                    let cnt = ys_g.len();
                    let m = if cnt > 0 {
                        ys_g.iter().sum::<f64>() / cnt as f64
                    } else {
                        f64::NAN
                    };
                    println!(
                        "{lbl:>13}    {:>11}     {:>10}    {:>9}",
                        coef_table::fmt_g(gs_v, 9),
                        coef_table::fmt_g(m, 9),
                        cnt
                    );
                }
                println!();
            }
            println!("                  Statistic = {:>10}", coef_table::fmt_g(stat, 9));
            println!("                  Std. err. = {:>10}", coef_table::fmt_g(se, 9));
            println!("                          z = {z:>10.3}");
            println!("                 Prob > |z| = {p_asym:>10.4}");
            if let Some((_, _, _, _, p_two, _, _, _, _, _, _, _, _, _)) = mc_res {
                if exact_enumerate {
                    println!(
                        "                 Exact prob = {p_two:>10.4} (enumerated all {} permutations)",
                        coef_table::fmt_int_commas(actual_n_perm)
                    );
                } else {
                    println!(
                        "                 Exact prob = {p_two:>10.4} ({} Monte Carlo permutations)",
                        coef_table::fmt_int_commas(actual_n_perm)
                    );
                }
            }
            if let (Some(dc), Some(dd), Some(dp)) = (dep_chi2, dep_df, dep_p) {
                println!("Test of departure from trend:");
                println!("                    chi2({dd}) = {dc:>10.2}");
                println!("                Prob > chi2 = {dp:>10.4}");
            }
        }

        let p_l_asym = if z.is_finite() {
            normal_cdf(z)
        } else {
            f64::NAN
        };
        let p_u_asym = if z.is_finite() {
            1.0 - normal_cdf(z)
        } else {
            f64::NAN
        };

        // Build 4 x k_grp summary matrix r(table): row 0 = group value, 1 = group score,
        // 2 = mean response score, 3 = count.
        let mut tbl_data = Vec::with_capacity(4 * k_grp);
        for &(gv, _) in &g_labels {
            tbl_data.push(gv);
        }
        for &gs_v in &g_score_vals {
            tbl_data.push(gs_v);
        }
        let mut grp_cnts = vec![0.0_f64; k_grp];
        let mut grp_sums = vec![0.0_f64; k_grp];
        for i in 0..n {
            grp_cnts[g_idx[i]] += 1.0;
            grp_sums[g_idx[i]] += y_scores[i];
        }
        for gi in 0..k_grp {
            tbl_data.push(if grp_cnts[gi] > 0.0 {
                grp_sums[gi] / grp_cnts[gi]
            } else {
                f64::NAN
            });
        }
        tbl_data.extend_from_slice(&grp_cnts);

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(nf));
        self.r_results
            .insert("n_groups".to_string(), Cell::Number(k_grp as f64));
        self.r_results
            .insert("n_rsp_levels".to_string(), Cell::Number(n_resp as f64));
        if test_kind == "carmitage" {
            self.r_results.insert("beta".to_string(), Cell::Number(stat));
        }
        self.r_results.insert("T".to_string(), Cell::Number(stat));
        self.r_results.insert("se".to_string(), Cell::Number(se));
        self.r_results.insert("z".to_string(), Cell::Number(z));
        self.r_results.insert("p".to_string(), Cell::Number(p_asym));
        self.r_results
            .insert("p_l".to_string(), Cell::Number(p_l_asym));
        self.r_results
            .insert("p_u".to_string(), Cell::Number(p_u_asym));
        self.r_results
            .insert("test".to_string(), Cell::String(test_kind.to_string()));
        self.r_results
            .insert("group".to_string(), Cell::String(g_name));
        self.r_matrices
            .insert("table".to_string(), StataMatrix::new(4, k_grp, tbl_data));
        if let (Some(dc), Some(dd), Some(dp)) = (dep_chi2, dep_df, dep_p) {
            self.r_results
                .insert("chi2_depart".to_string(), Cell::Number(dc));
            self.r_results
                .insert("df_depart".to_string(), Cell::Number(dd as f64));
            self.r_results
                .insert("p_depart".to_string(), Cell::Number(dp));
        }
        if let Some((_, _, p_lo, p_hi, p_two, _, _, _, _, _, _, _, _, _)) = mc_res {
            self.r_results
                .insert("p_exact".to_string(), Cell::Number(p_two));
            self.r_results
                .insert("p_l_exact".to_string(), Cell::Number(p_lo));
            self.r_results
                .insert("p_u_exact".to_string(), Cell::Number(p_hi));
            self.r_results
                .insert("n_perm".to_string(), Cell::Number(actual_n_perm as f64));
            if exact_enumerate {
                self.r_results
                    .insert("exact".to_string(), Cell::String("enumerate".to_string()));
            } else {
                self.r_results
                    .insert("exact".to_string(), Cell::String("montecarlo".to_string()));
                self.r_results
                    .insert("n_reps".to_string(), Cell::Number(exact_reps as f64));
                if let Some(rs) = rng_state_str {
                    self.r_results
                        .insert("rngstate".to_string(), Cell::String(rs));
                }
            }
        }
        Ok(())
    }

    // =======================================================================
    // 10. kapwgt & kap — Interrater agreement
    // =======================================================================
    pub(super) fn exec_kapwgt(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (name_raw, body) = split_word(rest.trim());
        let name = name_raw.trim().to_ascii_lowercase();
        if name.is_empty() {
            return Err(rc_err(198, "kapwgt requires a weight matrix name"));
        }
        let body = body.trim();
        if body.is_empty() {
            let key = format!("__kapwgt_{name}");
            let mat = self
                .matrices
                .get(&key)
                .ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
            if !quiet {
                for i in 0..mat.rows {
                    let line: Vec<String> = (0..=i)
                        .map(|j| format!("{:>6.4}", mat.data[i * mat.cols + j]))
                        .collect();
                    println!(" {}", line.join(" "));
                }
            }
            return Ok(());
        }
        let rows_raw: Vec<&str> = body.split('\\').map(str::trim).filter(|s| !s.is_empty()).collect();
        if rows_raw.is_empty() {
            return Err(rc_err(198, "kapwgt requires matrix entries"));
        }
        let k = rows_raw.len();
        let mut mat = vec![vec![0.0; k]; k];
        for (i, row_s) in rows_raw.iter().enumerate() {
            let vals: Vec<f64> = row_s
                .split_whitespace()
                .map(|t| {
                    t.parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid weight value: {t}")))
                })
                .collect::<Result<Vec<_>, _>>()?;
            if vals.len() != i + 1 {
                return Err(rc_err(
                    198,
                    format!("kapwgt row {} must have {} entries", i + 1, i + 1),
                ));
            }
            for (j, &v) in vals.iter().enumerate() {
                mat[i][j] = v;
                mat[j][i] = v;
            }
        }
        let mut data = Vec::with_capacity(k * k);
        for row in &mat {
            data.extend_from_slice(row);
        }
        self.matrices
            .insert(format!("__kapwgt_{name}"), StataMatrix::new(k, k, data));
        if !quiet {
            // Stata kapwgt produces no output on success
        }
        Ok(())
    }

    pub(super) fn exec_kap(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut show_tab = false;
        let mut wgt_opt: Option<String> = None;
        let mut absolute = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "tab" || low == "table" {
                show_tab = true;
            } else if low == "absolute" || low == "abs" {
                absolute = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["wgt", "weight"]) {
                wgt_opt = Some(inner.trim().to_ascii_lowercase());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let (main_no_w, weight_spec) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let (names, var_labels, rows_data, row_weights, labels_vec): RankSumData = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() < 2 {
                return Err(rc_err(198, "kap requires at least two variables"));
            }
            let w_col = match &weight_spec {
                Some((_, wvar)) => Some(ds.column_index(wvar)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut rdata = Vec::new();
            let mut rwts = Vec::new();
            let mut lset = BTreeSet::<u64>::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let wt = if let Some(wc) = w_col {
                    match ds.rows[r][wc].as_number() {
                        Some(w) if w.is_finite() && w >= 0.0 => {
                            if w == 0.0 {
                                continue;
                            }
                            w
                        }
                        _ => continue,
                    }
                } else {
                    1.0
                };
                let mut vals = Vec::with_capacity(cols.len());
                let mut ok = true;
                for &c in &cols {
                    match ds.rows[r][c].as_number() {
                        Some(v) => vals.push(v),
                        None => {
                            if cols.len() == 2 {
                                ok = false;
                                break;
                            }
                            vals.push(f64::NAN);
                        }
                    }
                }
                if ok {
                    for &v in &vals {
                        if v.is_finite() {
                            lset.insert(v.to_bits());
                        }
                    }
                    rdata.push(vals);
                    rwts.push(wt);
                }
            }
            let mut lvals: Vec<f64> = lset.into_iter().map(f64::from_bits).collect();
            lvals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let nms: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            let vlbls: Vec<String> = cols
                .iter()
                .enumerate()
                .map(|(i, &c)| {
                    let l = ds.variables[c].label.trim();
                    if l.is_empty() {
                        format!("Category {}", i + 1)
                    } else {
                        l.to_string()
                    }
                })
                .collect();
            let lbls: Vec<(f64, String)> = lvals
                .iter()
                .map(|&v| (v, diag_fmt_val_label(ds, &nms[0], v, false)))
                .collect();
            (nms, vlbls, rdata, rwts, lbls)
        };
        let n = rows_data.len();
        if n == 0 {
            return Err(rc_err(2000, "no observations"));
        }

        // Detect `kappa` frequency-count mode (non-negative integer counts with zeros,
        // and no `kap`-only options like wgt(), tab, absolute, or weights).
        // NOTE: `mod.rs` routes both `"kap"` and `"kappa"` to `exec_kap`.
        let kap_only_opts = wgt_opt.is_some() || show_tab || absolute || weight_spec.is_some();
        let all_nonneg_int = rows_data.iter().all(|row| {
            row.iter()
                .filter(|v| v.is_finite())
                .all(|&v| v >= 0.0 && (v - v.round()).abs() < 1e-12)
        });
        let has_zero = rows_data
            .iter()
            .any(|row| row.iter().any(|&v| v.is_finite() && v == 0.0));
        let max_val = rows_data
            .iter()
            .flat_map(|row| row.iter().copied())
            .filter(|v| v.is_finite())
            .fold(0.0_f64, f64::max);
        let is_freq_kappa = !kap_only_opts
            && all_nonneg_int
            && has_zero
            && ((names.len() == 2 && max_val >= 2.0) || names.len() >= 3);

        if is_freq_kappa {
            // Multi-rater frequency-count Fleiss kappa (`kappa` command).
            let k = names.len();
            let valid: Vec<&Vec<f64>> = rows_data
                .iter()
                .filter(|row| {
                    row.iter().all(|v| v.is_finite()) && row.iter().sum::<f64>() > 0.0
                })
                .collect();
            let nv = valid.len();
            if nv == 0 {
                return Err(rc_err(2000, "no observations"));
            }
            let nvf = nv as f64;
            let mi: Vec<f64> = valid.iter().map(|r| r.iter().sum::<f64>()).collect();
            let m_sum: f64 = mi.iter().sum();
            let m_bar = m_sum / nvf;
            let const_m = mi.iter().all(|&m| (m - mi[0]).abs() < 1e-12);

            if k == 2 {
                // Binary multiple-rater kappa (`[R] kappa`, m > 2, k = 2).
                let p = valid.iter().map(|r| r[0]).sum::<f64>() / m_sum;
                let q = 1.0 - p;
                let b_val = valid
                    .iter()
                    .zip(mi.iter())
                    .map(|(r, &mf)| (r[0] - mf * p).powi(2) / mf)
                    .sum::<f64>()
                    / nvf;
                let w_val = valid
                    .iter()
                    .zip(mi.iter())
                    .map(|(r, &mf)| r[0] * (mf - r[0]) / mf)
                    .sum::<f64>()
                    / (nvf * (m_bar - 1.0)).max(1e-300);
                let kappa = (b_val - w_val) / (b_val + (m_bar - 1.0) * w_val).max(1e-300);
                let m_h = nvf / mi.iter().map(|&mf| 1.0 / mf).sum::<f64>();
                let se = if m_bar > 1.0 && p * q > 0.0 {
                    let inner = (2.0 * (m_h - 1.0)
                        + (m_bar - m_h) * (1.0 - 4.0 * p * q) / (m_bar * p * q))
                        .max(0.0);
                    inner.sqrt() / ((m_bar - 1.0) * (nvf * m_h).sqrt())
                } else {
                    f64::NAN
                };
                let z = if se.is_finite() && se > 0.0 {
                    kappa / se
                } else {
                    f64::NAN
                };
                let p_val = if z.is_finite() {
                    1.0 - normal_cdf(z)
                } else {
                    f64::NAN
                };
                if !quiet {
                    println!("Two-outcomes, multiple raters:");
                    println!("         Kappa         Z     Prob>Z");
                    println!("{}", "-".repeat(36));
                    if z.is_finite() {
                        println!("       {kappa:>7.4}    {z:>6.2}     {p_val:>6.4}");
                    } else {
                        println!("       {kappa:>7.4}    {:>6}     {:>6}", ".", ".");
                    }
                }
                self.r_results.clear();
                self.r_results
                    .insert("kappa".to_string(), Cell::Number(kappa));
                self.r_results.insert(
                    "se".to_string(),
                    if se.is_finite() {
                        Cell::Number(se)
                    } else {
                        Cell::Missing
                    },
                );
                self.r_results.insert(
                    "z".to_string(),
                    if z.is_finite() {
                        Cell::Number(z)
                    } else {
                        Cell::Missing
                    },
                );
                if p_val.is_finite() {
                    self.r_results
                        .insert("p_z".to_string(), Cell::Number(p_val));
                }
                return Ok(());
            }

            // Multi-category multiple-rater kappa (`[R] kappa`, m > 2, k > 2).
            let mut pj = vec![0.0; k];
            let mut kj = vec![0.0; k];
            let mut num = 0.0;
            let mut den = 0.0;
            for j in 0..k {
                let tot_j: f64 = valid.iter().map(|r| r[j]).sum();
                let p = tot_j / m_sum;
                let q = 1.0 - p;
                pj[j] = p;
                let b_j = valid
                    .iter()
                    .zip(mi.iter())
                    .map(|(r, &mf)| (r[j] - mf * p).powi(2) / mf)
                    .sum::<f64>()
                    / nvf;
                let w_j = valid
                    .iter()
                    .zip(mi.iter())
                    .map(|(r, &mf)| r[j] * (mf - r[j]) / mf)
                    .sum::<f64>()
                    / (nvf * (m_bar - 1.0)).max(1e-300);
                kj[j] = (b_j - w_j) / (b_j + (m_bar - 1.0) * w_j).max(1e-300);
                num += p * q * kj[j];
                den += p * q;
            }
            let kappa = if den > 0.0 { num / den } else { f64::NAN };
            let se = if const_m && mi[0] >= 2.0 && den > 0.0 {
                let m = mi[0];
                let s1 = pj.iter().map(|&p| p * (1.0 - p)).sum::<f64>();
                let s2 = pj
                    .iter()
                    .map(|&p| {
                        let q = 1.0 - p;
                        p * q * (q - p)
                    })
                    .sum::<f64>();
                (2.0_f64.sqrt() / (s1 * (nvf * m * (m - 1.0)).sqrt()))
                    * (s1 * s1 - s2).max(0.0).sqrt()
            } else {
                f64::NAN
            };
            let z = if se.is_finite() && se > 0.0 {
                kappa / se
            } else {
                f64::NAN
            };
            let p_val = if z.is_finite() {
                1.0 - normal_cdf(z)
            } else {
                f64::NAN
            };
            if !quiet {
                println!("        Outcome       Kappa        Z      Prob>Z");
                println!("{}", "-".repeat(48));
                for (j, lbl) in var_labels.iter().enumerate() {
                    if const_m && mi[0] >= 2.0 {
                        let m = mi[0];
                        let sej = (2.0 / (nvf * m * (m - 1.0))).sqrt();
                        let zj = kj[j] / sej;
                        let pj_val = 1.0 - normal_cdf(zj);
                        println!("{lbl:>15}     {:>7.4}   {zj:>6.2}      {pj_val:>6.4}", kj[j]);
                    } else {
                        println!("{lbl:>15}     {:>7.4}   {:>6}      {:>6}", kj[j], ".", ".");
                    }
                }
                println!("{}", "-".repeat(48));
                if z.is_finite() {
                    println!("       combined     {kappa:>7.4}   {z:>6.2}      {p_val:>6.4}");
                } else {
                    println!("       combined     {kappa:>7.4}   {:>6}      {:>6}", ".", ".");
                }
                if !const_m {
                    println!("Note: Number of ratings per subject vary; cannot calculate test");
                    println!("      statistics.");
                }
            }
            self.r_results.clear();
            self.r_results
                .insert("kappa".to_string(), Cell::Number(kappa));
            self.r_results.insert(
                "se".to_string(),
                if se.is_finite() {
                    Cell::Number(se)
                } else {
                    Cell::Missing
                },
            );
            self.r_results.insert(
                "z".to_string(),
                if z.is_finite() {
                    Cell::Number(z)
                } else {
                    Cell::Missing
                },
            );
            if p_val.is_finite() {
                self.r_results
                    .insert("p_z".to_string(), Cell::Number(p_val));
            }
            return Ok(());
        }

        if names.len() == 2 {
            // Two unique raters (Cohen's kappa, unweighted or weighted)
            let k = if absolute {
                let max_v = labels_vec
                    .iter()
                    .map(|(v, _)| v.round() as i64)
                    .max()
                    .unwrap_or(1)
                    .max(1);
                max_v as usize
            } else {
                labels_vec.len()
            };
            let mut tab = vec![vec![0.0_f64; k]; k];
            let mut nf = 0.0_f64;
            for (row, &wt) in rows_data.iter().zip(row_weights.iter()) {
                let (i, j) = if absolute {
                    ((row[0].round() as i64 - 1) as usize, (row[1].round() as i64 - 1) as usize)
                } else {
                    let i = labels_vec.iter().position(|&(v, _)| (v - row[0]).abs() == 0.0).unwrap();
                    let j = labels_vec.iter().position(|&(v, _)| (v - row[1]).abs() == 0.0).unwrap();
                    (i, j)
                };
                tab[i][j] += wt;
                nf += wt;
            }
            if nf <= 0.0 {
                return Err(rc_err(2000, "no observations"));
            }
            let mut pr = vec![0.0; k];
            let mut pc = vec![0.0; k];
            for i in 0..k {
                for j in 0..k {
                    let p = tab[i][j] / nf;
                    pr[i] += p;
                    pc[j] += p;
                }
            }
            let wmat: Vec<Vec<f64>> = match wgt_opt.as_deref() {
                None => (0..k)
                    .map(|i| (0..k).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
                    .collect(),
                Some("w") => {
                    let denom = (k.saturating_sub(1)).max(1) as f64;
                    (0..k)
                        .map(|i| {
                            (0..k)
                                .map(|j| 1.0 - (i as f64 - j as f64).abs() / denom)
                                .collect()
                        })
                        .collect()
                }
                Some("w2") => {
                    let denom = (k.saturating_sub(1)).max(1) as f64;
                    (0..k)
                        .map(|i| {
                            (0..k)
                                .map(|j| 1.0 - ((i as f64 - j as f64) / denom).powi(2))
                                .collect()
                        })
                        .collect()
                }
                Some(wname) => {
                    let key = format!("__kapwgt_{wname}");
                    let m = self
                        .matrices
                        .get(&key)
                        .ok_or_else(|| rc_err(111, format!("weighting matrix {wname} not found")))?;
                    if m.rows != k || m.cols != k {
                        return Err(rc_err(
                            503,
                            format!("weighting matrix {wname} is {}x{}, expected {k}x{k}", m.rows, m.cols),
                        ));
                    }
                    (0..k)
                        .map(|i| (0..k).map(|j| m.data[i * k + j]).collect())
                        .collect()
                }
            };

            let mut po = 0.0;
            let mut pe = 0.0;
            let mut wi = vec![0.0; k];
            let mut wj = vec![0.0; k];
            for i in 0..k {
                for j in 0..k {
                    po += (tab[i][j] / nf) * wmat[i][j];
                    pe += pr[i] * pc[j] * wmat[i][j];
                    wi[i] += pc[j] * wmat[i][j];
                    wj[j] += pr[i] * wmat[i][j];
                }
            }
            let kappa = if (1.0 - pe).abs() > 0.0 {
                (po - pe) / (1.0 - pe)
            } else {
                f64::NAN
            };
            let mut s_sum = 0.0;
            for i in 0..k {
                for j in 0..k {
                    s_sum += pr[i] * pc[j] * (wmat[i][j] - wi[i] - wj[j]).powi(2);
                }
            }
            let se = if (1.0 - pe).abs() > 0.0 {
                (s_sum - pe * pe).max(0.0).sqrt() / ((1.0 - pe) * nf.sqrt())
            } else {
                f64::NAN
            };
            let z = if se > 0.0 && se.is_finite() {
                kappa / se
            } else {
                f64::NAN
            };
            let p_val = if z.is_finite() {
                1.0 - normal_cdf(z)
            } else {
                f64::NAN
            };

            if !quiet {
                if show_tab {
                    println!();
                    print!("{:>10} |", names[0]);
                    for j in 0..k {
                        let lbl = labels_vec
                            .get(j)
                            .map(|(_, s)| s.as_str())
                            .unwrap_or("");
                        print!(" {lbl:>9}");
                    }
                    println!(" |     Total");
                    for (i, row) in tab.iter().enumerate().take(k) {
                        let lbl = labels_vec
                            .get(i)
                            .map(|(_, s)| s.as_str())
                            .unwrap_or("");
                        print!("{lbl:>10} |");
                        let mut rs = 0.0;
                        for &val in row.iter().take(k) {
                            print!(" {:>9.0}", val);
                            rs += val;
                        }
                        println!(" | {rs:>9.0}");
                    }
                    print!("{:>10} |", "Total");
                    for cs in (0..k).map(|j| (0..k).map(|i| tab[i][j]).sum::<f64>()) {
                        print!(" {cs:>9.0}");
                    }
                    println!(" | {nf:>9.0}");
                    println!();
                }
                if wgt_opt.is_some() {
                    println!();
                    println!("Ratings weighted by:");
                    let disp_idx: Vec<usize> = if absolute {
                        labels_vec
                            .iter()
                            .filter_map(|(v, _)| {
                                let idx = v.round() as i64 - 1;
                                if idx >= 0 && (idx as usize) < k {
                                    Some(idx as usize)
                                } else {
                                    None
                                }
                            })
                            .collect()
                    } else {
                        (0..k).collect()
                    };
                    for &i in &disp_idx {
                        for &j in &disp_idx {
                            print!("  {:>6.4}", wmat[i][j]);
                        }
                        println!();
                    }
                    println!();
                }
                println!("             Expected");
                println!("Agreement   agreement     Kappa   Std. err.         Z      Prob>Z");
                println!("{}", "-".repeat(65));
                println!(
                    "{:>8.2}%   {:>8.2}%   {kappa:>7.4}     {se:>7.4}    {z:>6.2}      {p_val:>6.4}",
                    po * 100.0,
                    pe * 100.0
                );
            }

            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(nf));
            self.r_results
                .insert("prop_o".to_string(), Cell::Number(po));
            self.r_results
                .insert("prop_e".to_string(), Cell::Number(pe));
            self.r_results
                .insert("kappa".to_string(), Cell::Number(kappa));
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("z".to_string(), Cell::Number(z));
            self.r_results
                .insert("p_z".to_string(), Cell::Number(p_val));
        } else {
            // Multi-rater Fleiss kappa
            let k = labels_vec.len();
            let mut xij = vec![vec![0usize; k]; n];
            let mut mi = vec![0usize; n];
            for (r, row) in rows_data.iter().enumerate() {
                for &v in row {
                    if v.is_finite() {
                        if let Some(j) = labels_vec.iter().position(|&(lv, _)| (lv - v).abs() == 0.0) {
                            xij[r][j] += 1;
                            mi[r] += 1;
                        }
                    }
                }
            }
            let m_sum: f64 = mi.iter().map(|&c| c as f64).sum();
            let m_bar = m_sum / n as f64;
            let const_m = mi.iter().all(|&c| c == mi[0]);
            let mut pj = vec![0.0; k];
            let mut kj = vec![0.0; k];
            let mut num = 0.0;
            let mut den = 0.0;
            for j in 0..k {
                let tot_j: f64 = xij.iter().map(|r| r[j] as f64).sum();
                let p = tot_j / m_sum;
                let q = 1.0 - p;
                pj[j] = p;
                let b_j: f64 = xij
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| mi[i] > 0)
                    .map(|(i, r)| {
                        let mf = mi[i] as f64;
                        (r[j] as f64 - mf * p).powi(2) / mf
                    })
                    .sum::<f64>()
                    / n as f64;
                let w_j: f64 = xij
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| mi[i] > 0)
                    .map(|(i, r)| {
                        let mf = mi[i] as f64;
                        (r[j] as f64) * (mf - r[j] as f64) / mf
                    })
                    .sum::<f64>()
                    / (n as f64 * (m_bar - 1.0)).max(1.0);
                kj[j] = (b_j - w_j) / (b_j + (m_bar - 1.0) * w_j).max(1e-300);
                num += p * q * kj[j];
                den += p * q;
            }
            let kappa = if den > 0.0 { num / den } else { f64::NAN };
            let se = if const_m && mi[0] >= 2 && den > 0.0 {
                let m = mi[0] as f64;
                let s1 = pj.iter().map(|&p| p * (1.0 - p)).sum::<f64>();
                let s2 = pj
                    .iter()
                    .map(|&p| {
                        let q = 1.0 - p;
                        p * q * (q - p)
                    })
                    .sum::<f64>();
                (2.0_f64.sqrt() / (s1 * (n as f64 * m * (m - 1.0)).sqrt()))
                    * (s1 * s1 - s2).max(0.0).sqrt()
            } else {
                f64::NAN
            };
            let z = if se.is_finite() && se > 0.0 {
                kappa / se
            } else {
                f64::NAN
            };
            let p_val = if z.is_finite() {
                1.0 - normal_cdf(z)
            } else {
                f64::NAN
            };
            if !quiet {
                if const_m {
                    println!("There are {} raters per subject:", mi[0]);
                } else {
                    let mut ms: Vec<f64> = mi.iter().map(|&c| c as f64).collect();
                    ms.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                    let m_min = ms.first().copied().unwrap_or(0.0) as usize;
                    let m_max = ms.last().copied().unwrap_or(0.0) as usize;
                    let m_med = diag_median_sorted(&ms);
                    println!(
                        "There are between {m_min} and {m_max} (median = {m_med:.2}) raters per subject:"
                    );
                }
                println!("        Outcome       Kappa        Z      Prob>Z");
                println!("{}", "-".repeat(48));
                for (j, (_, lbl)) in labels_vec.iter().enumerate() {
                    if const_m && mi[0] >= 2 {
                        let m = mi[0] as f64;
                        let sej = (2.0 / (n as f64 * m * (m - 1.0))).sqrt();
                        let zj = kj[j] / sej;
                        let pj_val = 1.0 - normal_cdf(zj);
                        println!("{lbl:>15}     {:>7.4}   {zj:>6.2}      {pj_val:>6.4}", kj[j]);
                    } else {
                        println!("{lbl:>15}     {:>7.4}   {:>6}      {:>6}", kj[j], ".", ".");
                    }
                }
                println!("{}", "-".repeat(48));
                if z.is_finite() {
                    println!("       combined     {kappa:>7.4}   {z:>6.2}      {p_val:>6.4}");
                } else {
                    println!("       combined     {kappa:>7.4}   {:>6}      {:>6}", ".", ".");
                }
                if !const_m {
                    println!("Note: Number of ratings per subject vary; cannot calculate test");
                    println!("      statistics.");
                }
            }
            self.r_results.clear();
            self.r_results
                .insert("N".to_string(), Cell::Number(n as f64));
            self.r_results
                .insert("kappa".to_string(), Cell::Number(kappa));
            self.r_results.insert(
                "se".to_string(),
                if se.is_finite() {
                    Cell::Number(se)
                } else {
                    Cell::Missing
                },
            );
            self.r_results.insert(
                "z".to_string(),
                if z.is_finite() {
                    Cell::Number(z)
                } else {
                    Cell::Missing
                },
            );
            if p_val.is_finite() {
                self.r_results
                    .insert("p_z".to_string(), Cell::Number(p_val));
            }
        }
        Ok(())
    }

    // =======================================================================
    // 11. tetrachoric — Tetrachoric correlations for binary variables
    // =======================================================================
    pub(super) fn exec_tetrachoric(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut pairwise = false;
        let mut posdef = false;
        let mut edwards = false;
        let mut notable = false;
        let mut matrix_mode = false;
        let mut zeroadjust = false;
        let mut stats_opts: Vec<String> = vec!["rho".to_string()];
        let mut bonferroni = false;
        let mut sidak = false;
        let mut star_level: Option<f64> = None;
        let mut print_level: Option<f64> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "pw" || low == "pairwise" {
                pairwise = true;
            } else if low == "posdef" {
                posdef = true;
            } else if low == "edwards" {
                edwards = true;
            } else if low == "notable" {
                notable = true;
            } else if low == "matrix" {
                matrix_mode = true;
            } else if low == "zeroadjust" {
                zeroadjust = true;
            } else if low == "bonferroni" || low == "bonf" {
                bonferroni = true;
            } else if low == "sidak" || low == "sid" {
                sidak = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stats"]) {
                stats_opts = inner
                    .split_whitespace()
                    .map(|s| s.to_ascii_lowercase())
                    .collect();
            } else if let Some(inner) = parse_paren_option(&opt, &["star"]) {
                star_level = inner.trim().parse::<f64>().ok();
            } else if let Some(inner) = parse_paren_option(&opt, &["print"]) {
                print_level = inner.trim().parse::<f64>().ok();
            } else if parse_paren_option(&opt, &["format"]).is_some() {
                // tolerated formatting option
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (main_no_w, weight_opt) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let (names, data_cols, weight_col): (Vec<String>, Vec<Vec<Option<f64>>>, Vec<f64>) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() < 2 {
                return Err(rc_err(198, "tetrachoric requires at least two variables"));
            }
            let wc = match &weight_opt {
                Some((_, wv)) => Some(ds.column_index(wv)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut nms = Vec::with_capacity(cols.len());
            let mut dcols = Vec::with_capacity(cols.len());
            for &c in &cols {
                nms.push(ds.variables[c].name.clone());
                let vals: Vec<Option<f64>> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .map(|(_, row)| row[c].as_number())
                    .collect();
                dcols.push(vals);
            }
            let wvals: Vec<f64> = ds
                .rows
                .iter()
                .enumerate()
                .filter(|&(r, _)| mask[r])
                .map(|(_, row)| match wc {
                    Some(c) => row[c].as_number().unwrap_or(0.0),
                    None => 1.0,
                })
                .collect();
            (nms, dcols, wvals)
        };
        let p = names.len();
        let nrows = data_cols[0].len();

        let listwise_rows: Vec<bool> = (0..nrows)
            .map(|r| data_cols.iter().all(|c| c[r].is_some()) && weight_col[r] > 0.0)
            .collect();
        let n_listwise: usize = listwise_rows
            .iter()
            .enumerate()
            .filter(|&(_r, &b)| b)
            .map(|(r, _)| weight_col[r].round() as usize)
            .sum();

        let mut rho_mat = vec![vec![1.0_f64; p]; p];
        let mut se_mat = vec![vec![0.0_f64; p]; p];
        let mut p_mat = vec![vec![0.0_f64; p]; p];
        let mut n_mat = vec![vec![n_listwise as f64; p]; p];

        let estimate_pair = |ci: usize, cj: usize| -> (f64, f64, f64, usize) {
            let mut n00 = 0.0_f64;
            let mut n01 = 0.0_f64;
            let mut n10 = 0.0_f64;
            let mut n11 = 0.0_f64;
            for r in 0..nrows {
                if !pairwise && !listwise_rows[r] {
                    continue;
                }
                let w = weight_col[r];
                if w <= 0.0 {
                    continue;
                }
                if let (Some(a), Some(b)) = (data_cols[ci][r], data_cols[cj][r]) {
                    let ab = a != 0.0;
                    let bb = b != 0.0;
                    match (ab, bb) {
                        (false, false) => n00 += w,
                        (false, true) => n01 += w,
                        (true, false) => n10 += w,
                        (true, true) => n11 += w,
                    }
                }
            }
            let n = n00 + n01 + n10 + n11;
            if n == 0.0 {
                return (f64::NAN, f64::NAN, f64::NAN, 0);
            }
            if zeroadjust {
                let n_zeros = [n00, n01, n10, n11].iter().filter(|&&v| v == 0.0).count();
                if n_zeros == 1 {
                    if n00 == 0.0 || n11 == 0.0 { n00 += 0.5; n01 -= 0.5; n10 -= 0.5; n11 += 0.5; }
                    else if n01 == 0.0 || n10 == 0.0 { n00 -= 0.5; n01 += 0.5; n10 += 0.5; n11 -= 0.5; }
                }
            }
            let p1 = (n10 + n11) / n;
            let p2 = (n01 + n11) / n;
            let rho = if edwards {
                let prod_d = (n00 * n11).max(0.5);
                let prod_o = (n01 * n10).max(0.5);
                let alpha = (prod_d / prod_o).powf(std::f64::consts::FRAC_PI_4);
                (alpha - 1.0) / (alpha + 1.0)
            } else if p1 <= 0.0 || p1 >= 1.0 || p2 <= 0.0 || p2 >= 1.0 {
                f64::NAN
            } else {
                let h = normal_inv_cdf(p1);
                let k = normal_inv_cdf(p2);
                let ll = |r: f64| -> f64 {
                    let p11 = diag_bvn_cdf(h, k, r).clamp(1e-15, 1.0 - 1e-15);
                    let p10 = (p1 - p11).max(1e-15);
                    let p01 = (p2 - p11).max(1e-15);
                    let p00 = (1.0 - p1 - p2 + p11).max(1e-15);
                    n11 * p11.ln() + n10 * p10.ln() + n01 * p01.ln() + n00 * p00.ln()
                };
                // Golden-section search on (-0.9999, 0.9999)
                let phi = (5.0_f64.sqrt() - 1.0) / 2.0;
                let mut a = -0.9999_f64;
                let mut b = 0.9999_f64;
                let mut c = b - phi * (b - a);
                let mut d = a + phi * (b - a);
                let mut fc = ll(c);
                let mut fd = ll(d);
                for _ in 0..70 {
                    if (b - a).abs() < 1e-8 {
                        break;
                    }
                    if fc < fd {
                        a = c;
                        c = d;
                        fc = fd;
                        d = a + phi * (b - a);
                        fd = ll(d);
                    } else {
                        b = d;
                        d = c;
                        fd = fc;
                        c = b - phi * (b - a);
                        fc = ll(c);
                    }
                }
                0.5 * (a + b)
            };
            // Asymptotic SE: Edwards & Edwards (1984) formula or bivariate normal Fisher info
            let se = if edwards {
                if n00 > 0.0 && n01 > 0.0 && n10 > 0.0 && n11 > 0.0 {
                    let alpha = (n00 * n11 / (n01 * n10)).powf(std::f64::consts::FRAC_PI_4);
                    let fac = std::f64::consts::PI * alpha / (2.0 * (1.0 + alpha) * (1.0 + alpha));
                    let var = fac * fac * (1.0 / n00 + 1.0 / n01 + 1.0 / n10 + 1.0 / n11);
                    var.sqrt()
                } else {
                    f64::NAN
                }
            } else if rho.is_finite() && p1 > 0.0 && p1 < 1.0 && p2 > 0.0 && p2 < 1.0 {
                let h = normal_inv_cdf(p1);
                let k = normal_inv_cdf(p2);
                let omr2 = (1.0 - rho * rho).max(1e-12);
                let phi2 = (-(h * h - 2.0 * rho * h * k + k * k) / (2.0 * omr2)).exp()
                    / (2.0 * std::f64::consts::PI * omr2.sqrt());
                let p11 = diag_bvn_cdf(h, k, rho).clamp(1e-15, 1.0 - 1e-15);
                let p10 = (p1 - p11).max(1e-15);
                let p01 = (p2 - p11).max(1e-15);
                let p00 = (1.0 - p1 - p2 + p11).max(1e-15);
                let info = n * phi2 * phi2 * (1.0 / p11 + 1.0 / p10 + 1.0 / p01 + 1.0 / p00);
                if info > 0.0 {
                    (1.0 / info).sqrt()
                } else {
                    f64::NAN
                }
            } else {
                f64::NAN
            };
            let (_, p_two) = diag_fisher_exact(n11, n10, n01, n00);
            (rho, se, p_two, n as usize)
        };

        for i in 0..p {
            for j in 0..i {
                let (rho, se, pv, nij) = estimate_pair(i, j);
                rho_mat[i][j] = rho;
                rho_mat[j][i] = rho;
                se_mat[i][j] = se;
                se_mat[j][i] = se;
                p_mat[i][j] = pv;
                p_mat[j][i] = pv;
                n_mat[i][j] = nij as f64;
                n_mat[j][i] = nij as f64;
            }
        }
        if bonferroni {
            let m = (p * (p - 1) / 2) as f64;
            for (i, row) in p_mat.iter_mut().enumerate() {
                for (j, cell) in row.iter_mut().enumerate() {
                    if i != j {
                        *cell = (*cell * m).min(1.0);
                    }
                }
            }
        } else if sidak {
            let m = (p * (p - 1) / 2) as f64;
            for (i, row) in p_mat.iter_mut().enumerate() {
                for (j, cell) in row.iter_mut().enumerate() {
                    if i != j {
                        *cell = (1.0 - (1.0 - *cell).powf(m)).clamp(0.0, 1.0);
                    }
                }
            }
        }
        let mut nneg_count = 0usize;
        let mut max_diff = 0.0_f64;
        if posdef {
            let orig_rho = rho_mat.clone();
            let (mut evals, evecs) = jacobi_eigen_symmetric(&rho_mat);
            for ev in &mut evals {
                if *ev < -1e-12 {
                    nneg_count += 1;
                    *ev = 0.0;
                } else if *ev < 0.0 {
                    *ev = 0.0;
                }
            }
            if nneg_count > 0 {
                let mut adj = vec![vec![0.0; p]; p];
                for i in 0..p {
                    for j in 0..p {
                        let mut s = 0.0;
                        for k in 0..p {
                            s += evecs[i][k] * evals[k] * evecs[j][k];
                        }
                        adj[i][j] = s;
                    }
                }
                for i in 0..p {
                    let di = adj[i][i].sqrt().max(1e-12);
                    for j in 0..p {
                        let dj = adj[j][j].sqrt().max(1e-12);
                        rho_mat[i][j] = adj[i][j] / (di * dj);
                        max_diff = max_diff.max((rho_mat[i][j] - orig_rho[i][j]).abs());
                    }
                }
            }
        }

        if !quiet && !notable {
            if p == 2 && !matrix_mode && !pairwise {
                println!("Number of obs = {}", coef_table::fmt_int_commas(n_listwise));
                println!("Tetrachoric rho = {:>7.4}", rho_mat[1][0]);
                println!("Std error       = {:>7.4}", se_mat[1][0]);
                println!();
                println!("Test of Ho: {} and {} are independent", names[0], names[1]);
                println!("2-sided exact P = {:>7.4}", p_mat[1][0]);
            } else {
                if posdef && nneg_count > 0 {
                    println!("correlation matrix is not positive semidefinite;");
                    println!("it has {nneg_count} negative eigenvalues");
                    println!("maxdiff(corr,adj-corr) = {max_diff:.4}");
                }
                if !pairwise {
                    println!("(obs={n_listwise})");
                }
                println!();
                print!("{:>13}", "");
                for nm in &names {
                    print!("  {nm:>8}");
                }
                println!();
                println!("{}", "-".repeat(13 + p * 10));
                for i in 0..p {
                    for st in &stats_opts {
                        let row_lbl = if st == "rho" { names[i].as_str() } else { "" };
                        print!("{row_lbl:>12}  ");
                        for j in 0..=i {
                            match st.as_str() {
                                "se" => {
                                    if i == j {
                                        print!("          ");
                                    } else {
                                        print!("   {:>7.4}", se_mat[i][j]);
                                    }
                                }
                                "p" => {
                                    if i == j {
                                        print!("          ");
                                    } else {
                                        print!("   {:>7.4}", p_mat[i][j]);
                                    }
                                }
                                "obs" => print!("   {:>7.0}", n_mat[i][j]),
                                _ => {
                                    if i != j {
                                        if let Some(pl) = print_level {
                                            if p_mat[i][j] > pl {
                                                print!("          ");
                                                continue;
                                            }
                                        }
                                    }
                                    let star = if i != j {
                                        star_level.filter(|&sl| p_mat[i][j] <= sl).map(|_| "*").unwrap_or(" ")
                                    } else {
                                        " "
                                    };
                                    print!("   {:>6.4}{star}", rho_mat[i][j]);
                                }
                            }
                        }
                        println!();
                    }
                }
            }
        }

        let flatten = |m: &[Vec<f64>]| -> StataMatrix {
            let mut d = Vec::with_capacity(p * p);
            for r in m {
                d.extend_from_slice(r);
            }
            let mut sm = StataMatrix::new(p, p, d);
            sm.row_names = names.clone();
            sm.col_names = names.clone();
            sm
        };
        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n_listwise as f64));
        self.r_results
            .insert("rho".to_string(), Cell::Number(rho_mat[1][0]));
        self.r_results
            .insert("se_rho".to_string(), Cell::Number(se_mat[1][0]));
        self.r_results
            .insert("p".to_string(), Cell::Number(p_mat[1][0]));
        if posdef {
            self.r_results
                .insert("nneg".to_string(), Cell::Number(nneg_count as f64));
        }
        self.r_results.insert(
            "method".to_string(),
            Cell::String(if edwards { "edwards" } else { "bivariate normal" }.to_string()),
        );
        self.r_matrices.clear();
        self.r_matrices
            .insert("Rho".to_string(), flatten(&rho_mat));
        self.r_matrices
            .insert("Se_Rho".to_string(), flatten(&se_mat));
        self.r_matrices.insert("SE".to_string(), flatten(&se_mat));
        self.r_matrices.insert("P".to_string(), flatten(&p_mat));
        self.r_matrices
            .insert("Nobs".to_string(), flatten(&n_mat));
        self.r_matrices.insert("N".to_string(), flatten(&n_mat));
        Ok(())
    }

    // =======================================================================
    // 12. orthog — Modified Gram-Schmidt orthogonalization
    // =======================================================================
    pub(super) fn exec_orthog(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_names: Option<Vec<String>> = None;
        let mut mat_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_names = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["matrix"]) {
                mat_name = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let (orig_names, row_indices, x_cols, nrows_total): (
            Vec<String>,
            Vec<usize>,
            Vec<Vec<f64>>,
            usize,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.is_empty() {
                return Err(rc_err(198, "orthog requires at least one variable"));
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut r_idx = Vec::new();
            let mut data = vec![Vec::<f64>::new(); cols.len()];
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let mut ok = true;
                for &c in &cols {
                    if ds.rows[r][c].as_number().is_none() {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    r_idx.push(r);
                    for (j, &c) in cols.iter().enumerate() {
                        data[j].push(ds.rows[r][c].as_number().unwrap());
                    }
                }
            }
            let nms = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            (nms, r_idx, data, ds.row_count())
        };
        let k = orig_names.len();
        let n = row_indices.len();
        if n == 0 {
            return Err(rc_err(2000, "no observations"));
        }

        let new_names: Vec<String> = match gen_names {
            Some(ns) => {
                if ns.len() != k {
                    return Err(rc_err(
                        198,
                        format!("generate() requires {k} variable names"),
                    ));
                }
                ns
            }
            None => (1..=k).map(|i| format!("_orth{i}")).collect(),
        };

        // Modified Gram-Schmidt with trailing constant column (scaled so q'q = N)
        let nf = n as f64;
        let p1 = k + 1;
        let mut q: Vec<Vec<f64>> = Vec::with_capacity(p1);
        for col in &x_cols {
            q.push(col.clone());
        }
        q.push(vec![1.0; n]);
        let mut r_mat = vec![vec![0.0_f64; p1]; p1];

        // Stata orders orthogonalization as constant first (centered), then x_1..x_k,
        // while storing _cons in the LAST row/col of R so `b = e(b) * inv(R)'` holds.
        let mut q_ord: Vec<Vec<f64>> = Vec::with_capacity(p1);
        q_ord.push(vec![1.0; n]);
        for col in &x_cols {
            q_ord.push(col.clone());
        }
        let mut r_ord = vec![vec![0.0_f64; p1]; p1];
        for j in 0..p1 {
            for i in 0..j {
                let dot: f64 = q_ord[i]
                    .iter()
                    .zip(q_ord[j].iter())
                    .map(|(&a, &b)| a * b)
                    .sum::<f64>()
                    / nf;
                r_ord[i][j] = dot;
                let qi = q_ord[i].clone();
                for t in 0..n {
                    q_ord[j][t] -= dot * qi[t];
                }
            }
            let norm = (q_ord[j].iter().map(|&a| a * a).sum::<f64>() / nf).sqrt();
            r_ord[j][j] = norm;
            if norm > 0.0 {
                for val in q_ord[j].iter_mut().take(n) {
                    *val /= norm;
                }
            }
        }
        // Permute index order [1, 2, ..., k, 0] -> [0, 1, ..., k-1, k]
        let perm = |idx: usize| -> usize {
            if idx == k {
                0
            } else {
                idx + 1
            }
        };
        for i in 0..p1 {
            for j in 0..p1 {
                r_mat[i][j] = r_ord[perm(i)][perm(j)];
            }
        }
        q[..k].clone_from_slice(&q_ord[1..=k]);
        let _ = quiet;

        {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            for (j, nm) in new_names.iter().enumerate() {
                let mut col_vals = vec![Cell::Missing; nrows_total];
                for (pos, &r) in row_indices.iter().enumerate() {
                    col_vals[r] = Cell::Number(q[j][pos]);
                }
                diag_set_or_add_var(
                    ds,
                    nm,
                    VariableType::Double,
                    col_vals,
                    Some("%9.0g"),
                    Some(&format!("orthogonalized {}", orig_names[j])),
                    false,
                )?;
            }
        }

        let mut flat = Vec::with_capacity(p1 * p1);
        for row in &r_mat {
            flat.extend_from_slice(row);
        }
        let mut sm = StataMatrix::new(p1, p1, flat);
        let mut cnames = orig_names;
        cnames.push("_cons".to_string());
        let mut rnames = new_names;
        rnames.push("_cons".to_string());
        sm.col_names = cnames;
        sm.row_names = rnames;

        if let Some(mname) = mat_name {
            self.matrices.insert(mname, sm.clone());
        }
        self.r_matrices.clear();
        self.r_matrices.insert("R".to_string(), sm);
        Ok(())
    }

    // =======================================================================
    // 13. makespline — B-spline, piecewise, linear, and RCS basis generation
    // =======================================================================
    pub(super) fn exec_makespline(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (basis_raw, after_basis) = split_word(rest.trim());
        let basis_kind = basis_raw.to_ascii_lowercase();
        if !matches!(
            basis_kind.as_str(),
            "bspline" | "piecewise" | "rcs" | "linear"
        ) {
            return Err(rc_err(
                198,
                format!("unknown makespline basis: {basis_raw}"),
            ));
        }

        let (main, options) = split_comma(after_basis);
        let mut n_knots_opt: Option<usize> = None;
        let mut knots_list_per_var: Option<Vec<Vec<f64>>> = None;
        let mut order: usize = if basis_kind == "linear" { 1 } else { 3 };
        let mut basis_opt: Option<Vec<String>> = None;
        let mut rescale_opt: Option<Vec<String>> = None;
        let mut replace = false;
        let mut use_float = false;
        let mut bsepsilon = 0.01_f64;
        let mut uniform_knots = false;
        let mut norescale = basis_kind == "linear";
        let mut is_local = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if low == "float" {
                use_float = true;
            } else if low == "uniformknots" {
                uniform_knots = true;
            } else if low == "norescalevars" {
                norescale = true;
            } else if low == "local" {
                is_local = true;
            } else if low == "harrell" {
                // recognized
            } else if let Some(inner) = parse_paren_option(&opt, &["knots"]) {
                n_knots_opt = Some(
                    inner
                        .trim()
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid knots({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["knotslist"]) {
                let groups: Result<Vec<Vec<f64>>, String> = inner
                    .split('\\')
                    .map(|g| diag_parse_numlist(g.trim()))
                    .collect();
                knots_list_per_var = Some(groups?);
            } else if let Some(inner) = parse_paren_option(&opt, &["order"]) {
                order = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid order({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["basis"]) {
                basis_opt = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["rescale"]) {
                rescale_opt = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["bsepsilon"]) {
                bsepsilon = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid bsepsilon({inner})")))?;
            } else if parse_paren_option(&opt, &["distinct"]).is_some() {
                // recognized
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let _ = quiet;

        let (var_str, qualifiers) = split_qualifiers(main)?;
        let ds_info: Vec<(String, Vec<Option<f64>>)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.is_empty() {
                return Err(rc_err(198, "makespline requires at least one variable"));
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut out = Vec::with_capacity(cols.len());
            for &c in &cols {
                let vals: Vec<Option<f64>> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .map(|(r, row)| if mask[r] { row[c].as_number() } else { None })
                    .collect();
                out.push((ds.variables[c].name.clone(), vals));
            }
            out
        };

        let n_vars = ds_info.len();
        let default_stub = match basis_kind.as_str() {
            "bspline" => "_bsp",
            "rcs" => "_rcs",
            _ => "_sp",
        };
        let storage_type = if use_float {
            VariableType::Float
        } else {
            VariableType::Double
        };
        let mut all_new_vars: Vec<(String, Vec<Cell>, String)> = Vec::new();
        let mut basisnames_per_var: Vec<Vec<String>> = Vec::with_capacity(n_vars);
        let mut reg_exprs: Vec<String> = Vec::with_capacity(n_vars);
        let mut minmax_rows: Vec<(String, f64, f64)> = Vec::with_capacity(n_vars);
        let mut knots_rows: Vec<(String, Vec<f64>)> = Vec::with_capacity(n_vars);
        let mut last_n_knots: usize = 0;

        for (vi, (vname, col_opt)) in ds_info.iter().enumerate() {
            let mut sorted: Vec<f64> = col_opt.iter().filter_map(|&v| v).collect();
            sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            if sorted.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let xmin = sorted[0];
            let xmax = sorted[sorted.len() - 1];
            let range = (xmax - xmin).max(1e-12);
            let var_kl = knots_list_per_var
                .as_ref()
                .and_then(|gs| gs.get(vi).or_else(|| gs.first()));
            let n_int = var_kl
                .map(|k| k.len())
                .unwrap_or_else(|| n_knots_opt.unwrap_or(if basis_kind == "rcs" { 5 } else { 1 }));

            let interior_knots: Vec<f64> = if let Some(kl) = var_kl {
                kl.clone()
            } else if uniform_knots {
                (1..=n_int)
                    .map(|j| xmin + range * (j as f64) / ((n_int + 1) as f64))
                    .collect()
            } else if basis_kind == "rcs" && n_int == 5 {
                [5.0, 27.5, 50.0, 72.5, 95.0]
                    .iter()
                    .map(|&p| diag_sorted_percentile(&sorted, p))
                    .collect()
            } else if basis_kind == "rcs" && n_int == 3 {
                [10.0, 50.0, 90.0]
                    .iter()
                    .map(|&p| diag_sorted_percentile(&sorted, p))
                    .collect()
            } else {
                (1..=n_int)
                    .map(|j| diag_sorted_percentile(&sorted, 100.0 * j as f64 / (n_int + 1) as f64))
                    .collect()
            };

            last_n_knots = interior_knots.len();
            minmax_rows.push((vname.clone(), xmin, xmax));
            knots_rows.push((vname.clone(), interior_knots.clone()));

            let rescale_var_name = |idx: usize| -> String {
                match &rescale_opt {
                    Some(rs) if rs.len() == n_vars => rs[idx].clone(),
                    Some(rs) if rs.len() == 1 => {
                        if n_vars == 1 {
                            rs[0].clone()
                        } else {
                            format!("{}_{}", rs[0], idx + 1)
                        }
                    }
                    _ => {
                        if basis_kind == "rcs" {
                            format!("_rs_rcs_{}", idx + 1)
                        } else {
                            format!("_rs_sp_{}", idx + 1)
                        }
                    }
                }
            };

            let mut rs_var_for_reg: Option<String> = None;
            let (n_terms, basis_vals, label_prefix): (usize, Vec<Vec<Cell>>, &str) =
                match basis_kind.as_str() {
                    "bspline" => {
                        let p = order;
                        let lo = xmin - bsepsilon * range;
                        let hi = xmax + bsepsilon * range;
                        let mut full_knots = Vec::with_capacity(2 * (p + 1) + interior_knots.len());
                        for _ in 0..=p {
                            full_knots.push(lo);
                        }
                        for &kv in &interior_knots {
                            full_knots.push(kv);
                        }
                        for _ in 0..=p {
                            full_knots.push(hi);
                        }
                        let nb = interior_knots.len() + p + 1;
                        let mut cols_out = vec![vec![Cell::Missing; col_opt.len()]; nb];
                        for (r, &xo) in col_opt.iter().enumerate() {
                            if let Some(x) = xo {
                                let b = diag_bspline_eval(x, &full_knots, p, nb);
                                for j in 0..nb {
                                    cols_out[j][r] = Cell::Number(b[j]);
                                }
                            }
                        }
                        (nb, cols_out, "B-spline basis term")
                    }
                    "rcs" => {
                        let nb = interior_knots.len().saturating_sub(1).max(1);
                        let scale = |x: f64| if norescale { x } else { (x - xmin) / range };
                        if rescale_opt.is_some() && !norescale {
                            let rsn = rescale_var_name(vi);
                            let rs_vals: Vec<Cell> = col_opt
                                .iter()
                                .map(|&xo| match xo {
                                    Some(x) => Cell::Number(scale(x)),
                                    None => Cell::Missing,
                                })
                                .collect();
                            all_new_vars.push((
                                rsn,
                                rs_vals,
                                format!("{vname} rescaled to [0,1]"),
                            ));
                        }
                        let mut cols_out = vec![vec![Cell::Missing; col_opt.len()]; nb];
                        for (r, &xo) in col_opt.iter().enumerate() {
                            if let Some(x) = xo {
                                let t = diag_rcs_terms(x, &interior_knots);
                                for j in 0..nb.min(t.len()) {
                                    cols_out[j][r] = Cell::Number(t[j]);
                                }
                            }
                        }
                        (nb, cols_out, "Restricted cubic spline term")
                    }
                    "linear" => {
                        // Linear spline: drop the redundant un-truncated 1st term; keep
                        // only the truncated hinges (x - k_j)_+ for each knot.
                        let nb = interior_knots.len();
                        let mut cols_out = vec![vec![Cell::Missing; col_opt.len()]; nb];
                        for (r, &xo) in col_opt.iter().enumerate() {
                            if let Some(x) = xo {
                                if is_local && !interior_knots.is_empty() {
                                    for (ki, &kv) in interior_knots.iter().enumerate() {
                                        let v = if ki == 0 {
                                            x.min(kv)
                                        } else {
                                            x.min(kv).max(interior_knots[ki - 1])
                                                - interior_knots[ki - 1]
                                        };
                                        cols_out[ki][r] = Cell::Number(v);
                                    }
                                } else {
                                    for (ki, &kv) in interior_knots.iter().enumerate() {
                                        cols_out[ki][r] = Cell::Number((x - kv).max(0.0));
                                    }
                                }
                            }
                        }
                        (nb, cols_out, "Piecewise polynomial basis term")
                    }
                    _ => {
                        // piecewise polynomial spline
                        let p = order;
                        let scale = |x: f64| if norescale { x } else { (x - xmin) / range };
                        let sc_knots: Vec<f64> =
                            interior_knots.iter().map(|&k| scale(k)).collect();
                        if !norescale && !is_local {
                            let rsn = rescale_var_name(vi);
                            let rs_vals: Vec<Cell> = col_opt
                                .iter()
                                .map(|&xo| match xo {
                                    Some(x) => Cell::Number(scale(x)),
                                    None => Cell::Missing,
                                })
                                .collect();
                            all_new_vars.push((
                                rsn.clone(),
                                rs_vals,
                                format!("{vname} rescaled to [0,1]"),
                            ));
                            rs_var_for_reg = Some(rsn);
                        }
                        if is_local && !sc_knots.is_empty() {
                            let nb = sc_knots.len() + 1;
                            let mut cols_out = vec![vec![Cell::Missing; col_opt.len()]; nb];
                            for (r, &xo) in col_opt.iter().enumerate() {
                                if let Some(x) = xo {
                                    let xs = scale(x);
                                    cols_out[0][r] = Cell::Number(xs.min(sc_knots[0]));
                                    for ki in 1..sc_knots.len() {
                                        cols_out[ki][r] = Cell::Number(
                                            xs.min(sc_knots[ki]).max(sc_knots[ki - 1])
                                                - sc_knots[ki - 1],
                                        );
                                    }
                                    let kl = *sc_knots.last().unwrap();
                                    cols_out[nb - 1][r] = Cell::Number(xs.max(kl) - kl);
                                }
                            }
                            (nb, cols_out, "Piecewise polynomial basis term")
                        } else {
                            let nb = sc_knots.len();
                            let mut cols_out = vec![vec![Cell::Missing; col_opt.len()]; nb];
                            for (r, &xo) in col_opt.iter().enumerate() {
                                if let Some(x) = xo {
                                    let xs = scale(x);
                                    for (ki, &kv) in sc_knots.iter().enumerate() {
                                        let diff = (xs - kv).max(0.0);
                                        cols_out[ki][r] = Cell::Number(diff.powi(p as i32));
                                    }
                                }
                            }
                            (nb, cols_out, "Piecewise polynomial basis term")
                        }
                    }
                };

            let explicit_all = matches!(&basis_opt, Some(bs) if bs.len() == n_vars * n_terms);
            let stub = match &basis_opt {
                Some(bs) if bs.len() == 1 => bs[0].as_str(),
                _ => default_stub,
            };
            let mut this_var_names: Vec<String> = Vec::with_capacity(n_terms);
            for (j, vals) in basis_vals.into_iter().enumerate() {
                let nm = if explicit_all {
                    basis_opt.as_ref().unwrap()[vi * n_terms + j].clone()
                } else {
                    format!("{stub}_{}_{}", vi + 1, j + 1)
                };
                let lbl = format!("{label_prefix} {} for {vname}", j + 1);
                this_var_names.push(nm.clone());
                all_new_vars.push((nm, vals, lbl));
            }
            let reg_expr = match basis_kind.as_str() {
                "piecewise" if !is_local => {
                    let base_var = rs_var_for_reg.as_deref().unwrap_or(vname.as_str());
                    let poly = (0..order)
                        .map(|_| format!("c.{base_var}"))
                        .collect::<Vec<_>>()
                        .join("##");
                    if this_var_names.is_empty() {
                        format!("c.({poly})")
                    } else {
                        format!("c.({poly} {})", this_var_names.join(" "))
                    }
                }
                "linear" if !is_local => {
                    if this_var_names.is_empty() {
                        format!("c.{vname}")
                    } else {
                        format!("c.(c.{vname} {})", this_var_names.join(" "))
                    }
                }
                _ => format!("c.({})", this_var_names.join(" ")),
            };
            reg_exprs.push(reg_expr);
            basisnames_per_var.push(this_var_names);
        }

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for (nm, vals, lbl) in all_new_vars {
            diag_set_or_add_var(
                ds,
                &nm,
                storage_type,
                vals,
                Some("%10.0g"),
                Some(&lbl),
                replace,
            )?;
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("N_knots".to_string(), Cell::Number(last_n_knots as f64));
        self.r_results.insert(
            "local".to_string(),
            Cell::Number(if is_local { 1.0 } else { 0.0 }),
        );
        if basis_kind == "bspline" {
            self.r_results
                .insert("bsepsilon".to_string(), Cell::Number(bsepsilon));
        }
        self.r_results
            .insert("basis".to_string(), Cell::String(basis_kind));
        self.r_results
            .insert("regressors".to_string(), Cell::String(reg_exprs.join("##")));
        for (vi, bnames) in basisnames_per_var.iter().enumerate() {
            self.r_results.insert(
                format!("basisnames{}", vi + 1),
                Cell::String(bnames.join(" ")),
            );
        }

        let mut mm_flat = Vec::with_capacity(n_vars * 2);
        let mut mm_rnames = Vec::with_capacity(n_vars);
        for (vn, mn, mx) in &minmax_rows {
            mm_rnames.push(vn.clone());
            mm_flat.push(*mn);
            mm_flat.push(*mx);
        }
        let mut mm_mat = StataMatrix::new(n_vars, 2, mm_flat);
        mm_mat.row_names = mm_rnames.clone();
        mm_mat.col_names = vec!["min".to_string(), "max".to_string()];
        self.r_matrices.insert("minmax".to_string(), mm_mat);

        if let Some((_, first_k)) = knots_rows.first() {
            let nk = first_k.len();
            if nk > 0 && knots_rows.iter().all(|(_, kr)| kr.len() == nk) {
                let mut k_flat = Vec::with_capacity(n_vars * nk);
                for (_, kr) in &knots_rows {
                    k_flat.extend_from_slice(kr);
                }
                let mut k_mat = StataMatrix::new(n_vars, nk, k_flat);
                k_mat.row_names = mm_rnames;
                k_mat.col_names = (1..=nk).map(|j| format!("k{j}")).collect();
                self.r_matrices.insert("knots".to_string(), k_mat);
            }
        }
        Ok(())
    }

    // =======================================================================
    // 14. mkspline — Linear and restricted cubic splines
    // =======================================================================
    pub(super) fn exec_mkspline(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut marginal = false;
        let mut pctile = false;
        let mut cubic = false;
        let mut nknots: Option<usize> = None;
        let mut knots_explicit: Option<Vec<f64>> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "marginal" {
                marginal = true;
            } else if low == "pctile" {
                pctile = true;
            } else if low == "cubic" {
                cubic = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["nknots"]) {
                nknots = Some(
                    inner
                        .trim()
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid nknots({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["knots"]) {
                knots_explicit = Some(diag_parse_numlist(&inner)?);
            } else if low == "displayknots" {
                // tolerated
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let (lhs, rhs_full) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "mkspline requires '='"))?;
        let (oldvar_str, qualifiers) = split_qualifiers(rhs_full)?;
        let oldvar = oldvar_str.trim().to_string();
        let lhs_tokens: Vec<&str> = lhs.split_whitespace().collect();
        if lhs_tokens.is_empty() {
            return Err(rc_err(198, "mkspline requires new variable specification"));
        }

        let x_opt: Vec<Option<f64>> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(&oldvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            ds.rows
                .iter()
                .enumerate()
                .map(|(r, row)| if mask[r] { row[col].as_number() } else { None })
                .collect()
        };
        let mut sorted: Vec<f64> = x_opt.iter().filter_map(|&v| v).collect();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        if sorted.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        if cubic {
            let stub = lhs_tokens[0];
            let knots = if let Some(k) = knots_explicit {
                k
            } else {
                let nk = nknots.unwrap_or(5);
                let pcts: Vec<f64> = match nk {
                    3 => vec![10.0, 50.0, 90.0],
                    4 => vec![5.0, 35.0, 65.0, 95.0],
                    5 => vec![5.0, 27.5, 50.0, 72.5, 95.0],
                    6 => vec![5.0, 23.0, 41.0, 59.0, 77.0, 95.0],
                    _ => vec![2.5, 18.33, 34.17, 50.0, 65.83, 81.67, 97.5],
                };
                pcts.into_iter()
                    .map(|p| diag_sorted_percentile(&sorted, p))
                    .collect()
            };
            let nb = knots.len().saturating_sub(1).max(1);
            let mut cols_out = vec![vec![Cell::Missing; x_opt.len()]; nb];
            for (r, &xo) in x_opt.iter().enumerate() {
                if let Some(x) = xo {
                    let terms = diag_rcs_terms(x, &knots);
                    for j in 0..nb.min(terms.len()) {
                        cols_out[j][r] = Cell::Number(terms[j]);
                    }
                }
            }
            let ds = self.dataset.as_mut().unwrap();
            for (j, vals) in cols_out.into_iter().enumerate() {
                let nm = format!("{stub}{}", j + 1);
                diag_set_or_add_var(ds, &nm, VariableType::Double, vals, None, None, false)?;
            }
            return Ok(());
        }

        // Syntax 2: `stub # = oldvar` vs Syntax 1: `v1 k1 v2 k2 v3 = oldvar`
        let (newvars, knots): (Vec<String>, Vec<f64>) = if lhs_tokens.len() == 2 {
            let stub = lhs_tokens[0];
            let n_segs: usize = lhs_tokens[1]
                .parse()
                .map_err(|_| rc_err(198, "invalid number of spline segments"))?;
            if n_segs < 2 {
                return Err(rc_err(198, "mkspline requires at least 2 segments"));
            }
            let nvs = (1..=n_segs).map(|i| format!("{stub}{i}")).collect();
            let ks: Vec<f64> = if pctile {
                (1..n_segs)
                    .map(|i| diag_sorted_percentile(&sorted, 100.0 * i as f64 / n_segs as f64))
                    .collect()
            } else {
                let mn = sorted[0];
                let mx = sorted[sorted.len() - 1];
                (1..n_segs)
                    .map(|i| mn + (mx - mn) * i as f64 / n_segs as f64)
                    .collect()
            };
            (nvs, ks)
        } else {
            if lhs_tokens.len() % 2 != 1 {
                return Err(rc_err(198, "invalid mkspline specification"));
            }
            let mut nvs = Vec::new();
            let mut ks = Vec::new();
            for (i, tok) in lhs_tokens.iter().enumerate() {
                if i % 2 == 0 {
                    nvs.push((*tok).to_string());
                } else {
                    let kv: f64 = tok
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid knot value: {tok}")))?;
                    ks.push(kv);
                }
            }
            (nvs, ks)
        };

        let m = newvars.len();
        let mut cols_out = vec![vec![Cell::Missing; x_opt.len()]; m];
        for (r, &xo) in x_opt.iter().enumerate() {
            if let Some(x) = xo {
                if marginal {
                    cols_out[0][r] = Cell::Number(x);
                    for j in 1..m {
                        cols_out[j][r] = Cell::Number((x - knots[j - 1]).max(0.0));
                    }
                } else {
                    cols_out[0][r] = Cell::Number(x.min(knots[0]));
                    for j in 1..(m - 1) {
                        cols_out[j][r] =
                            Cell::Number((x - knots[j - 1]).min(knots[j] - knots[j - 1]).max(0.0));
                    }
                    cols_out[m - 1][r] = Cell::Number((x - knots[m - 2]).max(0.0));
                }
            }
        }
        let ds = self.dataset.as_mut().unwrap();
        for (nm, vals) in newvars.into_iter().zip(cols_out) {
            diag_set_or_add_var(ds, &nm, VariableType::Float, vals, None, None, false)?;
        }
        Ok(())
    }

    // =======================================================================
    // 15. linktest — Specification link test for single-equation models
    // =======================================================================
    pub(super) fn exec_linktest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let depvar = reg.depvar_name.clone();
        let cmd = match reg.kind {
            ModelKind::Ols | ModelKind::Areg => "regress",
            ModelKind::Logit => "logit",
            ModelKind::Probit => "probit",
            ModelKind::Cloglog => "cloglog",
            ModelKind::Poisson => "poisson",
            ModelKind::Nbreg => "nbreg",
            ModelKind::Tobit => "tobit",
            ModelKind::Ologit => "ologit",
            ModelKind::Oprobit => "oprobit",
            _ => {
                return Err(rc_err(
                    321,
                    "linktest not supported for this estimation command",
                ))
            }
        };

        let (hat_vals, hatsq_vals, est_mask) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
                self.selected_mask(ds, &qualifiers)?
            } else {
                reg.sample_mask.clone()
            };
            let mut h = vec![Cell::Missing; ds.row_count()];
            let mut h2 = vec![Cell::Missing; ds.row_count()];
            for r in 0..ds.row_count() {
                if let Some(xb) = reg.predict_xb(ds, r) {
                    if xb.is_finite() {
                        // Stata's linktest.ado stores _hat and _hatsq as float32.
                        let hf = xb as f32;
                        let h2f = hf * hf;
                        h[r] = Cell::Number(hf as f64);
                        h2[r] = Cell::Number(h2f as f64);
                    }
                }
            }
            (h, h2, mask)
        };
        {
            let ds = self.dataset.as_mut().unwrap();
            diag_set_or_add_var(ds, "_hat", VariableType::Float, hat_vals, None, None, true)?;
            diag_set_or_add_var(ds, "_hatsq", VariableType::Float, hatsq_vals, None, None, true)?;
        }

        // Save/restore e_sample restriction via temporary marker variable so refit matches e(sample)
        let saved_by = self.active_by_rows.take();
        self.active_by_rows = Some(est_mask);
        let cmdline = if opts.trim().is_empty() {
            format!("{cmd} {depvar} _hat _hatsq")
        } else {
            format!("{cmd} {depvar} _hat _hatsq, {}", opts.trim())
        };
        let res = self.exec_command_inner(&cmdline, quiet);
        self.active_by_rows = saved_by;
        res?;
        Ok(())
    }

    // =======================================================================
    // 16. lroc — ROC curve area after binary estimation
    // =======================================================================
    fn diag_beta_probs(
        ds: &Dataset,
        mat: &StataMatrix,
        depvar: &str,
        mask: &[bool],
    ) -> Result<(Vec<f64>, Vec<f64>, String), String> {
        let dc = ds.column_index(depvar)?;
        let dep_name = ds.variables[dc].name.clone();
        let coefs: Vec<(Option<usize>, f64)> = mat
            .col_names
            .iter()
            .enumerate()
            .map(|(j, nm)| {
                let v = mat.data.get(j).copied().unwrap_or(0.0);
                if nm == "_cons" {
                    (None, v)
                } else {
                    (ds.column_index(nm).ok(), v)
                }
            })
            .collect();
        // Verify every non-_cons column matched a variable
        for (j, nm) in mat.col_names.iter().enumerate() {
            if nm != "_cons" && coefs[j].0.is_none() {
                return Err(rc_err(111, format!("variable {nm} not found")));
            }
        }
        let mut ps = Vec::new();
        let mut ns = Vec::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel { continue; }
            let Some(y) = ds.rows[r][dc].as_number() else { continue };
            let mut eta = 0.0_f64;
            let mut ok = true;
            for &(col_opt, b) in &coefs {
                match col_opt {
                    None => eta += b,
                    Some(c) => match ds.rows[r][c].as_number() {
                        Some(xv) => eta += b * xv,
                        None => { ok = false; break; }
                    },
                }
            }
            if !ok { continue; }
            let p = 1.0 / (1.0 + (-eta).exp());
            if y != 0.0 { ps.push(p); } else { ns.push(p); }
        }
        Ok((ps, ns, dep_name))
    }

    pub(super) fn exec_lroc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let mut nograph = false;
        let mut all_obs = false;
        let mut beta_mat: Option<String> = None;
        let mut title_opt: Option<String> = None;
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if low == "nograph" {
                nograph = true;
            } else if low == "all" {
                all_obs = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["beta"]) {
                beta_mat = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["title", "ti"]) {
                title_opt = Some(strip_quotes(inner.trim()).to_string());
            }
        }
        let saving = diag_parse_saving(opts);
        let (var_str, qualifiers) = split_qualifiers(main)?;

        let (pos, neg, depvar, model_lbl): (Vec<f64>, Vec<f64>, String, &'static str) =
            if let Some(mname) = beta_mat {
                let mat = self
                    .matrices
                    .get(&mname)
                    .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?
                    .clone();
                let dname = var_str.trim();
                if dname.is_empty() {
                    return Err(rc_err(198, "lroc, beta() requires a dependent variable"));
                }
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let (ps, ns, dn) = Self::diag_beta_probs(ds, &mat, dname, &mask)?;
                (ps, ns, dn, "Logistic")
            } else {
                let reg = self
                    .last_regression
                    .clone()
                    .ok_or_else(|| rc_err(301, "last estimates not found"))?;
                if !matches!(
                    reg.kind,
                    ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog
                ) {
                    return Err(rc_err(
                        321,
                        "lroc requires logit, logistic, probit, or cloglog estimation results",
                    ));
                }
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mask = if all_obs || qualifiers.condition.is_some() || qualifiers.in_range.is_some()
                {
                    self.selected_mask(ds, &qualifiers)?
                } else {
                    reg.sample_mask.clone()
                };
                let mut ps = Vec::new();
                let mut ns = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    if let (Some(y), Some(p)) = (
                        ds.rows[r][reg.depvar_col].as_number(),
                        diag_predict_proba(&reg, ds, r),
                    ) {
                        if y != 0.0 {
                            ps.push(p);
                        } else {
                            ns.push(p);
                        }
                    }
                }
                let lbl = match reg.kind {
                    ModelKind::Probit => "Probit",
                    ModelKind::Cloglog => "Complementary log-log",
                    _ => "Logistic",
                };
                (ps, ns, reg.depvar_name.clone(), lbl)
            };
        let n = pos.len() + neg.len();
        let (area, _, _) = diag_roc_delong(&pos, &neg);

        if !nograph {
            let auc_label = format!("Area under ROC curve = {area:.4}");
            let (graph_title, graph_note) = match title_opt.as_deref() {
                Some(t) => (t, Some(auc_label.as_str())),
                None => (auc_label.as_str(), None),
            };
            let svg = diag_default_roc_graph_svg_ex(
                &pos,
                &neg,
                graph_title,
                graph_note,
                "1 - Specificity",
                "Sensitivity",
                false,
            )?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }

        if !quiet {
            println!();
            println!("{model_lbl} model for {depvar}");
            println!();
            println!("Number of observations = {n:>9}");
            println!("Area under ROC curve   = {area:>9.4}");
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("area".to_string(), Cell::Number(area));
        Ok(())
    }

    // =======================================================================
    // 17. lsens — Sensitivity and specificity vs probability cutoff
    // =======================================================================
    pub(super) fn exec_lsens(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let mut all_obs = false;
        let mut nograph = false;
        let mut replace = false;
        let mut genprob: Option<String> = None;
        let mut gensens: Option<String> = None;
        let mut genspec: Option<String> = None;
        let mut beta_mat: Option<String> = None;
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if low == "all" {
                all_obs = true;
            } else if low == "nograph" {
                nograph = true;
            } else if low == "replace" {
                replace = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["beta"]) {
                beta_mat = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["genprob"]) {
                genprob = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["gensens"]) {
                gensens = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["genspec"]) {
                genspec = Some(inner.trim().to_string());
            }
        }
        let saving = diag_parse_saving(opts);
        let (var_str, qualifiers) = split_qualifiers(main)?;

        let (pos, neg): (Vec<f64>, Vec<f64>) = if let Some(mname) = beta_mat {
            let mat = self
                .matrices
                .get(&mname)
                .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?
                .clone();
            let dname = var_str.trim();
            if dname.is_empty() {
                return Err(rc_err(198, "lsens, beta() requires a dependent variable"));
            }
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (ps, ns, _) = Self::diag_beta_probs(ds, &mat, dname, &mask)?;
            (ps, ns)
        } else {
            let reg = self
                .last_regression
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !matches!(
                reg.kind,
                ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog
            ) {
                return Err(rc_err(
                    321,
                    "lsens requires logit, logistic, probit, or cloglog estimation results",
                ));
            }
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = if all_obs || qualifiers.condition.is_some() || qualifiers.in_range.is_some()
            {
                self.selected_mask(ds, &qualifiers)?
            } else {
                reg.sample_mask.clone()
            };
            let mut ps = Vec::new();
            let mut ns = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let (Some(y), Some(p)) = (
                    ds.rows[r][reg.depvar_col].as_number(),
                    diag_predict_proba(&reg, ds, r),
                ) {
                    if y != 0.0 {
                        ps.push(p);
                    } else {
                        ns.push(p);
                    }
                }
            }
            (ps, ns)
        };
        let n = pos.len() + neg.len();
        if pos.is_empty() || neg.is_empty() {
            return Err(rc_err(2000, "insufficient observations"));
        }

        let mut cuts_set = BTreeSet::<u64>::new();
        cuts_set.insert(0.0_f64.to_bits());
        cuts_set.insert(1.0_f64.to_bits());
        for &p in pos.iter().chain(neg.iter()) {
            cuts_set.insert(p.to_bits());
        }
        let mut probs: Vec<f64> = cuts_set.into_iter().map(f64::from_bits).collect();
        probs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let na = pos.len() as f64;
        let nn = neg.len() as f64;
        let mut sens = Vec::with_capacity(probs.len());
        let mut spec = Vec::with_capacity(probs.len());
        for &c in &probs {
            let tp = pos.iter().filter(|&&x| x >= c).count() as f64;
            let tn = neg.iter().filter(|&&y| y < c).count() as f64;
            sens.push(tp / na);
            spec.push(tn / nn);
        }

        if !nograph {
            let series = vec![
                crate::graphics::Series {
                    label: "Sensitivity".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: probs.clone(),
                    ys: sens.clone(),
                },
                crate::graphics::Series {
                    label: "Specificity".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: probs.clone(),
                    ys: spec.clone(),
                },
            ];
            let gopts = crate::graphics::GraphOptions {
                title: Some("Sensitivity/Specificity vs Probability Cutoff".to_string()),
                xtitle: Some("Probability cutoff".to_string()),
                ytitle: Some("Sensitivity/Specificity".to_string()),
                ..Default::default()
            };
            let svg = crate::graphics::render_twoway_svg(&series, "Probability cutoff", &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }

        if genprob.is_some() || gensens.is_some() || genspec.is_some() {
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            if let Some(gp) = genprob {
                let mut v = vec![Cell::Missing; nrows];
                for i in 0..nrows.min(probs.len()) {
                    v[i] = Cell::Number(probs[i]);
                }
                diag_set_or_add_var(ds, &gp, VariableType::Float, v, None, None, replace)?;
            }
            if let Some(gs) = gensens {
                let mut v = vec![Cell::Missing; nrows];
                for i in 0..nrows.min(sens.len()) {
                    v[i] = Cell::Number(sens[i]);
                }
                diag_set_or_add_var(ds, &gs, VariableType::Float, v, None, None, replace)?;
            }
            if let Some(ge) = genspec {
                let mut v = vec![Cell::Missing; nrows];
                for i in 0..nrows.min(spec.len()) {
                    v[i] = Cell::Number(spec[i]);
                }
                diag_set_or_add_var(ds, &ge, VariableType::Float, v, None, None, replace)?;
            }
        }
        let _ = quiet;
        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n as f64));
        Ok(())
    }

    // =======================================================================
    // 17b. orthpoly — Orthogonal polynomials (Forsythe / Golub & Van Loan)
    // =======================================================================
    pub(super) fn exec_orthpoly(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_raw: Option<String> = None;
        let mut degree: usize = 1;
        let mut poly_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["degree", "deg", "d"]) {
                degree = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid degree({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["poly", "p"]) {
                poly_name = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if degree == 0 {
            return Err(rc_err(198, "degree() must be >= 1"));
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vname = var_str.trim();
        let (rows, xs) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let vc = ds.column_index(vname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut rows = Vec::new();
            let mut xs = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let Some(xv) = ds.rows[r][vc].as_number() {
                        rows.push(r);
                        xs.push(xv);
                    }
                }
            }
            (rows, xs)
        };
        let n = xs.len();
        if n <= degree {
            return Err(rc_err(2001, "insufficient observations"));
        }
        let nf = n as f64;
        // Build orthonormal-up-to-sqrt(N) polynomials via three-term recurrence:
        //   q_0(x) = 1
        //   q_k(x) = ((x - a_k) * q_{k-1}(x) - b_k * q_{k-2}(x)) / c_k
        // keeping exact monomial coefficients poly_coeffs[k][j] = coef of x^j.
        let mut q_vals: Vec<Vec<f64>> = Vec::with_capacity(degree + 1);
        let mut poly_coeffs: Vec<Vec<f64>> = Vec::with_capacity(degree + 1);
        q_vals.push(vec![1.0; n]);
        let mut c0 = vec![0.0; degree + 1];
        c0[0] = 1.0;
        poly_coeffs.push(c0);

        let mut b_prev = 0.0_f64;
        for k in 1..=degree {
            let qm1 = &q_vals[k - 1];
            let a_k: f64 = (0..n).map(|i| xs[i] * qm1[i] * qm1[i]).sum::<f64>() / nf;
            let mut raw_q = vec![0.0; n];
            let mut raw_c = vec![0.0; degree + 1];
            for i in 0..n {
                let prev2 = if k >= 2 { b_prev * q_vals[k - 2][i] } else { 0.0 };
                raw_q[i] = (xs[i] - a_k) * qm1[i] - prev2;
            }
            for j in 0..=degree {
                if j >= 1 { raw_c[j] += poly_coeffs[k - 1][j - 1]; }
                raw_c[j] -= a_k * poly_coeffs[k - 1][j];
                if k >= 2 { raw_c[j] -= b_prev * poly_coeffs[k - 2][j]; }
            }
            let norm = (raw_q.iter().map(|v| v * v).sum::<f64>() / nf).sqrt();
            if norm <= 1e-14 {
                return Err(rc_err(498, "orthpoly: polynomial is collinear"));
            }
            for v in &mut raw_q { *v /= norm; }
            for c in &mut raw_c { *c /= norm; }
            b_prev = norm;
            q_vals.push(raw_q);
            poly_coeffs.push(raw_c);
        }

        if let Some(gr) = gen_raw {
            let names: Vec<String> = if let Some(stub) = gr.strip_suffix('*') {
                (1..=degree).map(|k| format!("{stub}{k}")).collect()
            } else {
                split_names(&gr)
            };
            if names.len() != degree {
                return Err(rc_err(198, format!("generate() requires {degree} variable names")));
            }
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            for (k, nm) in names.iter().enumerate() {
                let mut col = vec![Cell::Missing; nrows];
                for (&r, &v) in rows.iter().zip(&q_vals[k + 1]) {
                    col[r] = Cell::Number(v);
                }
                diag_set_or_add_var(ds, nm, VariableType::Double, col, None, None, true)?;
            }
        }
        if let Some(pn) = poly_name {
            // P is (degree+1) x (degree+1):
            //   rows: deg1..deg{d}, _cons  (matching e(b) order: pw1..pw{d}, _cons)
            //   cols: deg1..deg{d}, _cons  (power of x: x^1..x^{d}, x^0)
            let dim = degree + 1;
            let mut data = vec![0.0_f64; dim * dim];
            for (k, coeffs) in poly_coeffs.iter().enumerate().skip(1).take(degree) {
                let row = k - 1;
                for (j, &c) in coeffs.iter().enumerate().skip(1).take(degree) {
                    data[row * dim + (j - 1)] = c;
                }
                data[row * dim + degree] = coeffs[0];
            }
            data[degree * dim + degree] = 1.0;
            let mut sm = StataMatrix::new(dim, dim, data);
            let mut lbls: Vec<String> = (1..=degree).map(|j| format!("deg{j}")).collect();
            lbls.push("_cons".to_string());
            sm.row_names = lbls.clone();
            sm.col_names = lbls;
            self.matrices.insert(pn, sm);
        }
        let _ = quiet;
        Ok(())
    }

    // =======================================================================
    // 17c. compare — Compare two variables
    // =======================================================================
    pub(super) fn exec_compare(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&var_str);
        if names.len() != 2 {
            return Err(rc_err(198, "compare requires exactly two variable names"));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let c1 = ds.column_index(&names[0])?;
        let c2 = ds.column_index(&names[1])?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let (mut lt, mut eq, mut gt, mut m1, mut m2, mut mb) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
        let mut diffs = Vec::new();
        let mut diffs_lt = Vec::new();
        let mut diffs_gt = Vec::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel { continue; }
            match (ds.rows[r][c1].as_number(), ds.rows[r][c2].as_number()) {
                (Some(a), Some(b)) => {
                    let d = a - b;
                    diffs.push(d);
                    if d < 0.0 {
                        lt += 1;
                        diffs_lt.push(d);
                    } else if d > 0.0 {
                        gt += 1;
                        diffs_gt.push(d);
                    } else {
                        eq += 1;
                    }
                }
                (None, Some(_)) => m1 += 1,
                (Some(_), None) => m2 += 1,
                (None, None) => mb += 1,
            }
        }
        let joint = lt + eq + gt;
        let total = joint + m1 + m2 + mb;
        let stats = |v: &[f64]| {
            if v.is_empty() {
                (f64::NAN, f64::NAN, f64::NAN)
            } else {
                let mn = v.iter().copied().fold(f64::INFINITY, f64::min);
                let mx = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let mu = v.iter().sum::<f64>() / (v.len() as f64);
                (mn, mu, mx)
            }
        };
        let (d_min, d_mean, d_max) = stats(&diffs);
        let (lt_min, lt_mean, lt_max) = stats(&diffs_lt);
        let (gt_min, gt_mean, gt_max) = stats(&diffs_gt);
        if !quiet {
            println!("                                        ---------- Difference ----------");
            println!("                            Count       Minimum      Average     Maximum");
            println!("------------------------------------------------------------------------");
            if lt > 0 {
                println!(
                    "{:<24}{lt:>9}   {:>11}  {:>11}  {:>11}",
                    format!("{}<{}", names[0], names[1]),
                    coef_table::fmt_g(lt_min, 9),
                    coef_table::fmt_g(lt_mean, 9),
                    coef_table::fmt_g(lt_max, 9)
                );
            }
            if eq > 0 { println!("{:<24}{eq:>9}", format!("{}={}", names[0], names[1])); }
            if gt > 0 {
                println!(
                    "{:<24}{gt:>9}   {:>11}  {:>11}  {:>11}",
                    format!("{}>{}", names[0], names[1]),
                    coef_table::fmt_g(gt_min, 9),
                    coef_table::fmt_g(gt_mean, 9),
                    coef_table::fmt_g(gt_max, 9)
                );
            }
            println!("                       ----------");
            println!(
                "Jointly defined         {joint:>9}   {:>11}  {:>11}  {:>11}",
                coef_table::fmt_g(d_min, 9),
                coef_table::fmt_g(d_mean, 9),
                coef_table::fmt_g(d_max, 9)
            );
            if m1 > 0 { println!("{:<24}{m1:>9}", format!("{} missing only", names[0])); }
            if m2 > 0 { println!("{:<24}{m2:>9}", format!("{} missing only", names[1])); }
            if mb > 0 { println!("{:<24}{mb:>9}", "Jointly missing"); }
            println!("                       ----------");
            println!("Total                   {total:>9}");
        }
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(total as f64));
        self.r_results.insert("N_lt".to_string(), Cell::Number(lt as f64));
        self.r_results.insert("N_eq".to_string(), Cell::Number(eq as f64));
        self.r_results.insert("N_gt".to_string(), Cell::Number(gt as f64));
        Ok(())
    }

    // =======================================================================
    // 18. roctab — Nonparametric ROC analysis
    // =======================================================================
    pub(super) fn exec_roctab(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut show_table = false;
        let mut show_summary = false;
        let mut show_detail = false;
        let mut use_bamber = false;
        let mut use_hanley = false;
        let mut use_binomial = false;
        let mut show_graph = false;
        let mut show_lorenz = false;
        let mut norefline = false;
        let mut nodraw = false;
        let mut nolabel = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "table" || low == "tab" {
                show_table = true;
            } else if low == "summary" || low == "sum" {
                show_summary = true;
            } else if low == "detail" || low == "det" {
                show_detail = true;
            } else if low == "bamber" {
                use_bamber = true;
            } else if low == "hanley" {
                use_hanley = true;
            } else if low == "binomial" {
                use_binomial = true;
            } else if low == "graph" {
                show_graph = true;
            } else if low == "lorenz" {
                show_lorenz = true;
            } else if low == "norefline" {
                norefline = true;
            } else if low == "nodraw" {
                nodraw = true;
            } else if low == "nolabel" {
                nolabel = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                level = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            }
        }
        let saving = diag_parse_saving(options);
        if !show_table && !show_detail && !show_graph {
            show_summary = true;
        }
        if !show_graph {
            show_summary = true;
        }

        let (main_no_w, weight_spec) = split_weight_clause(main)?;
        if let Some((wkind, _)) = &weight_spec {
            if *wkind != WeightKind::FWeight {
                return Err(rc_err(101, "only fweights are allowed"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let (pos, neg, ref_name, cls_name, cuts_with_labels): SignRankData = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() != 2 {
                return Err(rc_err(198, "roctab requires refvar and classvar"));
            }
            let (rc, cc) = (cols[0], cols[1]);
            let w_col = match &weight_spec {
                Some((_, wvar)) => Some(ds.column_index(wvar)?),
                None => None,
            };
            let row_weight = |r: usize| -> Result<Option<usize>, String> {
                match w_col {
                    None => Ok(Some(1usize)),
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(w) => {
                            if !w.is_finite() || w < 0.0 || (w - w.round()).abs() > 1e-9 {
                                return Err(rc_err(401, "may not use noninteger frequency weights"));
                            }
                            let wi = w.round() as usize;
                            if wi == 0 { Ok(None) } else { Ok(Some(wi)) }
                        }
                        None => Ok(None),
                    },
                }
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut ps = Vec::new();
            let mut ns = Vec::new();
            let mut cset = BTreeSet::<u64>::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(w) = row_weight(r)? else { continue };
                if let (Some(rv), Some(cv)) =
                    (ds.rows[r][rc].as_number(), ds.rows[r][cc].as_number())
                {
                    if rv != 0.0 {
                        ps.extend(std::iter::repeat_n(cv, w));
                    } else {
                        ns.extend(std::iter::repeat_n(cv, w));
                    }
                    cset.insert(cv.to_bits());
                }
            }
            let mut cv_u: Vec<f64> = cset.into_iter().map(f64::from_bits).collect();
            cv_u.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let cn = ds.variables[cc].name.clone();
            let clbls = cv_u
                .into_iter()
                .map(|v| (v, diag_fmt_val_label(ds, &cn, v, nolabel)))
                .collect();
            (ps, ns, ds.variables[rc].name.clone(), cn, clbls)
        };
        let na = pos.len();
        let nn = neg.len();
        let n = na + nn;
        if na == 0 || nn == 0 {
            return Err(rc_err(2000, "insufficient observations"));
        }

        let (auc, v10, v01) = diag_roc_delong(&pos, &neg);
        let se = if use_bamber {
            let naf = na as f64;
            let nnf = nn as f64;
            let mut byyx = 0.0;
            for &x in &pos {
                let lt = neg.iter().filter(|&&y| y < x).count() as f64;
                let gt = neg.iter().filter(|&&y| y > x).count() as f64;
                byyx += (lt * (lt - 1.0) + gt * (gt - 1.0) - 2.0 * lt * gt) / (nnf * (nnf - 1.0));
            }
            byyx /= naf;
            let mut bxxy = 0.0;
            for &y in &neg {
                let lt = pos.iter().filter(|&&x| x < y).count() as f64;
                let gt = pos.iter().filter(|&&x| x > y).count() as f64;
                bxxy += (lt * (lt - 1.0) + gt * (gt - 1.0) - 2.0 * lt * gt) / (naf * (naf - 1.0));
            }
            bxxy /= nnf;
            let pne = pos
                .iter()
                .map(|&x| neg.iter().filter(|&&y| x != y).count() as f64)
                .sum::<f64>()
                / (naf * nnf);
            let var = (pne + (naf - 1.0) * bxxy + (nnf - 1.0) * byyx
                - 4.0 * (naf + nnf - 1.0) * (auc - 0.5).powi(2))
                / (4.0 * (naf - 1.0) * (nnf - 1.0));
            var.max(0.0).sqrt()
        } else if use_hanley {
            let naf = na as f64;
            let nnf = nn as f64;
            let q1: f64 = neg
                .iter()
                .map(|&y| {
                    let g = pos.iter().filter(|&&x| x > y).count() as f64;
                    let e = pos.iter().filter(|&&x| x == y).count() as f64;
                    (g * g + g * e + e * e / 3.0) / (naf * naf)
                })
                .sum::<f64>()
                / nnf;
            let q2: f64 = pos
                .iter()
                .map(|&x| {
                    let l = neg.iter().filter(|&&y| y < x).count() as f64;
                    let e = neg.iter().filter(|&&y| y == x).count() as f64;
                    (l * l + l * e + e * e / 3.0) / (nnf * nnf)
                })
                .sum::<f64>()
                / naf;
            let var = (auc * (1.0 - auc)
                + (naf - 1.0) * (q1 - auc * auc)
                + (nnf - 1.0) * (q2 - auc * auc))
                / (naf * nnf);
            var.max(0.0).sqrt()
        } else {
            diag_delong_se(auc, &v10, &v01)
        };

        let (lb, ub) = if use_binomial {
            let k_r = (auc * n as f64).round();
            diag_exact_binom_ci(k_r, n as f64, level)
        } else {
            let zc = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
            (auc - zc * se, auc + zc * se)
        };

        // Lorenz curve & Pietra/Gini indices (Lee 1999): sort rating groups by LR = p1/p0 ascending.
        let (pietra, gini, lorenz_xs, lorenz_ys) = if show_lorenz {
            let mut groups: Vec<(f64, f64, f64)> = cuts_with_labels
                .iter()
                .map(|&(cv, _)| {
                    let c0 = neg.iter().filter(|&&v| (v - cv).abs() == 0.0).count() as f64;
                    let c1 = pos.iter().filter(|&&v| (v - cv).abs() == 0.0).count() as f64;
                    let lr = if c0 == 0.0 { f64::INFINITY } else { c1 / c0 };
                    (lr, c0, c1)
                })
                .collect();
            groups.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            let mut xs = Vec::with_capacity(groups.len() + 1);
            let mut ys = Vec::with_capacity(groups.len() + 1);
            xs.push(0.0);
            ys.push(0.0);
            let mut cum0 = 0.0_f64;
            let mut cum1 = 0.0_f64;
            let mut max_diff = 0.0_f64;
            let mut area_l = 0.0_f64;
            for &(_, c0, c1) in &groups {
                cum0 += c0;
                cum1 += c1;
                let xn = cum0 / nn as f64;
                let yn = cum1 / na as f64;
                let xp = *xs.last().unwrap();
                let yp = *ys.last().unwrap();
                area_l += (xn - xp) * (yp + yn) * 0.5;
                let d = (xn - yn).abs();
                if d > max_diff {
                    max_diff = d;
                }
                xs.push(xn);
                ys.push(yn);
            }
            (Some(max_diff), Some(2.0 * (0.5 - area_l).abs()), xs, ys)
        } else {
            (None, None, Vec::new(), Vec::new())
        };

        if show_graph && !nodraw {
            let svg = if show_lorenz {
                let mut series = vec![crate::graphics::Series {
                    label: "Lorenz curve".to_string(),
                    kind: crate::graphics::PlotKind::Connected,
                    xs: lorenz_xs,
                    ys: lorenz_ys,
                }];
                if !norefline {
                    series.push(crate::graphics::Series {
                        label: "Reference".to_string(),
                        kind: crate::graphics::PlotKind::Line,
                        xs: vec![0.0, 1.0],
                        ys: vec![0.0, 1.0],
                    });
                }
                let gopts = crate::graphics::GraphOptions {
                    title: Some("Lorenz curve".to_string()),
                    xtitle: Some(format!("Cumulative % of {ref_name}=0")),
                    ytitle: Some(format!("Cumulative % of {ref_name}=1")),
                    ..Default::default()
                };
                crate::graphics::render_twoway_svg(&series, &format!("Cumulative % of {ref_name}=0"), &gopts)?
            } else {
                diag_default_roc_graph_svg(
                    &pos,
                    &neg,
                    &format!("ROC curve ({cls_name})"),
                    "1 - Specificity",
                    "Sensitivity",
                    norefline,
                )?
            };
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }

        if !quiet {
            if show_table {
                println!();
                println!("              {cls_name}");
                print!("{ref_name:>10}  ");
                for (_, lbl) in &cuts_with_labels {
                    print!(" {lbl:>6}");
                }
                println!("       Total");
                println!("{}", "-".repeat(12 + cuts_with_labels.len() * 7 + 12));
                let mut c0s = Vec::new();
                let mut c1s = Vec::new();
                for &(cv, _) in &cuts_with_labels {
                    c0s.push(neg.iter().filter(|&&v| (v - cv).abs() == 0.0).count());
                    c1s.push(pos.iter().filter(|&&v| (v - cv).abs() == 0.0).count());
                }
                print!("{:>10}  ", 0);
                for &v in &c0s {
                    print!(" {v:>6}");
                }
                println!("   {nn:>9}");
                print!("{:>10}  ", 1);
                for &v in &c1s {
                    print!(" {v:>6}");
                }
                println!("   {na:>9}");
                println!("{}", "-".repeat(12 + cuts_with_labels.len() * 7 + 12));
                print!("{:>10}  ", "Total");
                for i in 0..cuts_with_labels.len() {
                    print!(" {:>6}", c0s[i] + c1s[i]);
                }
                println!("   {n:>9}");
                println!();
            }
            if show_detail {
                println!("Detailed report of sensitivity and specificity");
                println!("{}", "-".repeat(78));
                println!(
                    "                             Correctly"
                );
                println!(
                    "Cutpoint      Sensitivity   Specificity   classified        LR+        LR-"
                );
                println!("{}", "-".repeat(78));
                for &(cv, _) in &cuts_with_labels {
                    let tp = pos.iter().filter(|&&x| x >= cv).count() as f64;
                    let tn = neg.iter().filter(|&&y| y < cv).count() as f64;
                    let sens = tp / na as f64;
                    let spec = tn / nn as f64;
                    let corr = (tp + tn) / n as f64;
                    let lr_p = if (1.0 - spec) > 0.0 {
                        format!("{:>8.4}", sens / (1.0 - spec))
                    } else {
                        "       .".to_string()
                    };
                    let lr_n = if spec > 0.0 {
                        format!("{:>8.4}", (1.0 - sens) / spec)
                    } else {
                        "       .".to_string()
                    };
                    println!(
                        "( >= {} )     {:>7.2}%      {:>7.2}%      {:>7.2}%    {lr_p}   {lr_n}",
                        coef_table::fmt_g(cv, 6),
                        sens * 100.0,
                        spec * 100.0,
                        corr * 100.0
                    );
                }
                if let Some(&(max_cv, _)) = cuts_with_labels.last() {
                    let corr = nn as f64 / n as f64;
                    println!(
                        "( > {} )      {:>7.2}%      {:>7.2}%      {:>7.2}%    {:>8}   {:>8.4}",
                        coef_table::fmt_g(max_cv, 6),
                        0.0,
                        100.0,
                        corr * 100.0,
                        "",
                        1.0
                    );
                }
                println!("{}", "-".repeat(78));
            }
            if show_summary {
                if show_lorenz {
                    let pv = pietra.unwrap_or(f64::NAN);
                    let gv = gini.unwrap_or(f64::NAN);
                    println!(" Lorenz curve");
                    println!();
                    println!("  Pietra index = {:>10.4}", pv);
                    println!("  Gini index   = {:>10.4}", gv);
                } else {
                    let ci_note = if use_binomial {
                        "- Binomial exact -"
                    } else {
                        "- Asymptotic normal -"
                    };
                    println!(
                        "                      ROC                     {ci_note}"
                    );
                    println!(
                        "           Obs       area     Std. err.      [{}% conf. interval]",
                        coef_table::fmt_level(level)
                    );
                    println!("{}", "-".repeat(70));
                    println!(
                        "     {n:>9}     {auc:>6.4}       {se:>6.4}        {lb:>7.5}     {ub:>7.5}"
                    );
                }
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("area".to_string(), Cell::Number(auc));
        self.r_results.insert("se".to_string(), Cell::Number(se));
        self.r_results.insert("lb".to_string(), Cell::Number(lb));
        self.r_results.insert("ub".to_string(), Cell::Number(ub));
        self.r_results
            .insert("level".to_string(), Cell::Number(level));
        if let Some(pv) = pietra {
            self.r_results.insert("pietra".to_string(), Cell::Number(pv));
        }
        if let Some(gv) = gini {
            self.r_results.insert("gini".to_string(), Cell::Number(gv));
        }
        Ok(())
    }

    // =======================================================================
    // 19. roccomp — DeLong comparison of correlated (or independent) ROC curves
    // =======================================================================
    pub(super) fn exec_roccomp(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut test_mat: Option<String> = None;
        let mut show_graph = false;
        let mut show_summary = false;
        let mut norefline = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["test"]) {
                test_mat = Some(inner.trim().to_string());
            } else if low == "graph" {
                show_graph = true;
            } else if low == "summary" || low == "sum" {
                show_summary = true;
            } else if low == "norefline" {
                norefline = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                level = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            }
        }
        let saving = diag_parse_saving(options);
        if !show_graph {
            show_summary = true;
        }
        let (main_no_w, weight_spec) = split_weight_clause(main)?;
        if let Some((wkind, _)) = &weight_spec {
            if *wkind != WeightKind::FWeight {
                return Err(rc_err(101, "only fweights are allowed"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;

        let (names, obs_counts, aucs, cov_mat, graph_curves): RocData = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            let w_col = match &weight_spec {
                Some((_, wvar)) => Some(ds.column_index(wvar)?),
                None => None,
            };
            let row_weight = |r: usize| -> Result<Option<usize>, String> {
                match w_col {
                    None => Ok(Some(1usize)),
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(w) => {
                            if !w.is_finite() || w < 0.0 || (w - w.round()).abs() > 1e-9 {
                                return Err(rc_err(401, "may not use noninteger frequency weights"));
                            }
                            let wi = w.round() as usize;
                            if wi == 0 { Ok(None) } else { Ok(Some(wi)) }
                        }
                        None => Ok(None),
                    },
                }
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            if let Some(ref gvar) = by_var {
                if cols.len() != 2 {
                    return Err(rc_err(198, "roccomp with by() requires refvar and classvar"));
                }
                let (rc, cc) = (cols[0], cols[1]);
                let gc = ds.column_index(gvar)?;
                let mut gset = BTreeSet::<u64>::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if sel {
                        if let Some(gv) = ds.rows[r][gc].as_number() {
                            gset.insert(gv.to_bits());
                        }
                    }
                }
                let mut gu: Vec<f64> = gset.into_iter().map(f64::from_bits).collect();
                gu.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let k = gu.len();
                let mut nms = Vec::with_capacity(k);
                let mut cnts = Vec::with_capacity(k);
                let mut a_vec = Vec::with_capacity(k);
                let mut s_mat = vec![vec![0.0; k]; k];
                let mut gcurves = Vec::with_capacity(k);
                for (gi, &gv) in gu.iter().enumerate() {
                    let mut pos = Vec::new();
                    let mut neg = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            continue;
                        }
                        let Some(w) = row_weight(r)? else { continue };
                        if let (Some(rv), Some(cv), Some(g)) = (
                            ds.rows[r][rc].as_number(),
                            ds.rows[r][cc].as_number(),
                            ds.rows[r][gc].as_number(),
                        ) {
                            if (g - gv).abs() == 0.0 {
                                if rv != 0.0 {
                                    pos.extend(std::iter::repeat_n(cv, w));
                                } else {
                                    neg.extend(std::iter::repeat_n(cv, w));
                                }
                            }
                        }
                    }
                    let (auc, v10, v01) = diag_roc_delong(&pos, &neg);
                    let se = diag_delong_se(auc, &v10, &v01);
                    let (fpr, tpr) = diag_roc_curve_points(&pos, &neg);
                    let lbl = diag_fmt_val_label(ds, gvar, gv, false);
                    nms.push(lbl.clone());
                    cnts.push(pos.len() + neg.len());
                    a_vec.push(auc);
                    s_mat[gi][gi] = se * se;
                    gcurves.push((lbl, fpr, tpr));
                }
                (nms, cnts, a_vec, s_mat, gcurves)
            } else {
                if cols.len() < 3 {
                    return Err(rc_err(
                        198,
                        "roccomp requires refvar and at least two classvars",
                    ));
                }
                let rc = cols[0];
                let mod_cols = &cols[1..];
                let k = mod_cols.len();
                let mut pos_mods = vec![Vec::<f64>::new(); k];
                let mut neg_mods = vec![Vec::<f64>::new(); k];
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let Some(w) = row_weight(r)? else { continue };
                    let Some(rv) = ds.rows[r][rc].as_number() else {
                        continue;
                    };
                    let mut vals = Vec::with_capacity(k);
                    let mut ok = true;
                    for &mc in mod_cols {
                        match ds.rows[r][mc].as_number() {
                            Some(v) => vals.push(v),
                            None => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                    for j in 0..k {
                        if rv != 0.0 {
                            pos_mods[j].extend(std::iter::repeat_n(vals[j], w));
                        } else {
                            neg_mods[j].extend(std::iter::repeat_n(vals[j], w));
                        }
                    }
                }
                let na = pos_mods[0].len();
                let nn = neg_mods[0].len();
                if na < 2 || nn < 2 {
                    return Err(rc_err(2000, "insufficient observations"));
                }
                let mut a_vec = Vec::with_capacity(k);
                let mut v10_all = Vec::with_capacity(k);
                let mut v01_all = Vec::with_capacity(k);
                let mut nms = Vec::with_capacity(k);
                let mut gcurves = Vec::with_capacity(k);
                for j in 0..k {
                    let (auc, v10, v01) = diag_roc_delong(&pos_mods[j], &neg_mods[j]);
                    let (fpr, tpr) = diag_roc_curve_points(&pos_mods[j], &neg_mods[j]);
                    let nm = ds.variables[mod_cols[j]].name.clone();
                    nms.push(nm.clone());
                    a_vec.push(auc);
                    v10_all.push(v10);
                    v01_all.push(v01);
                    gcurves.push((nm, fpr, tpr));
                }
                let mut s_mat = vec![vec![0.0; k]; k];
                for i in 0..k {
                    for j in 0..k {
                        let s10: f64 = (0..na)
                            .map(|t| (v10_all[i][t] - a_vec[i]) * (v10_all[j][t] - a_vec[j]))
                            .sum::<f64>()
                            / (na - 1) as f64;
                        let s01: f64 = (0..nn)
                            .map(|t| (v01_all[i][t] - a_vec[i]) * (v01_all[j][t] - a_vec[j]))
                            .sum::<f64>()
                            / (nn - 1) as f64;
                        s_mat[i][j] = s10 / na as f64 + s01 / nn as f64;
                    }
                }
                (nms, vec![na + nn; k], a_vec, s_mat, gcurves)
            }
        };

        let k = names.len();
        if show_graph {
            let mut series: Vec<crate::graphics::Series> = graph_curves
                .into_iter()
                .map(|(lbl, xs, ys)| crate::graphics::Series {
                    label: lbl,
                    kind: crate::graphics::PlotKind::Connected,
                    xs,
                    ys,
                })
                .collect();
            if !norefline {
                series.push(crate::graphics::Series {
                    label: "Reference".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: vec![0.0, 1.0],
                    ys: vec![0.0, 1.0],
                });
            }
            let gopts = crate::graphics::GraphOptions {
                title: Some("ROC curves".to_string()),
                xtitle: Some("1 - Specificity".to_string()),
                ytitle: Some("Sensitivity".to_string()),
                ..Default::default()
            };
            let svg = crate::graphics::render_twoway_svg(&series, "1 - Specificity", &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }

        // Contrast matrix L
        let l_mat: Vec<Vec<f64>> = if let Some(ref mname) = test_mat {
            let m = self
                .matrices
                .get(mname)
                .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
            if m.cols != k {
                return Err(rc_err(
                    503,
                    format!("contrast matrix {mname} has {} columns, expected {k}", m.cols),
                ));
            }
            (0..m.rows)
                .map(|i| (0..k).map(|j| m.data[i * k + j]).collect())
                .collect()
        } else {
            (1..k)
                .map(|i| {
                    let mut row = vec![0.0; k];
                    row[0] = 1.0;
                    row[i] = -1.0;
                    row
                })
                .collect()
        };
        let q = l_mat.len();
        let mut l_theta = vec![0.0; q];
        for i in 0..q {
            for j in 0..k {
                l_theta[i] += l_mat[i][j] * aucs[j];
            }
        }
        let mut lsl = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..q {
                let mut s = 0.0;
                for a in 0..k {
                    for b in 0..k {
                        s += l_mat[i][a] * cov_mat[a][b] * l_mat[j][b];
                    }
                }
                lsl[i][j] = s;
            }
        }
        let lsl_inv = invert_matrix(&lsl).unwrap_or_else(|_| diag_sym_pinv(&lsl));
        let mut chi2 = 0.0;
        for i in 0..q {
            for j in 0..q {
                chi2 += l_theta[i] * lsl_inv[i][j] * l_theta[j];
            }
        }
        let df = diag_sym_rank(&lsl).max(1);
        let p_val = chi2_sf(chi2.max(0.0), df as f64);

        if !quiet {
            if show_summary {
                let zc = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
                println!(
                    "                      ROC                   - Asymptotic normal -"
                );
                println!(
                    "           Obs       area     Std. err.     [{}% conf. interval]",
                    coef_table::fmt_level(level)
                );
                println!("{}", "-".repeat(69));
                for i in 0..k {
                    let se = cov_mat[i][i].max(0.0).sqrt();
                    let lb = aucs[i] - zc * se;
                    let ub = aucs[i] + zc * se;
                    println!(
                        "{:>10} {:>4}     {:>6.4}       {:>6.4}       {lb:>7.5}     {ub:>7.5}",
                        names[i], obs_counts[i], aucs[i], se
                    );
                }
                println!("{}", "-".repeat(69));
            }
            if let Some(ref mname) = test_mat {
                println!("H0: Comparison as defined by contrast matrix: {mname}");
            } else {
                println!(
                    "H0: area({}) = area({})",
                    names[0],
                    names[1..].join(") = area(")
                );
            }
            println!("    chi2({df}) = {chi2:>8.2}       Prob>chi2 = {p_val:>6.4}");
        }

        let mut b_mat = StataMatrix::new(1, k, aucs);
        b_mat.col_names = names.clone();
        b_mat.row_names = vec!["area".to_string()];
        let mut v_flat = Vec::with_capacity(k * k);
        for row in &cov_mat {
            v_flat.extend_from_slice(row);
        }
        let mut v_mat = StataMatrix::new(k, k, v_flat);
        v_mat.row_names = names.clone();
        v_mat.col_names = names;

        self.r_results.clear();
        self.r_results
            .insert("N_g".to_string(), Cell::Number(k as f64));
        self.r_results
            .insert("N_groups".to_string(), Cell::Number(k as f64));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results
            .insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), b_mat);
        self.r_matrices.insert("V".to_string(), v_mat);
        Ok(())
    }

    // =======================================================================
    // 20. rocgold — Compare multiple ROC areas against a gold standard
    // =======================================================================
    pub(super) fn exec_rocgold(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut show_graph = false;
        let mut show_summary = false;
        let mut norefline = false;
        let mut use_sidak = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "graph" {
                show_graph = true;
            } else if low == "summary" || low == "sum" {
                show_summary = true;
            } else if low == "norefline" {
                norefline = true;
            } else if low == "sidak" || low == "sid" {
                use_sidak = true;
            } else if low == "bonferroni" || low == "bonf" || low == "bon" {
                use_sidak = false;
            }
        }
        let saving = diag_parse_saving(options);
        if !show_graph {
            show_summary = true;
        }
        let (main_no_w, weight_spec) = split_weight_clause(main)?;
        if let Some((wkind, _)) = &weight_spec {
            if *wkind != WeightKind::FWeight {
                return Err(rc_err(101, "only fweights are allowed"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;

        let (names, aucs, cov_mat, graph_curves): RocCompareData = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            if cols.len() < 3 {
                return Err(rc_err(
                    198,
                    "rocgold requires refvar, goldvar, and at least one classvar",
                ));
            }
            let w_col = match &weight_spec {
                Some((_, wvar)) => Some(ds.column_index(wvar)?),
                None => None,
            };
            let row_weight = |r: usize| -> Result<Option<usize>, String> {
                match w_col {
                    None => Ok(Some(1usize)),
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(w) => {
                            if !w.is_finite() || w < 0.0 || (w - w.round()).abs() > 1e-9 {
                                return Err(rc_err(401, "may not use noninteger frequency weights"));
                            }
                            let wi = w.round() as usize;
                            if wi == 0 { Ok(None) } else { Ok(Some(wi)) }
                        }
                        None => Ok(None),
                    },
                }
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let rc = cols[0];
            let mod_cols = &cols[1..];
            let k = mod_cols.len();
            let mut pos_mods = vec![Vec::<f64>::new(); k];
            let mut neg_mods = vec![Vec::<f64>::new(); k];
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(w) = row_weight(r)? else { continue };
                let Some(rv) = ds.rows[r][rc].as_number() else {
                    continue;
                };
                let mut vals = Vec::with_capacity(k);
                let mut ok = true;
                for &mc in mod_cols {
                    match ds.rows[r][mc].as_number() {
                        Some(v) => vals.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                for j in 0..k {
                    if rv != 0.0 {
                        pos_mods[j].extend(std::iter::repeat_n(vals[j], w));
                    } else {
                        neg_mods[j].extend(std::iter::repeat_n(vals[j], w));
                    }
                }
            }
            let na = pos_mods[0].len();
            let nn = neg_mods[0].len();
            if na < 2 || nn < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }
            let mut a_vec = Vec::with_capacity(k);
            let mut v10_all = Vec::with_capacity(k);
            let mut v01_all = Vec::with_capacity(k);
            let mut nms = Vec::with_capacity(k);
            let mut gcurves = Vec::with_capacity(k);
            for j in 0..k {
                let (auc, v10, v01) = diag_roc_delong(&pos_mods[j], &neg_mods[j]);
                let (fpr, tpr) = diag_roc_curve_points(&pos_mods[j], &neg_mods[j]);
                let nm = ds.variables[mod_cols[j]].name.clone();
                nms.push(nm.clone());
                a_vec.push(auc);
                v10_all.push(v10);
                v01_all.push(v01);
                gcurves.push((nm, fpr, tpr));
            }
            let mut s_mat = vec![vec![0.0; k]; k];
            for i in 0..k {
                for j in 0..k {
                    let s10: f64 = (0..na)
                        .map(|t| (v10_all[i][t] - a_vec[i]) * (v10_all[j][t] - a_vec[j]))
                        .sum::<f64>()
                        / (na - 1) as f64;
                    let s01: f64 = (0..nn)
                        .map(|t| (v01_all[i][t] - a_vec[i]) * (v01_all[j][t] - a_vec[j]))
                        .sum::<f64>()
                        / (nn - 1) as f64;
                    s_mat[i][j] = s10 / na as f64 + s01 / nn as f64;
                }
            }
            (nms, a_vec, s_mat, gcurves)
        };

        let k = names.len();
        if show_graph {
            let mut series: Vec<crate::graphics::Series> = graph_curves
                .into_iter()
                .map(|(lbl, xs, ys)| crate::graphics::Series {
                    label: lbl,
                    kind: crate::graphics::PlotKind::Connected,
                    xs,
                    ys,
                })
                .collect();
            if !norefline {
                series.push(crate::graphics::Series {
                    label: "Reference".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: vec![0.0, 1.0],
                    ys: vec![0.0, 1.0],
                });
            }
            let gopts = crate::graphics::GraphOptions {
                title: Some("ROC curves".to_string()),
                xtitle: Some("1 - Specificity".to_string()),
                ytitle: Some("Sensitivity".to_string()),
                ..Default::default()
            };
            let svg = crate::graphics::render_twoway_svg(&series, "1 - Specificity", &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }

        let m = k - 1;
        let mut chi2_vec = Vec::with_capacity(m);
        let df_vec = vec![1.0_f64; m];
        let mut p_vec = Vec::with_capacity(m);
        let mut p_adj_vec = Vec::with_capacity(m);
        for j in 1..k {
            let diff = aucs[0] - aucs[j];
            let vdiff = cov_mat[0][0] + cov_mat[j][j] - 2.0 * cov_mat[0][j];
            let c2 = if vdiff > 0.0 { diff * diff / vdiff } else { f64::NAN };
            let pv = if c2.is_finite() { chi2_sf(c2, 1.0) } else { f64::NAN };
            let padj = if pv.is_finite() {
                if use_sidak {
                    1.0 - (1.0 - pv).powi(m as i32)
                } else {
                    (pv * m as f64).min(1.0)
                }
            } else {
                f64::NAN
            };
            chi2_vec.push(c2);
            p_vec.push(pv);
            p_adj_vec.push(padj);
        }

        if !quiet && show_summary {
            let adj_lbl = if use_sidak { "Sidak" } else { "Bonferroni" };
            println!(
                "                      ROC                                      {adj_lbl}"
            );
            println!(
                "                     area   Std. err.      chi2     df  Pr>chi2   Pr>chi2"
            );
            println!("{}", "-".repeat(74));
            let gold_se = cov_mat[0][0].max(0.0).sqrt();
            let gold_lbl = format!("{} (standard)", names[0]);
            println!("{gold_lbl:<19} {:>6.4}      {:>6.4}", aucs[0], gold_se);
            for j in 1..k {
                let se = cov_mat[j][j].max(0.0).sqrt();
                println!(
                    "{:<19} {:>6.4}      {:>6.4}  {:>8.4}  {:>5.0}   {:>6.4}    {:>6.4}",
                    names[j],
                    aucs[j],
                    se,
                    chi2_vec[j - 1],
                    df_vec[j - 1],
                    p_vec[j - 1],
                    p_adj_vec[j - 1]
                );
            }
            println!("{}", "-".repeat(74));
        }

        let mut v_flat = Vec::with_capacity(k * k);
        for row in &cov_mat {
            v_flat.extend_from_slice(row);
        }
        let mut v_mat = StataMatrix::new(k, k, v_flat);
        v_mat.row_names = names.clone();
        v_mat.col_names = names.clone();

        let cmp_names = names[1..].to_vec();
        let mut c_mat = StataMatrix::new(1, m, chi2_vec);
        c_mat.col_names = cmp_names.clone();
        c_mat.row_names = vec!["chi2".to_string()];
        let mut d_mat = StataMatrix::new(1, m, df_vec);
        d_mat.col_names = cmp_names.clone();
        d_mat.row_names = vec!["df".to_string()];
        let mut p_mat = StataMatrix::new(1, m, p_vec);
        p_mat.col_names = cmp_names.clone();
        p_mat.row_names = vec!["p".to_string()];
        let mut pa_mat = StataMatrix::new(1, m, p_adj_vec);
        pa_mat.col_names = cmp_names;
        pa_mat.row_names = vec!["p_adj".to_string()];

        self.r_results.clear();
        self.r_results
            .insert("N_g".to_string(), Cell::Number(k as f64));
        self.r_matrices.clear();
        self.r_matrices.insert("V".to_string(), v_mat);
        self.r_matrices.insert("chi2".to_string(), c_mat);
        self.r_matrices.insert("df".to_string(), d_mat);
        self.r_matrices.insert("p".to_string(), p_mat);
        self.r_matrices.insert("p_adj".to_string(), pa_mat);
        Ok(())
    }
}
