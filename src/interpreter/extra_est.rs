//! Additional Stata 19 estimation commands implemented cleanly as an `impl Interpreter` module:
//! `proportion`, `ratio`, `vwls`, `iqreg`, `tnbreg`, `tpoisson`, `scobit`, `mprobit`, `slogit`,
//! `ziologit`, `zioprobit`, `rocfit`, `rocreg`, `xtgee`, `reri`, `nl`, `nlsur`, `mlexp`,
//! `npregress` (`kernel` and `series`), and `mfp`.

use std::collections::{BTreeMap, HashMap};

use super::*;
use super::estimation::symmetrize_from_upper;
use crate::regression::{
    ln_gamma, ln_normal_cdf, reg_incomplete_beta, sandwich_matrix, solve_linear_system,
    t_inv_two_sided, t_two_sided_p, DesignTerm,
};

type PlacementValues = Option<(Vec<usize>, Vec<f64>, Vec<usize>, Vec<Vec<f64>>)>;
type SampleResolution = Result<(
    Vec<bool>,
    Vec<usize>,
    Vec<f64>,
    Vec<f64>,
    f64,
    usize,
    Option<(&'static str, String)>,
), String>;
type LmCoreFit = Result<(Vec<f64>, Vec<Vec<f64>>, Vec<f64>, f64, bool, usize), String>;
type LmFitResult = Result<(Vec<f64>, Vec<Vec<f64>>, Vec<f64>, f64, bool, usize, bool), String>;
type NlsurEval = Result<(Vec<f64>, Vec<Vec<f64>>, Vec<f64>), String>;
type KnotFit = Option<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>, f64)>;

// ---------------------------------------------------------------------------
// Shared numerical & matrix helpers
// ---------------------------------------------------------------------------

const EE_INV_SQRT_2PI: f64 = 0.398_942_280_401_432_7;
const EE_SQRT_2: f64 = std::f64::consts::SQRT_2;

#[inline]
fn ee_normal_pdf(x: f64) -> f64 {
    EE_INV_SQRT_2PI * (-0.5 * x * x).exp()
}

#[inline]
fn ee_logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let ex = x.exp();
        ex / (1.0 + ex)
    }
}

/// Numerically stable `ln(1 + exp(x))`.
#[inline]
fn ee_softplus(x: f64) -> f64 {
    if x > 35.0 {
        x
    } else if x < -35.0 {
        x.exp()
    } else {
        x.max(0.0) + (-x.abs()).exp().ln_1p()
    }
}

/// Numerically stable `ln(logistic(x)) = -ln(1 + exp(-x))`.
#[inline]
#[allow(dead_code)]
fn ee_ln_logistic(x: f64) -> f64 {
    -ee_softplus(-x)
}

/// Numerically stable `ln(exp(a) + exp(b))`.
#[inline]
fn ee_log_add_exp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let m = a.max(b);
    m + ((a - m).exp() + (b - m).exp()).ln()
}

/// Accurate digamma function ψ(x) for x > 0.
#[allow(dead_code)]
fn ee_digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 8.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result + x.ln() - 0.5 * inv - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 / 252.0))
}

/// Lentz continued fraction for the regularized incomplete beta function I_x(a, b).
fn ee_betacf(x: f64, a: f64, b: f64) -> f64 {
    const EPS: f64 = 1e-14;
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
    for m in 1..=400 {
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

/// Log-space negative binomial survival `ln P(Y > li | Y ~ NB(r, p)) = ln I_q(li + 1, r)`.
/// Avoids catastrophic cancellation and artificial clamping when `P(Y <= li)` is near 1.
fn ee_nb_ln_surv(r: f64, p: f64, q: f64, ln_p: f64, ln_q: f64, li: i64) -> f64 {
    if li < 0 {
        return 0.0;
    }
    if p <= 0.0 {
        return 0.0;
    }
    if q <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if li == 0 {
        let lp0 = r * ln_p;
        if lp0 >= 0.0 {
            return f64::NEG_INFINITY;
        }
        return if lp0 < -std::f64::consts::LN_2 {
            (-lp0.exp()).ln_1p()
        } else {
            (-lp0.exp_m1()).ln()
        };
    }
    let a = (li + 1) as f64;
    let b = r;
    let ln_bt = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * ln_q + b * ln_p;
    if !ln_bt.is_finite() {
        return if q < p { f64::NEG_INFINITY } else { 0.0 };
    }
    if q < (a + 1.0) / (a + b + 2.0) {
        let cf = ee_betacf(q, a, b);
        if cf <= 0.0 || !cf.is_finite() {
            return f64::NEG_INFINITY;
        }
        (ln_bt + cf.ln() - a.ln()).min(0.0)
    } else {
        let cf = ee_betacf(p, b, a);
        if cf <= 0.0 || !cf.is_finite() {
            return 0.0;
        }
        let ln_cdf = ln_bt + cf.ln() - b.ln();
        if ln_cdf >= 0.0 {
            f64::NEG_INFINITY
        } else if ln_cdf < -std::f64::consts::LN_2 {
            (-ln_cdf.exp()).ln_1p()
        } else {
            (-ln_cdf.exp_m1()).ln()
        }
    }
}

/// Log PMF of Poisson(exp(eta)) at integer count k >= 0.
#[inline]
fn ee_pois_ln_pmf(k: i64, eta: f64, lam: f64) -> f64 {
    (k as f64) * eta - lam - ln_gamma((k + 1) as f64)
}

/// Log-space Poisson truncation probability `ln P(li < Y < ui | Y ~ Poisson(exp(eta)))`.
/// Uses the positive-term lower incomplete gamma series in the upper tail to avoid cancellation.
fn ee_pois_ln_prob(eta: f64, lam: f64, li: Option<i64>, ui: Option<i64>) -> f64 {
    match (li, ui) {
        (None, None) => 0.0,
        (Some(l), None) if l < 0 => 0.0,
        (Some(0), None) => {
            if lam < std::f64::consts::LN_2 {
                (-(-lam).exp_m1()).max(1e-300).ln()
            } else {
                (-(-lam).exp()).ln_1p()
            }
        }
        (Some(l), None) => {
            let a = (l + 1) as f64;
            if lam <= a + 1.0 {
                // Positive-term power series for P(a, lam) = e^{-lam} lam^a / Gamma(a+1) * sum
                let mut term = 1.0_f64;
                let mut sum = 1.0_f64;
                let mut ap = a;
                for _ in 1..=500 {
                    ap += 1.0;
                    term *= lam / ap;
                    sum += term;
                    if term < sum * 1e-15 {
                        break;
                    }
                }
                (a * eta - lam - ln_gamma(a + 1.0) + sum.ln()).min(0.0)
            } else {
                let mut ln_cdf = f64::NEG_INFINITY;
                for k in 0..=l {
                    ln_cdf = ee_log_add_exp(ln_cdf, ee_pois_ln_pmf(k, eta, lam));
                }
                if ln_cdf >= 0.0 {
                    f64::NEG_INFINITY
                } else if ln_cdf < -std::f64::consts::LN_2 {
                    (-ln_cdf.exp()).ln_1p()
                } else {
                    (-ln_cdf.exp_m1()).ln()
                }
            }
        }
        (None, Some(u)) => {
            if u <= 0 {
                return f64::NEG_INFINITY;
            }
            let mut s = f64::NEG_INFINITY;
            for k in 0..u {
                s = ee_log_add_exp(s, ee_pois_ln_pmf(k, eta, lam));
            }
            s.min(0.0)
        }
        (Some(l), Some(u)) => {
            let lo = (l + 1).max(0);
            if u <= lo {
                return f64::NEG_INFINITY;
            }
            let mut s = f64::NEG_INFINITY;
            for k in lo..u {
                s = ee_log_add_exp(s, ee_pois_ln_pmf(k, eta, lam));
            }
            s.min(0.0)
        }
    }
}

/// Exact conditional mean and variance `(E[Y | Y > l], Var(Y | Y > l))` for left-truncated Poisson.
fn ee_pois_trunc_moments(eta: f64, lam: f64, l: i64) -> (f64, f64) {
    if l < 0 {
        return (lam, lam.max(1e-12));
    }
    if l == 0 {
        let em = (-lam).exp();
        let denom = if lam < std::f64::consts::LN_2 {
            -(-lam).exp_m1()
        } else {
            1.0 - em
        }
        .max(1e-300);
        let cm = lam / denom;
        let var = cm * (1.0 - lam * em / denom);
        return (cm, var.max(1e-12));
    }
    let ln_surv = ee_pois_ln_prob(eta, lam, Some(l), None);
    let ln_pmf = ee_pois_ln_pmf(l, eta, lam);
    let diff = ln_pmf - ln_surv;
    let r_l = if diff > 700.0 {
        // Extreme lower tail fallback: r_l ~ (l+1)/lam
        (l + 1) as f64 / lam.max(1e-300)
    } else {
        diff.exp()
    };
    let m1 = lam * (1.0 + r_l);
    let var = lam * (1.0 + r_l * (1.0 + l as f64 - m1));
    (m1, var.max(1e-12))
}

/// Predict outcome probability for a fitted `slogit` (stereotype logistic) model.
/// Parameter layout: `[beta_{0..dim, 0..k_x}, phi_{0..dim, 0..n_nb}, theta_{0..n_nb}]`.
pub(super) fn predict_slogit_prob(
    fitted: &FittedRegression,
    dataset: &Dataset,
    row: usize,
    outcome: f64,
) -> Option<f64> {
    let cells = dataset.rows.get(row)?;
    let dim = fitted.extra_e.get("k_dim").and_then(Cell::as_number)? as usize;
    let n_beta = fitted.extra_e.get("k_beta").and_then(Cell::as_number)? as usize;
    let n_phi = fitted.extra_e.get("k_phi").and_then(Cell::as_number)? as usize;
    let base = fitted.base_outcome?;
    if dim == 0 || !n_beta.is_multiple_of(dim) {
        return None;
    }
    let k_x = n_beta / dim;
    if k_x != fitted.terms.len() {
        return None;
    }
    let non_base: Vec<f64> = fitted
        .categories
        .iter()
        .copied()
        .filter(|&c| (c - base).abs() >= 1e-9)
        .collect();
    let n_nb = non_base.len();
    if n_nb == 0 || n_phi != dim * n_nb || fitted.coefs.len() < n_beta + n_phi + n_nb {
        return None;
    }
    let mut x_vals = Vec::with_capacity(k_x);
    for term in &fitted.terms {
        x_vals.push(term.eval(cells)?);
    }
    let mut xb = vec![0.0; dim];
    for (d, xbd) in xb.iter_mut().enumerate() {
        let off = d * k_x;
        *xbd = x_vals.iter().zip(&fitted.coefs[off..off + k_x]).map(|(x, c)| x * c).sum();
    }
    let mut etas = Vec::with_capacity(n_nb);
    let mut max_e = 0.0_f64;
    for k in 0..n_nb {
        let e = fitted.coefs[n_beta + n_phi + k]
            - xb.iter()
                .enumerate()
                .map(|(d, &xbd)| fitted.coefs[n_beta + d * n_nb + k] * xbd)
                .sum::<f64>();
        if e > max_e {
            max_e = e;
        }
        etas.push(e);
    }
    let base_exp = (-max_e).exp();
    let sum_exp = base_exp + etas.iter().map(|&e| (e - max_e).exp()).sum::<f64>();
    if (outcome - base).abs() < 1e-9 {
        return Some(base_exp / sum_exp);
    }
    let k = non_base.iter().position(|&c| (c - outcome).abs() < 1e-9)?;
    Some((etas[k] - max_e).exp() / sum_exp)
}

/// Predict outcome probability for a fitted `mprobit` (multinomial probit) model
/// using Gauss-Hermite quadrature matching `exec_mprobit`.
pub(super) fn predict_mprobit_prob(
    fitted: &FittedRegression,
    dataset: &Dataset,
    row: usize,
    outcome: f64,
) -> Option<f64> {
    let cells = dataset.rows.get(row)?;
    let base = fitted.base_outcome?;
    let intpoints = fitted
        .extra_e
        .get("k_points")
        .and_then(Cell::as_number)
        .unwrap_or(15.0) as usize;
    let non_base: Vec<f64> = fitted
        .categories
        .iter()
        .copied()
        .filter(|&c| (c - base).abs() >= 1e-9)
        .collect();
    let k_eq_p = fitted.terms.len() + if fitted.noconstant { 0 } else { 1 };
    if fitted.coefs.len() < non_base.len() * k_eq_p {
        return None;
    }
    let mut x_vals = Vec::with_capacity(k_eq_p);
    for term in &fitted.terms {
        x_vals.push(term.eval(cells)?);
    }
    if !fitted.noconstant {
        x_vals.push(1.0);
    }
    let j_cnt = fitted.categories.len();
    let target_idx = fitted
        .categories
        .iter()
        .position(|&c| (c - outcome).abs() < 1e-9)?;
    let mut etas = vec![0.0_f64; j_cnt];
    for (m, &nb_cat) in non_base.iter().enumerate() {
        let ci = fitted
            .categories
            .iter()
            .position(|&c| (c - nb_cat).abs() < 1e-9)?;
        let off = m * k_eq_p;
        let e: f64 = x_vals.iter().zip(&fitted.coefs[off..off + k_eq_p]).map(|(x, c)| x * c).sum();
        etas[ci] = e;
    }
    let (gh_z, gh_w) = ee_gauss_hermite(intpoints);
    let inv_sqrt_pi = 1.0 / std::f64::consts::PI.sqrt();
    let eta_k = etas[target_idx];
    let mut prob = 0.0;
    for r in 0..gh_z.len() {
        let u = EE_SQRT_2 * gh_z[r];
        let mut prod = 1.0;
        for (j, &eta_j) in etas.iter().enumerate() {
            if j != target_idx {
                prod *= normal_cdf(u - (eta_j - eta_k));
            }
        }
        prob += gh_w[r] * inv_sqrt_pi * prod;
    }
    Some(prob.clamp(0.0, 1.0))
}

/// Evaluate a saved `nl` RHS expression on a dataset row using `e(nl_rhs)` / `e(nl_params)` / `e(b)`.
pub(super) fn eval_nl_rhs_for_rows(
    ds: &Dataset,
    rhs: &str,
    param_names: &[String],
    rows: &[usize],
    overrides: &[(usize, f64)],
    coefs: &[f64],
) -> Result<Vec<Option<f64>>, String> {
    let mut p_names = Vec::new();
    let mut p_inits = Vec::new();
    let mut p_index = HashMap::new();
    let mut lincombs = HashMap::new();
    let mut power_params = Vec::new();
    let mut log_params = Vec::new();
    let expr = {
        let mut parser = EeExprParser {
            src: rhs,
            bytes: rhs.as_bytes(),
            pos: 0,
            dataset: ds,
            param_names: &mut p_names,
            param_inits: &mut p_inits,
            param_index: &mut p_index,
            lincombs: &mut lincombs,
            power_params: &mut power_params,
            log_params: &mut log_params,
        };
        parser.parse_expr()?
    };
    let mut theta = vec![0.0; p_names.len()];
    for (i, pn) in p_names.iter().enumerate() {
        if let Some(j) = param_names.iter().position(|n| n == pn) {
            theta[i] = *coefs.get(j).unwrap_or(&0.0);
        }
    }
    let mut out = Vec::with_capacity(rows.len());
    for &r in rows {
        if overrides.is_empty() {
            let v = expr.eval(&theta, &ds.rows[r]);
            out.push(if v.is_finite() { Some(v) } else { None });
        } else {
            let mut row = ds.rows[r].clone();
            for &(c, val) in overrides {
                row[c] = Cell::Number(val);
            }
            let v = expr.eval(&theta, &row);
            out.push(if v.is_finite() { Some(v) } else { None });
        }
    }
    Ok(out)
}

/// Evaluate B-spline basis functions `B_{j,degree}(u)` on normalized `u in [0, 1]`.
pub(super) fn eval_bspline_basis(u: f64, knots: &[f64], degree: usize) -> Vec<f64> {
    let m = knots.len().saturating_sub(degree + 1);
    if m == 0 {
        return Vec::new();
    }
    let u_val = u.clamp(0.0, 1.0);
    let n_span = knots.len().saturating_sub(1);
    let mut b = vec![0.0; n_span];
    let last_k = (n_span - degree - 1).min(n_span - 1);
    for j in 0..n_span {
        let is_last = j == last_k && (u_val - knots[j + 1]).abs() < 1e-12;
        if (u_val >= knots[j] && u_val < knots[j + 1]) || is_last {
            b[j] = 1.0;
        }
    }
    for d in 1..=degree {
        let len = n_span.saturating_sub(d);
        let mut bn = vec![0.0; len];
        for j in 0..len {
            let d1 = knots[j + d] - knots[j];
            let d2 = knots[j + d + 1] - knots[j + 1];
            let t1 = if d1 > 1e-15 {
                (u_val - knots[j]) / d1 * b[j]
            } else {
                0.0
            };
            let t2 = if d2 > 1e-15 {
                (knots[j + d + 1] - u_val) / d2 * b[j + 1]
            } else {
                0.0
            };
            bn[j] = t1 + t2;
        }
        b = bn;
    }
    b
}

/// Gauss-Hermite nodes `z_r` and weights `w_r` for integrating
/// `∫_{-∞}^{∞} f(z) exp(-z^2) dz ≈ Σ w_r f(z_r)` via Golub-Welsch / Newton on `H_n(z)`.
fn ee_gauss_hermite(n: usize) -> (Vec<f64>, Vec<f64>) {
    let n = n.max(2);
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];
    let m = n.div_ceil(2);
    let pim4 = std::f64::consts::PI.powf(-0.25);
    let mut z = 0.0_f64;
    for i in 0..m {
        if i == 0 {
            z = ((2 * n + 1) as f64).sqrt() - 1.85575 * ((2 * n + 1) as f64).powf(-1.0 / 6.0);
        } else if i == 1 {
            z -= 1.14 * (n as f64).powf(0.426) / z;
        } else if i == 2 {
            z = 1.86 * z - 0.86 * nodes[0];
        } else if i == 3 {
            z = 1.91 * z - 0.91 * nodes[1];
        } else {
            z = 2.0 * z - nodes[i - 2];
        }
        let mut pp = 0.0;
        for _ in 0..50 {
            let mut p1 = pim4;
            let mut p2 = 0.0;
            for j in 1..=n {
                let p3 = p2;
                p2 = p1;
                let jf = j as f64;
                p1 = z * (2.0 / jf).sqrt() * p2 - ((jf - 1.0) / jf).sqrt() * p3;
            }
            pp = (2.0 * n as f64).sqrt() * p2;
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() <= 1e-15 {
                break;
            }
        }
        let w = 2.0 / (pp * pp);
        nodes[i] = z;
        nodes[n - 1 - i] = -z;
        weights[i] = w;
        weights[n - 1 - i] = w;
    }
    (nodes, weights)
}

fn ee_uniform(rng: &mut crate::rng::Mt64) -> f64 {
    (rng.next_u64() >> 11) as f64 / 9_007_199_254_740_992.0
}

fn ee_diag_sqrt(m: &[Vec<f64>]) -> Vec<f64> {
    (0..m.len()).map(|i| m[i][i].max(0.0).sqrt()).collect()
}

fn ee_fmt_level(level: f64) -> String {
    coef_table::fmt_level(level)
}

fn ee_fmt_num_col(x: f64, width: usize) -> String {
    if !x.is_finite() {
        return format!("{:>width$}", ".");
    }
    let s = coef_table::fmt_g(x, width.min(9));
    format!("{s:>width$}")
}

fn ee_split_eq_name(full: &str) -> (String, String) {
    match full.split_once(':') {
        Some((eq, nm)) => (eq.to_string(), nm.to_string()),
        None => ("_".to_string(), full.to_string()),
    }
}

fn ee_make_b_matrix(names: &[String], coefs: &[f64]) -> StataMatrix {
    let k = names.len().min(coefs.len());
    let mut col_eqs = Vec::with_capacity(k);
    let mut col_names = Vec::with_capacity(k);
    for nm in names.iter().take(k) {
        let (eq, cn) = ee_split_eq_name(nm);
        col_eqs.push(eq);
        col_names.push(cn);
    }
    StataMatrix {
        rows: 1,
        cols: k,
        data: coefs[..k].to_vec(),
        row_names: vec!["y1".to_string()],
        row_eqs: vec!["_".to_string()],
        col_names,
        col_eqs,
    }
}

fn ee_make_v_matrix(names: &[String], vcov: &[Vec<f64>]) -> StataMatrix {
    let k = names.len();
    let mut eqs = Vec::with_capacity(k);
    let mut cnames = Vec::with_capacity(k);
    for nm in names.iter().take(k) {
        let (eq, cn) = ee_split_eq_name(nm);
        eqs.push(eq);
        cnames.push(cn);
    }
    let mut data = vec![0.0; k * k];
    for r in 0..k {
        for c in 0..k {
            data[r * k + c] = vcov
                .get(r)
                .and_then(|row| row.get(c))
                .copied()
                .unwrap_or(0.0);
        }
    }
    StataMatrix {
        rows: k,
        cols: k,
        data,
        row_names: cnames.clone(),
        row_eqs: eqs.clone(),
        col_names: cnames,
        col_eqs: eqs,
    }
}

fn ee_build_r_table_custom(
    names: &[String],
    coefs: &[f64],
    ses: &[f64],
    t_df: Option<f64>,
    level: f64,
) -> StataMatrix {
    let k = names.len().min(coefs.len()).min(ses.len());
    let alpha = 1.0 - level / 100.0;
    let crit = match t_df {
        Some(df) if df > 0.0 => t_inv_two_sided(alpha, df),
        _ => normal_inv_cdf(1.0 - alpha / 2.0),
    };
    let rows = 9;
    let mut data = vec![0.0; rows * k];
    let mut col_eqs = Vec::with_capacity(k);
    let mut col_names = Vec::with_capacity(k);
    for (j, nm) in names.iter().enumerate().take(k) {
        let (eq, cn) = ee_split_eq_name(nm);
        col_eqs.push(eq);
        col_names.push(cn);
        let b = coefs[j];
        let se = ses[j];
        let (z, p, ll, ul) = if se > 0.0 && se.is_finite() {
            let stat = b / se;
            let pv = match t_df {
                Some(df) if df > 0.0 => t_two_sided_p(stat.abs(), df),
                _ => 2.0 * (1.0 - normal_cdf(stat.abs())),
            };
            (stat, pv, b - crit * se, b + crit * se)
        } else {
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        };
        data[j] = b;
        data[k + j] = se;
        data[2 * k + j] = z;
        data[3 * k + j] = p;
        data[4 * k + j] = ll;
        data[5 * k + j] = ul;
        data[6 * k + j] = t_df.unwrap_or(f64::NAN);
        data[7 * k + j] = crit;
        data[8 * k + j] = 0.0;
    }
    StataMatrix {
        rows,
        cols: k,
        data,
        row_names: vec![
            "b".into(),
            "se".into(),
            "z".into(),
            "pvalue".into(),
            "ll".into(),
            "ul".into(),
            "df".into(),
            "crit".into(),
            "eform".into(),
        ],
        row_eqs: vec!["_".into(); rows],
        col_names,
        col_eqs,
    }
}

fn ee_matrix_rank(v: &[Vec<f64>]) -> usize {
    let p = v.len();
    if p == 0 {
        return 0;
    }
    let (evals, _) = crate::regression::jacobi_eigen_symmetric(v);
    let max_ev = evals.iter().copied().fold(0.0_f64, |a, b| a.max(b.abs()));
    if max_ev <= 0.0 {
        return 0;
    }
    let tol = max_ev * 1e-12;
    evals.iter().filter(|&&e| e > tol).count()
}

/// Numerical central-difference gradient of scalar objective `f`.
fn ee_num_grad<F: Fn(&[f64]) -> f64>(f: &F, x: &[f64]) -> Vec<f64> {
    let p = x.len();
    let mut g = vec![0.0; p];
    let mut xp = x.to_vec();
    for j in 0..p {
        let h = 1e-6 * x[j].abs().max(1.0);
        xp[j] = x[j] + h;
        let fp = f(&xp);
        xp[j] = x[j] - h;
        let fm = f(&xp);
        xp[j] = x[j];
        if fp.is_finite() && fm.is_finite() {
            g[j] = (fp - fm) / (2.0 * h);
        }
    }
    g
}

/// Numerical central-difference Hessian of scalar objective `f` using gradient function `grad`.
fn ee_num_hess_from_grad<G: Fn(&[f64]) -> Vec<f64>>(grad: &G, x: &[f64]) -> Vec<Vec<f64>> {
    let p = x.len();
    let mut hess = vec![vec![0.0; p]; p];
    let mut xp = x.to_vec();
    for j in 0..p {
        let h = 1e-5 * x[j].abs().max(1.0);
        xp[j] = x[j] + h;
        let gp = grad(&xp);
        xp[j] = x[j] - h;
        let gm = grad(&xp);
        xp[j] = x[j];
        for i in 0..p {
            if gp[i].is_finite() && gm[i].is_finite() {
                hess[i][j] = (gp[i] - gm[i]) / (2.0 * h);
            }
        }
    }
    let hess_ref = &hess;
    let sym_pairs: Vec<(usize, usize, f64)> = (0..p)
        .flat_map(|i| ((i + 1)..p).map(move |j| (i, j, 0.5 * (hess_ref[i][j] + hess_ref[j][i]))))
        .collect();
    for (i, j, avg) in sym_pairs {
        hess[i][j] = avg;
        hess[j][i] = avg;
    }
    hess
}

/// Direct central-difference Hessian of scalar objective `f` (fallback when only `f` is given).
fn ee_num_hess<F: Fn(&[f64]) -> f64>(f: &F, x: &[f64]) -> Vec<Vec<f64>> {
    let p = x.len();
    let f0 = f(x);
    let mut hess = vec![vec![0.0; p]; p];
    let h: Vec<f64> = x.iter().map(|&v| 1e-4 * v.abs().max(1.0)).collect();
    let mut xp = x.to_vec();
    for i in 0..p {
        xp[i] = x[i] + h[i];
        let fp = f(&xp);
        xp[i] = x[i] - h[i];
        let fm = f(&xp);
        xp[i] = x[i];
        hess[i][i] = (fp - 2.0 * f0 + fm) / (h[i] * h[i]);
    }
    for i in 0..p {
        for j in (i + 1)..p {
            xp[i] = x[i] + h[i];
            xp[j] = x[j] + h[j];
            let fpp = f(&xp);
            xp[j] = x[j] - h[j];
            let fpm = f(&xp);
            xp[i] = x[i] - h[i];
            let fmm = f(&xp);
            xp[j] = x[j] + h[j];
            let fmp = f(&xp);
            xp[i] = x[i];
            xp[j] = x[j];
            let val = (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j]);
            hess[i][j] = val;
            hess[j][i] = val;
        }
    }
    hess
}

/// Direct central-difference Hessian computed per observation with Kahan summation
/// to avoid catastrophic cancellation when summing many log-likelihood terms.
fn ee_num_hess_per_obs<F: Fn(usize, &[f64]) -> f64>(
    obs_f: &F,
    n_obs: usize,
    x: &[f64],
) -> Vec<Vec<f64>> {
    let p = x.len();
    let h: Vec<f64> = x.iter().map(|&v| 1e-4 * v.abs().max(1.0)).collect();
    let mut hess = vec![vec![0.0; p]; p];
    let mut f0 = vec![0.0; n_obs];
    let mut fp = vec![0.0; n_obs];
    for (i, slot) in f0.iter_mut().enumerate() {
        *slot = obs_f(i, x);
    }
    let mut xp = x.to_vec();
    for a in 0..p {
        let ha = h[a];
        let inv_h2 = 1.0 / (ha * ha);
        xp[a] = x[a] + ha;
        for (i, slot) in fp.iter_mut().enumerate() {
            *slot = obs_f(i, &xp);
        }
        xp[a] = x[a] - ha;
        let mut sum = 0.0;
        let mut c = 0.0;
        for i in 0..n_obs {
            let fm = obs_f(i, &xp);
            let term = (fp[i] - 2.0 * f0[i] + fm) * inv_h2;
            if term.is_finite() {
                let y = term - c;
                let t = sum + y;
                c = (t - sum) - y;
                sum = t;
            }
        }
        xp[a] = x[a];
        hess[a][a] = sum;
    }
    for a in 0..p {
        let ha = h[a];
        for b in (a + 1)..p {
            let hb = h[b];
            let inv_4hh = 1.0 / (4.0 * ha * hb);
            let mut sum = 0.0;
            let mut c = 0.0;
            for i in 0..n_obs {
                xp[a] = x[a] + ha;
                xp[b] = x[b] + hb;
                let fpp = obs_f(i, &xp);
                xp[b] = x[b] - hb;
                let fpm = obs_f(i, &xp);
                xp[a] = x[a] - ha;
                let fmm = obs_f(i, &xp);
                xp[b] = x[b] + hb;
                let fmp = obs_f(i, &xp);
                xp[a] = x[a];
                xp[b] = x[b];
                let term = (fpp - fpm - fmp + fmm) * inv_4hh;
                if term.is_finite() {
                    let y = term - c;
                    let t = sum + y;
                    c = (t - sum) - y;
                    sum = t;
                }
            }
            hess[a][b] = sum;
            hess[b][a] = sum;
        }
    }
    hess
}

/// BFGS quasi-Newton maximizer with backtracking Armijo line search.
/// Returns `(x_opt, f_opt, n_iter)`.
fn ee_bfgs_maximize<F, G>(
    f: &F,
    grad: &G,
    x0: &[f64],
    max_iter: usize,
    tol: f64,
) -> (Vec<f64>, f64, usize)
where
    F: Fn(&[f64]) -> f64,
    G: Fn(&[f64]) -> Vec<f64>,
{
    let p = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    let mut g = grad(&x);
    // Inverse negative Hessian approximation H ≈ (-∇²f)^{-1}, initialized to I.
    let mut h_inv = vec![vec![0.0; p]; p];
    for (i, row) in h_inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let mut iters = 0;
    for iter in 0..max_iter {
        iters = iter;
        let g_inf = g.iter().copied().fold(0.0_f64, |a, b| a.max(b.abs()));
        if g_inf < tol {
            break;
        }
        // Ascent direction d = H * g
        let mut d = vec![0.0; p];
        for i in 0..p {
            let mut s = 0.0;
            for j in 0..p {
                s += h_inv[i][j] * g[j];
            }
            d[i] = s;
        }
        let mut gtd: f64 = g.iter().zip(&d).map(|(gi, di)| gi * di).sum();
        if !gtd.is_finite() || gtd <= 0.0 {
            d = g.clone();
            gtd = g.iter().map(|gi| gi * gi).sum();
            for (i, row) in h_inv.iter_mut().enumerate() {
                for (j, cell) in row.iter_mut().enumerate() {
                    *cell = if i == j { 1.0 } else { 0.0 };
                }
            }
        }
        if gtd <= 1e-24 {
            break;
        }
        // Clamp extreme step sizes to keep parameters in reasonable range
        let d_norm = d.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut alpha = if d_norm > 50.0 { 50.0 / d_norm } else { 1.0 };
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..40 {
            for j in 0..p {
                x_new[j] = x[j] + alpha * d[j];
            }
            f_new = f(&x_new);
            if f_new.is_finite() && f_new >= fx + 1e-4 * alpha * gtd {
                accepted = true;
                break;
            }
            if f_new.is_finite() && f_new > fx + 1e-12 * (1.0 + fx.abs()) && alpha < 1e-3 {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Try plain gradient direction once
            let g_norm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if g_norm > 0.0 {
                let mut step = 1.0 / g_norm.max(1.0);
                for _ in 0..30 {
                    for j in 0..p {
                        x_new[j] = x[j] + step * g[j];
                    }
                    f_new = f(&x_new);
                    if f_new.is_finite() && f_new > fx {
                        accepted = true;
                        break;
                    }
                    step *= 0.5;
                }
            }
            if !accepted {
                break;
            }
        }
        let g_new = grad(&x_new);
        let s: Vec<f64> = (0..p).map(|j| x_new[j] - x[j]).collect();
        let y: Vec<f64> = (0..p).map(|j| g[j] - g_new[j]).collect(); // negative grad diff for maximization
        let sy: f64 = s.iter().zip(&y).map(|(si, yi)| si * yi).sum();
        let step_inf = s.iter().copied().fold(0.0_f64, |a, b| a.max(b.abs()));
        let df = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        g = g_new;
        if sy > 1e-14 * s.iter().map(|v| v * v).sum::<f64>().sqrt() * y.iter().map(|v| v * v).sum::<f64>().sqrt() {
            let rho = 1.0 / sy;
            // H <- (I - rho s y') H (I - rho y s') + rho s s'
            let mut hy = vec![0.0; p];
            for i in 0..p {
                for j in 0..p {
                    hy[i] += h_inv[i][j] * y[j];
                }
            }
            let yhy: f64 = y.iter().zip(&hy).map(|(yi, hyi)| yi * hyi).sum();
            let c1 = rho + rho * rho * yhy;
            for i in 0..p {
                for j in 0..p {
                    h_inv[i][j] += c1 * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
        if step_inf < tol * 1e-2 && df < tol * (1.0 + fx.abs()) {
            break;
        }
    }
    (x, fx, iters)
}

/// Damped Newton-Raphson maximizer with Levenberg-Marquardt ridge fallback.
/// Returns `(x_opt, f_opt, neg_hess_inv, n_iter)`.
fn ee_nr_maximize<F, G, H>(
    f: &F,
    grad: &G,
    hess: &H,
    x0: &[f64],
    max_iter: usize,
    tol: f64,
) -> (Vec<f64>, f64, Vec<Vec<f64>>, usize)
where
    F: Fn(&[f64]) -> f64,
    G: Fn(&[f64]) -> Vec<f64>,
    H: Fn(&[f64]) -> Vec<Vec<f64>>,
{
    ee_nr_maximize_opts(f, grad, hess, x0, max_iter, tol, tol, None)
}

/// Damped Newton-Raphson maximizer with Levenberg-Marquardt ridge fallback and
/// optional scaled-gradient `nrtol` (`g' (-H)^{-1} g < nrtol`) stopping check.
#[allow(clippy::too_many_arguments)]
fn ee_nr_maximize_opts<F, G, H>(
    f: &F,
    grad: &G,
    hess: &H,
    x0: &[f64],
    max_iter: usize,
    tol: f64,
    nrtol_step_tol: f64,
    nrtol: Option<f64>,
) -> (Vec<f64>, f64, Vec<Vec<f64>>, usize)
where
    F: Fn(&[f64]) -> f64,
    G: Fn(&[f64]) -> Vec<f64>,
    H: Fn(&[f64]) -> Vec<Vec<f64>>,
{
    let p = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    let mut iters = 0;
    let g_break_tol = match nrtol {
        Some(nt) => tol.min(nt),
        None => tol,
    };
    for iter in 0..max_iter {
        iters = iter;
        let g = grad(&x);
        let g_inf = g.iter().copied().fold(0.0_f64, |a, b| a.max(b.abs()));
        if g_inf < g_break_tol {
            break;
        }
        let h_mat = hess(&x);
        let mut neg_h = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                neg_h[i][j] = -h_mat[i][j];
            }
        }
        // Try solving (-H) d = g, adding increasing ridge if not positive definite / ascent.
        let mut d_opt = None;
        let mut exact_gtd = None;
        for ridge in [0.0, 1e-8, 1e-6, 1e-4, 1e-2, 1e-1, 1.0, 10.0, 100.0] {
            let mut a = neg_h.clone();
            if ridge > 0.0 {
                for (i, row) in a.iter_mut().enumerate() {
                    let scale = row[i].abs().max(1.0);
                    row[i] += ridge * scale;
                }
            }
            if let Ok(d) = solve_linear_system(&a, &g) {
                let gtd: f64 = g.iter().zip(&d).map(|(gi, di)| gi * di).sum();
                if gtd.is_finite() && gtd > 0.0 {
                    if ridge == 0.0 {
                        exact_gtd = Some(gtd);
                    }
                    d_opt = Some(d);
                    break;
                }
            }
        }
        let d = d_opt.unwrap_or_else(|| g.clone());
        let mut alpha = 1.0;
        let d_norm = d.iter().map(|v| v * v).sum::<f64>().sqrt();
        if d_norm > 50.0 {
            alpha = 50.0 / d_norm;
        }
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..35 {
            for j in 0..p {
                x_new[j] = x[j] + alpha * d[j];
            }
            f_new = f(&x_new);
            if f_new.is_finite() && f_new >= fx - 1e-12 * (1.0 + fx.abs()) && (f_new > fx || alpha < 1e-4) {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
        let step_inf = (0..p).map(|j| (x_new[j] - x[j]).abs()).fold(0.0_f64, f64::max);
        let df = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        let step_ok = step_inf < tol && df < tol * (1.0 + fx.abs());
        let ltol_ok = df < tol.max(1e-7) * (1.0 + fx.abs());
        let converged = match nrtol {
            Some(nt) => {
                let gtd_ok = exact_gtd.is_some_and(|q| q < nt);
                (gtd_ok && (step_inf < nrtol_step_tol || ltol_ok))
                    || (step_ok && (exact_gtd.is_none() || gtd_ok))
            }
            None => step_ok,
        };
        if converged {
            break;
        }
    }
    let h_final = hess(&x);
    let mut neg_h = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..p {
            neg_h[i][j] = -h_final[i][j];
        }
    }
    let vcov = ee_safe_invert_pos(&neg_h);
    (x, fx, vcov, iters)
}

fn ee_safe_invert_pos(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let p = a.len();
    if let Ok(inv) = invert_matrix(a) {
        let ok = (0..p).all(|i| inv[i][i].is_finite() && inv[i][i] >= 0.0);
        if ok {
            return inv;
        }
    }
    for ridge in [1e-10, 1e-8, 1e-6, 1e-4, 1e-2] {
        let mut ar = a.to_vec();
        for (i, row) in ar.iter_mut().enumerate() {
            row[i] += ridge * row[i].abs().max(1.0);
        }
        if let Ok(inv) = invert_matrix(&ar) {
            return inv;
        }
    }
    vec![vec![0.0; p]; p]
}

/// Robust/cluster sandwich covariance from per-observation score vectors `scores[obs][j]`
/// and bread matrix `bread = (-H)^{-1}`.
fn ee_sandwich_from_scores(
    bread: &[Vec<f64>],
    scores: &[Vec<f64>],
    clusters: Option<&[String]>,
    scale_finite: bool,
) -> (Vec<Vec<f64>>, Option<usize>) {
    let p = bread.len();
    let mut meat = vec![vec![0.0; p]; p];
    if let Some(cl_keys) = clusters {
        let mut map: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
        for (i, sc) in scores.iter().enumerate() {
            let entry = map.entry(cl_keys[i].as_str()).or_insert_with(|| vec![0.0; p]);
            for j in 0..p {
                entry[j] += sc[j];
            }
        }
        let g = map.len();
        for sc in map.values() {
            for a in 0..p {
                for b in 0..p {
                    meat[a][b] += sc[a] * sc[b];
                }
            }
        }
        let fac = if scale_finite && g > 1 {
            g as f64 / (g - 1) as f64
        } else {
            1.0
        };
        (sandwich_matrix(bread, &meat, fac), Some(g))
    } else {
        let n = scores.len();
        for sc in scores {
            for a in 0..p {
                for b in 0..p {
                    meat[a][b] += sc[a] * sc[b];
                }
            }
        }
        let fac = if scale_finite && n > 1 {
            n as f64 / (n - 1) as f64
        } else {
            1.0
        };
        (sandwich_matrix(bread, &meat, fac), None)
    }
}

fn ee_row_weight(dataset: &Dataset, row: usize, w: Option<WeightSpec>) -> Option<f64> {
    match w {
        None => Some(1.0),
        Some(ws) => {
            let v = dataset.rows[row][ws.col].as_number()?;
            if v.is_finite() && v > 0.0 {
                Some(v)
            } else {
                None
            }
        }
    }
}

fn ee_extract_value_label(dataset: Option<&Dataset>, var_name: &str, val: f64) -> Option<String> {
    if val.fract().abs() > 1e-9 {
        return None;
    }
    let code = format!("{}", val.round() as i64);
    coef_table::lookup_value_label(dataset, var_name, &code)
}

fn ee_fmt_cat_val(v: f64) -> String {
    if v.fract().abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

/// Compute Wald chi2 test for a slice of parameter indices.
fn ee_wald_chi2(coefs: &[f64], vcov: &[Vec<f64>], idxs: &[usize]) -> Option<(f64, usize)> {
    let q = idxs.len();
    if q == 0 {
        return None;
    }
    let mut sub_v = vec![vec![0.0; q]; q];
    let mut sub_b = vec![0.0; q];
    for (ri, &i) in idxs.iter().enumerate() {
        sub_b[ri] = coefs[i];
        for (ci, &j) in idxs.iter().enumerate() {
            sub_v[ri][ci] = vcov[i][j];
        }
    }
    let sol = solve_linear_system(&sub_v, &sub_b).ok()?;
    let chi2: f64 = sub_b.iter().zip(&sol).map(|(b, s)| b * s).sum();
    if chi2.is_finite() && chi2 >= 0.0 {
        Some((chi2, q))
    } else {
        None
    }
}

/// Commit a `FittedRegression` to `self`, preserving full `eq:name` matrix stripes on `e(b)` and `e(V)`.
fn ee_commit_model(
    interp: &mut Interpreter,
    mut fitted: FittedRegression,
    cmdline: String,
    override_cmd: Option<&str>,
    extra_entries: Vec<(String, Cell)>,
) {
    let names = fitted.param_names();
    let b_mat = ee_make_b_matrix(&names, &fitted.coefs);
    let v_mat = ee_make_v_matrix(&names, &fitted.vcov);
    let r_tab = ee_build_r_table_custom(
        &names,
        &fitted.coefs,
        &fitted.ses,
        if fitted.df_r > 0 && matches!(fitted.kind, ModelKind::Ols | ModelKind::Qreg) {
            Some(fitted.df_r as f64)
        } else {
            None
        },
        interp.level,
    );
    if let Some(c) = override_cmd {
        fitted
            .extra_e
            .insert("cmd".to_string(), Cell::String(c.to_string()));
    }
    fitted
        .extra_e
        .insert("cmdline".to_string(), Cell::String(cmdline.clone()));
    for (k, v) in &extra_entries {
        fitted.extra_e.insert(k.clone(), v.clone());
    }
    let mut eres = fitted.to_e_results();
    if let Some(c) = override_cmd {
        eres.insert("cmd".to_string(), Cell::String(c.to_string()));
    }
    eres.insert("cmdline".to_string(), Cell::String(cmdline));
    for (k, v) in extra_entries {
        eres.insert(k, v);
    }
    interp.e_results = eres;
    interp.b_coefs = Some(fitted.coef_map());
    interp.se_coefs = Some(fitted.se_map());
    interp.r_matrices.insert("table".to_string(), r_tab);
    interp.store_fitted_regression(fitted);
    interp.e_matrices.insert("b".to_string(), b_mat);
    interp.e_matrices.insert("V".to_string(), v_mat);
}

/// Commit a pure e-class model (e.g., `proportion`, `ratio`, `nl`, `nlsur`, `mlexp`, `npregress`)
/// with custom `e(b)` / `e(V)` stripes and `e(sample)` mask.
#[allow(clippy::too_many_arguments)]
fn ee_commit_eclass_only(
    interp: &mut Interpreter,
    names: &[String],
    coefs: &[f64],
    vcov: &[Vec<f64>],
    sample_mask: Vec<bool>,
    t_df: Option<f64>,
    mut eres: HashMap<String, Cell>,
    extra_mats: Vec<(String, StataMatrix)>,
) {
    let ses = ee_diag_sqrt(vcov);
    let b_mat = ee_make_b_matrix(names, coefs);
    let v_mat = ee_make_v_matrix(names, vcov);
    let mut b_map = HashMap::new();
    let mut se_map = HashMap::new();
    for (i, nm) in names.iter().enumerate() {
        b_map.insert(nm.clone(), coefs[i]);
        se_map.insert(nm.clone(), ses[i]);
    }
    let rank = ee_matrix_rank(vcov);
    eres.insert("rank".to_string(), Cell::Number(rank as f64));
    eres.insert("properties".to_string(), Cell::String("b V".to_string()));
    if let Some(df) = t_df {
        eres.insert("df_r".to_string(), Cell::Number(df));
    }
    interp.e_results = eres;
    interp.e_matrices.clear();
    interp.e_matrices.insert("b".to_string(), b_mat);
    interp.e_matrices.insert("V".to_string(), v_mat);
    for (k, m) in extra_mats {
        interp.e_matrices.insert(k, m);
    }
    interp.b_coefs = Some(b_map);
    interp.se_coefs = Some(se_map);
    interp.e_sample = Some(sample_mask);
    interp.last_regression = None;
    interp
        .r_results
        .insert("level".to_string(), Cell::Number(interp.level));
    interp.r_matrices.insert(
        "table".to_string(),
        ee_build_r_table_custom(names, coefs, &ses, t_df, interp.level),
    );
}

// ---------------------------------------------------------------------------
// Lightweight compiled expression AST for `nl`, `nlsur`, and `mlexp`
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
enum EeExpr {
    Num(f64),
    Param(usize),
    Var(usize),
    LinComb(Vec<(usize, Option<DesignTerm>)>), // (param_idx, DesignTerm or None for _cons)
    Neg(Box<EeExpr>),
    BinOp(char, Box<EeExpr>, Box<EeExpr>),
    Func(String, Vec<EeExpr>),
}

fn ee_collect_design_term_cols(term: &DesignTerm, out: &mut Vec<usize>) {
    match term {
        DesignTerm::Continuous(c) | DesignTerm::Indicator { col: c, .. } => {
            if !out.contains(c) {
                out.push(*c);
            }
        }
        DesignTerm::Product(parts) => {
            for p in parts {
                ee_collect_design_term_cols(p, out);
            }
        }
    }
}

impl EeExpr {
    fn eval(&self, theta: &[f64], row: &[Cell]) -> f64 {
        match self {
            EeExpr::Num(v) => *v,
            EeExpr::Param(idx) => theta[*idx],
            EeExpr::Var(col) => row.get(*col).and_then(Cell::as_number).unwrap_or(f64::NAN),
            EeExpr::LinComb(terms) => {
                let mut acc = 0.0;
                for (pi, dt) in terms {
                    let xv = match dt {
                        Some(term) => match term.eval(row) {
                            Some(v) => v,
                            None => return f64::NAN,
                        },
                        None => 1.0,
                    };
                    acc += theta[*pi] * xv;
                }
                acc
            }
            EeExpr::Neg(e) => -e.eval(theta, row),
            EeExpr::BinOp(op, l, r) => {
                let a = l.eval(theta, row);
                let b = r.eval(theta, row);
                match op {
                    '+' => a + b,
                    '-' => a - b,
                    '*' => a * b,
                    '/' => a / b,
                    '^' => a.powf(b),
                    _ => f64::NAN,
                }
            }
            EeExpr::Func(name, args) => {
                let a0 = args.first().map(|e| e.eval(theta, row)).unwrap_or(f64::NAN);
                match name.as_str() {
                    "ln" | "log" => {
                        if a0 > 0.0 {
                            a0.ln()
                        } else {
                            f64::NAN
                        }
                    }
                    "log10" => {
                        if a0 > 0.0 {
                            a0.log10()
                        } else {
                            f64::NAN
                        }
                    }
                    "exp" => a0.exp(),
                    "sqrt" => {
                        if a0 >= 0.0 {
                            a0.sqrt()
                        } else {
                            f64::NAN
                        }
                    }
                    "abs" => a0.abs(),
                    "sin" => a0.sin(),
                    "cos" => a0.cos(),
                    "tan" => a0.tan(),
                    "atan" => a0.atan(),
                    "asin" => a0.asin(),
                    "acos" => a0.acos(),
                    "sinh" => a0.sinh(),
                    "cosh" => a0.cosh(),
                    "tanh" => a0.tanh(),
                    "lngamma" => {
                        if a0 > 0.0 {
                            ln_gamma(a0)
                        } else {
                            f64::NAN
                        }
                    }
                    "gamma" => {
                        if a0 > 0.0 {
                            ln_gamma(a0).exp()
                        } else {
                            f64::NAN
                        }
                    }
                    "normal" => normal_cdf(a0),
                    "lnnormal" => ln_normal_cdf(a0),
                    "invnormal" => normal_inv_cdf(a0),
                    "normalden" => match args.len() {
                        1 => ee_normal_pdf(a0),
                        2 => ee_normal_pdf(a0 - args[1].eval(theta, row)),
                        _ => {
                            let mu = args[1].eval(theta, row);
                            let sd = args[2].eval(theta, row).abs();
                            if sd > 0.0 {
                                ee_normal_pdf((a0 - mu) / sd) / sd
                            } else {
                                f64::NAN
                            }
                        }
                    },
                    "lnnormalden" => match args.len() {
                        1 => -0.5 * (2.0 * std::f64::consts::PI).ln() - 0.5 * a0 * a0,
                        2 => {
                            let d = a0 - args[1].eval(theta, row);
                            -0.5 * (2.0 * std::f64::consts::PI).ln() - 0.5 * d * d
                        }
                        _ => {
                            let mu = args[1].eval(theta, row);
                            let sd = args[2].eval(theta, row).abs();
                            if sd > 0.0 {
                                let z = (a0 - mu) / sd;
                                -0.5 * (2.0 * std::f64::consts::PI).ln() - sd.ln() - 0.5 * z * z
                            } else {
                                f64::NAN
                            }
                        }
                    },
                    "invlogit" | "logistic" => ee_logistic(a0),
                    "logit" => {
                        if a0 > 0.0 && a0 < 1.0 {
                            (a0 / (1.0 - a0)).ln()
                        } else {
                            f64::NAN
                        }
                    }
                    "lnfactorial" => {
                        if a0 >= 0.0 {
                            ln_gamma(a0 + 1.0)
                        } else {
                            f64::NAN
                        }
                    }
                    "lnmvnormalden" | "lnpoisson" => {
                        if args.len() >= 2 {
                            let m = a0;
                            let k = args[1].eval(theta, row);
                            if m > 0.0 && k >= 0.0 {
                                k * m.ln() - m - ln_gamma(k + 1.0)
                            } else {
                                f64::NAN
                            }
                        } else {
                            f64::NAN
                        }
                    }
                    "max" => args
                        .iter()
                        .map(|e| e.eval(theta, row))
                        .fold(f64::NEG_INFINITY, f64::max),
                    "min" => args
                        .iter()
                        .map(|e| e.eval(theta, row))
                        .fold(f64::INFINITY, f64::min),
                    "sign" => {
                        if a0 > 0.0 {
                            1.0
                        } else if a0 < 0.0 {
                            -1.0
                        } else {
                            0.0
                        }
                    }
                    "cond" if args.len() >= 3 => {
                        if a0 != 0.0 && a0.is_finite() {
                            args[1].eval(theta, row)
                        } else {
                            args[2].eval(theta, row)
                        }
                    }
                    _ => f64::NAN,
                }
            }
        }
    }

    fn collect_var_cols(&self, out: &mut Vec<usize>) {
        match self {
            EeExpr::Num(_) | EeExpr::Param(_) => {}
            EeExpr::Var(c) => {
                if !out.contains(c) {
                    out.push(*c);
                }
            }
            EeExpr::LinComb(terms) => {
                for (_, dt) in terms {
                    if let Some(term) = dt {
                        ee_collect_design_term_cols(term, out);
                    }
                }
            }
            EeExpr::Neg(e) => e.collect_var_cols(out),
            EeExpr::BinOp(_, l, r) => {
                l.collect_var_cols(out);
                r.collect_var_cols(out);
            }
            EeExpr::Func(_, args) => {
                for a in args {
                    a.collect_var_cols(out);
                }
            }
        }
    }
}

struct EeExprParser<'a> {
    src: &'a str,
    bytes: &'a [u8],
    pos: usize,
    dataset: &'a Dataset,
    param_names: &'a mut Vec<String>,
    param_inits: &'a mut Vec<f64>,
    param_index: &'a mut HashMap<String, usize>,
    lincombs: &'a mut HashMap<String, Vec<(usize, Option<DesignTerm>)>>,
    power_params: &'a mut Vec<usize>,
    log_params: &'a mut Vec<usize>,
}

impl<'a> EeExprParser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn ensure_param(&mut self, full_name: &str, init_opt: Option<f64>) -> usize {
        if let Some(&idx) = self.param_index.get(full_name) {
            if let Some(iv) = init_opt {
                self.param_inits[idx] = iv;
            }
            return idx;
        }
        let idx = self.param_names.len();
        self.param_names.push(full_name.to_string());
        self.param_inits.push(init_opt.unwrap_or(f64::NAN));
        self.param_index.insert(full_name.to_string(), idx);
        idx
    }

    fn parse_expr(&mut self) -> Result<EeExpr, String> {
        let mut left = self.parse_term()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'+') => {
                    self.pos += 1;
                    let right = self.parse_term()?;
                    left = EeExpr::BinOp('+', Box::new(left), Box::new(right));
                }
                Some(b'-') => {
                    self.pos += 1;
                    let right = self.parse_term()?;
                    left = EeExpr::BinOp('-', Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_term(&mut self) -> Result<EeExpr, String> {
        let mut left = self.parse_power()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some(b'*') => {
                    self.pos += 1;
                    let right = self.parse_power()?;
                    left = EeExpr::BinOp('*', Box::new(left), Box::new(right));
                }
                Some(b'/') => {
                    self.pos += 1;
                    let right = self.parse_power()?;
                    left = EeExpr::BinOp('/', Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_power(&mut self) -> Result<EeExpr, String> {
        let base = self.parse_unary()?;
        self.skip_ws();
        if self.peek() == Some(b'^') {
            self.pos += 1;
            let exp = self.parse_unary()?;
            if let EeExpr::Param(pi) = base {
                if !self.power_params.contains(&pi) {
                    self.power_params.push(pi);
                }
            }
            if let EeExpr::Param(pi) = exp {
                if !self.power_params.contains(&pi) {
                    self.power_params.push(pi);
                }
            }
            Ok(EeExpr::BinOp('^', Box::new(base), Box::new(exp)))
        } else {
            Ok(base)
        }
    }

    fn parse_unary(&mut self) -> Result<EeExpr, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'-') => {
                self.pos += 1;
                Ok(EeExpr::Neg(Box::new(self.parse_unary()?)))
            }
            Some(b'+') => {
                self.pos += 1;
                self.parse_unary()
            }
            _ => self.parse_primary(),
        }
    }

    fn parse_primary(&mut self) -> Result<EeExpr, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'(') => {
                self.pos += 1;
                let e = self.parse_expr()?;
                self.skip_ws();
                if self.peek() != Some(b')') {
                    return Err(format!("unclosed '(' in expression: {}", self.src));
                }
                self.pos += 1;
                Ok(e)
            }
            Some(b'{') => self.parse_brace_param(),
            Some(b) if b.is_ascii_digit() || b == b'.' => {
                let start = self.pos;
                while self.pos < self.bytes.len() {
                    let c = self.bytes[self.pos];
                    if c.is_ascii_digit() || c == b'.' {
                        self.pos += 1;
                    } else if (c == b'e' || c == b'E') && self.pos > start {
                        self.pos += 1;
                        if matches!(self.peek(), Some(b'+') | Some(b'-')) {
                            self.pos += 1;
                        }
                    } else {
                        break;
                    }
                }
                let txt = &self.src[start..self.pos];
                let val = txt
                    .parse::<f64>()
                    .map_err(|_| format!("invalid number '{txt}' in expression"))?;
                Ok(EeExpr::Num(val))
            }
            Some(b) if b.is_ascii_alphabetic() || b == b'_' => {
                let start = self.pos;
                while self.pos < self.bytes.len() {
                    let c = self.bytes[self.pos];
                    if c.is_ascii_alphanumeric() || c == b'_' {
                        self.pos += 1;
                    } else {
                        break;
                    }
                }
                let ident = &self.src[start..self.pos];
                self.skip_ws();
                if self.peek() == Some(b'(') {
                    self.pos += 1;
                    let mut args = Vec::new();
                    self.skip_ws();
                    if self.peek() != Some(b')') {
                        loop {
                            args.push(self.parse_expr()?);
                            self.skip_ws();
                            if self.peek() == Some(b',') {
                                self.pos += 1;
                            } else {
                                break;
                            }
                        }
                    }
                    if self.peek() != Some(b')') {
                        return Err(format!("unclosed function call '{ident}('"));
                    }
                    self.pos += 1;
                    let lname = ident.to_ascii_lowercase();
                    if matches!(lname.as_str(), "ln" | "log" | "lngamma" | "gamma" | "sqrt") {
                        if let Some(EeExpr::Param(pi)) = args.first() {
                            if !self.log_params.contains(pi) {
                                self.log_params.push(*pi);
                            }
                        }
                    }
                    Ok(EeExpr::Func(lname, args))
                } else {
                    let col = self.dataset.column_index(ident)?;
                    Ok(EeExpr::Var(col))
                }
            }
            Some(b) => Err(format!(
                "unexpected character '{}' in expression: {}",
                b as char, self.src
            )),
            None => Err(format!("unexpected end of expression: {}", self.src)),
        }
    }

    fn parse_brace_param(&mut self) -> Result<EeExpr, String> {
        self.pos += 1; // skip '{'
        let start = self.pos;
        let mut depth = 1usize;
        while self.pos < self.bytes.len() && depth > 0 {
            match self.bytes[self.pos] {
                b'{' => depth += 1,
                b'}' => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                _ => {}
            }
            self.pos += 1;
        }
        if depth != 0 {
            return Err(format!("unclosed '{{' in expression: {}", self.src));
        }
        let inner = self.src[start..self.pos].trim();
        self.pos += 1; // skip '}'
        if let Some((eq_raw, vars_raw)) = inner.split_once(':') {
            let eq = eq_raw.trim().to_string();
            let vlist = vars_raw.trim();
            if vlist.is_empty() {
                if let Some(terms) = self.lincombs.get(&eq) {
                    return Ok(EeExpr::LinComb(terms.clone()));
                }
                return Err(format!("undefined substitutable expression {{{eq}:}}"));
            }
            let (vmain_raw, vopts_raw) = split_comma(vlist);
            let vmain = vmain_raw.trim();
            let mut want_nocons = false;
            let mut want_xb = false;
            for opt_tok in vopts_raw
                .split(|c: char| c.is_whitespace() || c == ',')
                .map(str::trim)
                .filter(|s| !s.is_empty())
            {
                let low = opt_tok.to_ascii_lowercase();
                if low == "xb" {
                    want_xb = true;
                } else if "noconstant".starts_with(&low) && low.len() >= 5 {
                    want_nocons = true;
                } else {
                    return Err(rc_err(
                        198,
                        format!("option {opt_tok} not allowed in {{{eq}: ...}}"),
                    ));
                }
            }
            let toks = split_names(vmain);
            if toks.len() == 1 && !want_xb && !want_nocons && self.lincombs.contains_key(&eq) {
                let single = &toks[0];
                if let Some(&pi) = self.param_index.get(&format!("{eq}:{single}")) {
                    return Ok(EeExpr::Param(pi));
                }
                if let Ok(col) = self.dataset.column_index(single) {
                    let canon = &self.dataset.variables[col].name;
                    if let Some(&pi) = self.param_index.get(&format!("{eq}:{canon}")) {
                        return Ok(EeExpr::Param(pi));
                    }
                }
            }
            let all_rows: Vec<usize> = (0..self.dataset.row_count()).collect();
            let mut terms = Vec::new();
            let mut pending_rhs: Vec<String> = Vec::new();
            let flush_rhs = |parser: &mut EeExprParser<'a>,
                             rhs: &mut Vec<String>,
                             out: &mut Vec<(usize, Option<DesignTerm>)>|
             -> Result<(), String> {
                if rhs.is_empty() {
                    return Ok(());
                }
                let (tnames, dterms) = expand_rhs_design(parser.dataset, rhs, &all_rows)?;
                for (tn, dt) in tnames.into_iter().zip(dterms) {
                    let pi = parser.ensure_param(&format!("{eq}:{tn}"), Some(0.0));
                    out.push((pi, Some(dt)));
                }
                rhs.clear();
                Ok(())
            };
            let has_cons = toks.iter().any(|t| t.eq_ignore_ascii_case("_cons"));
            for tok in toks {
                if tok.eq_ignore_ascii_case("_cons") {
                    flush_rhs(self, &mut pending_rhs, &mut terms)?;
                    let pi = self.ensure_param(&format!("{eq}:_cons"), Some(0.0));
                    terms.push((pi, None));
                } else {
                    pending_rhs.push(tok);
                }
            }
            flush_rhs(self, &mut pending_rhs, &mut terms)?;
            if !has_cons && !want_nocons && !eq.eq_ignore_ascii_case("xb") {
                let pi = self.ensure_param(&format!("{eq}:_cons"), Some(0.0));
                terms.push((pi, None));
            }
            self.lincombs.insert(eq.to_string(), terms.clone());
            Ok(EeExpr::LinComb(terms))
        } else if let Some((name_raw, init_raw)) = inner.split_once('=') {
            let nm = name_raw.trim();
            let init_val = init_raw.trim().parse::<f64>().ok();
            let pi = self.ensure_param(&format!("{nm}:_cons"), init_val);
            Ok(EeExpr::Param(pi))
        } else {
            let pi = self.ensure_param(&format!("{inner}:_cons"), None);
            Ok(EeExpr::Param(pi))
        }
    }
}

/// Returns true if a `define(name: body)` body specifies a linear combination
/// varlist (e.g. `x1 x2 x3, noconstant` or `x1, xb`) rather than a general
/// arithmetic subexpression.
fn ee_is_lincomb_define(body: &str) -> bool {
    let trimmed = body.trim();
    if trimmed.is_empty() {
        return false;
    }
    let (vmain, vopts) = split_comma(trimmed);
    let vmain = vmain.trim();
    if vmain.is_empty() {
        return false;
    }
    if vmain
        .chars()
        .any(|c| matches!(c, '+' | '-' | '*' | '/' | '^' | '(' | ')' | '{' | '}' | '='))
    {
        return false;
    }
    let vopts = vopts.trim();
    if !vopts.is_empty() {
        return vopts
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|s| !s.is_empty())
            .all(|tok| {
                let t = tok.to_ascii_lowercase();
                t == "xb" || ("noconstant".starts_with(&t) && t.len() >= 5)
            });
    }
    split_names(vmain).len() >= 2
}

/// Expand `{name:}` references using `define(name: subexpr)` definitions.
/// Linear-combination definitions (`define(lc: x1 x2 x3, noconstant)`) expand
/// only the first `{lc:}` into `{lc: x1 x2 x3, noconstant}` so subsequent
/// `{lc:}` / `{lc:x1}` references resolve via the parser's lincomb table.
fn ee_expand_defines(expr: &str, defs: &HashMap<String, String>) -> String {
    let mut out = expr.to_string();
    let mut expanded_lincombs: std::collections::HashSet<String> = std::collections::HashSet::new();
    for _ in 0..8 {
        let mut changed = false;
        for (name, body) in defs {
            let needle = format!("{{{name}:}}");
            if ee_is_lincomb_define(body) {
                if expanded_lincombs.contains(name) {
                    continue;
                }
                if let Some(pos) = out.find(&needle) {
                    let repl = format!("{{{name}: {body}}}");
                    out.replace_range(pos..pos + needle.len(), &repl);
                    expanded_lincombs.insert(name.clone());
                    changed = true;
                }
            } else if out.contains(&needle) {
                out = out.replace(&needle, &format!("({body})"));
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    out
}

/// Split `eq` into `(depvar, rhs)` at the first top-level `=`.
fn ee_split_eq(eq: &str) -> Result<(String, String), String> {
    let pos = find_top_level_char(eq, '=')
        .ok_or_else(|| format!("equation requires '=': {eq}"))?;
    Ok((eq[..pos].trim().to_string(), eq[pos + 1..].trim().to_string()))
}

// ---------------------------------------------------------------------------
// 1. proportion
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_proportion(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest);
        let (main_no_w, weight_raw) = split_weight_clause(main_raw)?;
        let (varlist_raw, qualifiers) = split_qualifiers(&main_no_w)?;

        let mut over_vars: Vec<String> = Vec::new();
        let mut citype = "logit".to_string();
        let mut percent = false;
        let mut noheader = false;
        let mut coeflegend = false;
        let mut cluster_var: Option<String> = None;
        let mut level = self.level;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["over"]) {
                over_vars = inner.split_whitespace().map(str::to_string).collect();
            } else if let Some(inner) = parse_paren_option(&opt, &["citype", "ci"]) {
                citype = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vt, vr) = split_word(inner.trim());
                match vt.to_ascii_lowercase().as_str() {
                    "analytic" | "anal" => {}
                    "cluster" | "cl" | "clust" => {
                        if vr.trim().is_empty() {
                            return Err(rc_err(198, "vce(cluster) requires a variable name"));
                        }
                        cluster_var = Some(vr.trim().to_string());
                    }
                    other => {
                        return Err(rc_err(198, format!("proportion: vce({other}) not supported")));
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("percent") || opt.eq_ignore_ascii_case("per") {
                percent = true;
            } else if opt.eq_ignore_ascii_case("noheader") || opt.eq_ignore_ascii_case("nohead") {
                noheader = true;
            } else if opt.eq_ignore_ascii_case("coeflegend") {
                coeflegend = true;
            } else if opt.eq_ignore_ascii_case("nolabel")
                || opt.eq_ignore_ascii_case("dofsubpop")
                || opt.eq_ignore_ascii_case("nostdrescale")
                || parse_paren_option(&opt, &["stdize", "stdweight"]).is_some()
            {
                // accepted display/modifier options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let var_tokens = split_names(&varlist_raw);
        if var_tokens.is_empty() {
            return Err(rc_err(100, "proportion requires a varlist"));
        }
        // Each varlist token may be a single variable or an interaction `v1#v2[#...]`.
        let mut term_cols: Vec<Vec<usize>> = Vec::with_capacity(var_tokens.len());
        let mut term_names: Vec<String> = Vec::with_capacity(var_tokens.len());
        let mut all_var_cols: Vec<usize> = Vec::new();
        for tok in &var_tokens {
            let mut cols = Vec::new();
            let mut cnames = Vec::new();
            for part in tok.split('#').filter(|s| !s.is_empty()) {
                let raw_name = part
                    .strip_prefix("i.")
                    .or_else(|| part.strip_prefix("I."))
                    .unwrap_or(part);
                let c = ds.column_index(raw_name)?;
                cols.push(c);
                cnames.push(ds.variables[c].name.clone());
                if !all_var_cols.contains(&c) {
                    all_var_cols.push(c);
                }
            }
            if cols.is_empty() {
                return Err(rc_err(198, format!("invalid variable specification '{tok}'")));
            }
            term_cols.push(cols);
            term_names.push(cnames.join("#"));
        }
        let mut over_cols = Vec::new();
        for ov in &over_vars {
            over_cols.push(ds.column_index(ov)?);
        }
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let cl_col = match &cluster_var {
            Some(cv) => Some(ds.column_index(cv)?),
            None => None,
        };

        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut sample_mask = vec![false; ds.row_count()];
        let mut valid_rows = Vec::new();
        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            if !all_var_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                continue;
            }
            if !over_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                continue;
            }
            if let Some(ws) = wspec {
                if ee_row_weight(ds, r, Some(ws)).is_none() {
                    continue;
                }
            }
            sample_mask[r] = true;
            valid_rows.push(r);
        }
        if valid_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        // Collect sorted unique Cartesian-product levels per term and sorted unique over() tuples.
        let mut term_levels: Vec<Vec<Vec<f64>>> = Vec::with_capacity(term_cols.len());
        for cols in &term_cols {
            let mut per_col: Vec<Vec<f64>> = Vec::with_capacity(cols.len());
            for &c in cols {
                let mut lvls: Vec<f64> = valid_rows
                    .iter()
                    .map(|&r| ds.rows[r][c].as_number().unwrap())
                    .collect();
                lvls.sort_by(f64::total_cmp);
                lvls.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                per_col.push(lvls);
            }
            let mut prod: Vec<Vec<f64>> = vec![Vec::new()];
            for lvls in &per_col {
                let mut next = Vec::with_capacity(prod.len() * lvls.len());
                for prefix in &prod {
                    for &lv in lvls {
                        let mut combo = prefix.clone();
                        combo.push(lv);
                        next.push(combo);
                    }
                }
                prod = next;
            }
            term_levels.push(prod);
        }

        let mut over_keys: Vec<Vec<f64>> = Vec::new();
        let mut row_over_idx: HashMap<usize, usize> = HashMap::with_capacity(valid_rows.len());
        if over_cols.is_empty() {
            over_keys.push(Vec::new());
            for &r in &valid_rows {
                row_over_idx.insert(r, 0);
            }
        } else {
            let mut uniq: Vec<Vec<f64>> = Vec::new();
            for &r in &valid_rows {
                let key: Vec<f64> = over_cols
                    .iter()
                    .map(|&c| ds.rows[r][c].as_number().unwrap())
                    .collect();
                if !uniq.iter().any(|u| {
                    u.len() == key.len()
                        && u.iter().zip(&key).all(|(a, b)| (a - b).abs() < 1e-12)
                }) {
                    uniq.push(key);
                }
            }
            uniq.sort_by(|a, b| {
                for (x, y) in a.iter().zip(b.iter()) {
                    let ord = x.total_cmp(y);
                    if ord != std::cmp::Ordering::Equal {
                        return ord;
                    }
                }
                std::cmp::Ordering::Equal
            });
            for &r in &valid_rows {
                let key: Vec<f64> = over_cols
                    .iter()
                    .map(|&c| ds.rows[r][c].as_number().unwrap())
                    .collect();
                let gi = uniq
                    .iter()
                    .position(|u| {
                        u.len() == key.len()
                            && u.iter().zip(&key).all(|(a, b)| (a - b).abs() < 1e-12)
                    })
                    .unwrap();
                row_over_idx.insert(r, gi);
            }
            over_keys = uniq;
        }
        let g_count = over_keys.len();

        // Build parameter list: for each term v, for each level tuple l, for each over-group g.
        let mut names: Vec<String> = Vec::new();
        let mut b_vec: Vec<f64> = Vec::new();
        let mut freq_vec: Vec<f64> = Vec::new();
        let mut n_sub_vec: Vec<f64> = Vec::new();
        let mut cell_group: Vec<usize> = Vec::new();
        let mut cell_term_idx: Vec<usize> = Vec::new();
        let mut cell_levels: Vec<Vec<f64>> = Vec::new();
        let mut display_labels: Vec<(String, String)> = Vec::new(); // (header_eq, row_label)

        let mut group_w = vec![0.0_f64; g_count];
        let mut group_n = vec![0usize; g_count];
        for &r in &valid_rows {
            let g = row_over_idx[&r];
            let w = ee_row_weight(ds, r, wspec).unwrap_or(1.0);
            group_w[g] += w;
            group_n[g] += 1;
        }
        let total_w: f64 = group_w.iter().sum();

        let over_group_code = |g: usize| -> String {
            over_keys[g]
                .iter()
                .enumerate()
                .map(|(oi, &val)| format!("{}.{}", ee_fmt_cat_val(val), ds.variables[over_cols[oi]].name))
                .collect::<Vec<_>>()
                .join("#")
        };
        let over_group_label = |g: usize| -> String {
            over_keys[g]
                .iter()
                .enumerate()
                .map(|(oi, &val)| {
                    let oname = &ds.variables[over_cols[oi]].name;
                    ee_extract_value_label(Some(ds), oname, val)
                        .unwrap_or_else(|| ee_fmt_cat_val(val))
                })
                .collect::<Vec<_>>()
                .join(" ")
        };
        let matches_cell = |r: usize, cols: &[usize], lvls: &[f64]| -> bool {
            cols.iter()
                .zip(lvls.iter())
                .all(|(&c, &lv)| (ds.rows[r][c].as_number().unwrap() - lv).abs() < 1e-12)
        };

        for (vi, cols) in term_cols.iter().enumerate() {
            let tname = term_names[vi].clone();
            let header = if over_cols.is_empty() {
                tname.clone()
            } else {
                format!("{tname}@{}", over_vars.join("#"))
            };
            for lvls in &term_levels[vi] {
                let term_code = cols
                    .iter()
                    .zip(lvls.iter())
                    .map(|(&c, &lv)| format!("{}.{}", ee_fmt_cat_val(lv), ds.variables[c].name))
                    .collect::<Vec<_>>()
                    .join("#");
                let lvl_lbl = cols
                    .iter()
                    .zip(lvls.iter())
                    .map(|(&c, &lv)| {
                        let vn = &ds.variables[c].name;
                        ee_extract_value_label(Some(ds), vn, lv)
                            .unwrap_or_else(|| ee_fmt_cat_val(lv))
                    })
                    .collect::<Vec<_>>()
                    .join("#");
                for (g, &gw) in group_w.iter().enumerate().take(g_count) {
                    let mut w_cell = 0.0_f64;
                    for &r in &valid_rows {
                        if row_over_idx[&r] == g && matches_cell(r, cols, lvls) {
                            w_cell += ee_row_weight(ds, r, wspec).unwrap_or(1.0);
                        }
                    }
                    let p_hat = if gw > 0.0 {
                        w_cell / gw
                    } else {
                        0.0
                    };
                    let pname = if over_cols.is_empty() {
                        term_code.clone()
                    } else {
                        format!("{term_code}@{}", over_group_code(g))
                    };
                    let rlabel = if over_cols.is_empty() {
                        lvl_lbl.clone()
                    } else {
                        format!("{lvl_lbl} {}", over_group_label(g))
                    };
                    names.push(pname);
                    b_vec.push(p_hat);
                    freq_vec.push(w_cell);
                    n_sub_vec.push(gw);
                    cell_group.push(g);
                    cell_term_idx.push(vi);
                    cell_levels.push(lvls.clone());
                    display_labels.push((header.clone(), rlabel));
                }
            }
        }

        let p = names.len();
        let mut vcov = vec![vec![0.0; p]; p];
        let mut n_clust_opt: Option<usize> = None;
        let use_linearized =
            cl_col.is_some() || matches!(wspec.map(|w| w.kind), Some(WeightKind::PWeight));

        if use_linearized {
            let mut cluster_scores: BTreeMap<String, Vec<f64>> = BTreeMap::new();
            for &r in &valid_rows {
                let g = row_over_idx[&r];
                let w = ee_row_weight(ds, r, wspec).unwrap_or(1.0);
                let wg = group_w[g];
                let ckey = match cl_col {
                    Some(cc) => format_cell_for_display(&ds.rows[r][cc]),
                    None => r.to_string(),
                };
                let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for idx in 0..p {
                    if cell_group[idx] == g {
                        let ind = if matches_cell(r, &term_cols[cell_term_idx[idx]], &cell_levels[idx]) {
                            1.0
                        } else {
                            0.0
                        };
                        sc[idx] += w * (ind - b_vec[idx]) / wg;
                    }
                }
            }
            let m_cl = cluster_scores.len();
            if cl_col.is_some() {
                n_clust_opt = Some(m_cl);
            }
            let fac = if m_cl > 1 {
                m_cl as f64 / (m_cl - 1) as f64
            } else {
                1.0
            };
            for sc in cluster_scores.values() {
                for a in 0..p {
                    for b in 0..p {
                        vcov[a][b] += fac * sc[a] * sc[b];
                    }
                }
            }
        } else {
            // Exact Stata analytic multinomial covariance: Cov(p_a, p_b) = (E[I_a I_b] - p_a p_b) / W_g
            // within the same over() group g (0 across different groups).
            for &r in &valid_rows {
                let g = row_over_idx[&r];
                let w = ee_row_weight(ds, r, wspec).unwrap_or(1.0);
                let wg = group_w[g];
                if wg <= 0.0 {
                    continue;
                }
                let inv_wg2 = w / (wg * wg);
                for a in 0..p {
                    if cell_group[a] != g {
                        continue;
                    }
                    let ia = if matches_cell(r, &term_cols[cell_term_idx[a]], &cell_levels[a]) {
                        1.0
                    } else {
                        0.0
                    };
                    let da = ia - b_vec[a];
                    for b in a..p {
                        if cell_group[b] != g {
                            continue;
                        }
                        let ib = if matches_cell(r, &term_cols[cell_term_idx[b]], &cell_levels[b]) {
                            1.0
                        } else {
                            0.0
                        };
                        vcov[a][b] += inv_wg2 * da * (ib - b_vec[b]);
                    }
                }
            }
            let lower_vals: Vec<Vec<f64>> = (0..p)
                .map(|a| (0..a).map(|b| vcov[b][a]).collect())
                .collect();
            for (row, vals) in vcov.iter_mut().zip(lower_vals) {
                row[..vals.len()].copy_from_slice(&vals);
            }
        }

        let n_obs_eff = if matches!(wspec.map(|w| w.kind), Some(WeightKind::FWeight)) {
            total_w.round() as usize
        } else {
            valid_rows.len()
        };
        let df_r = match n_clust_opt {
            Some(g) => g.saturating_sub(1),
            None => n_obs_eff.saturating_sub(1),
        };
        let ses = ee_diag_sqrt(&vcov);
        let alpha = 1.0 - level / 100.0;
        let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
        let t_crit = if df_r > 0 {
            t_inv_two_sided(alpha, df_r as f64)
        } else {
            z_crit
        };

        let title = if percent {
            "Percent estimation"
        } else {
            "Proportion estimation"
        };
        let ci_label = match citype.as_str() {
            "normal" | "wald" => "Wald",
            "wilson" => "Wilson",
            "agresti" => "Agresti-Coull",
            "exact" => "Exact",
            "jeffreys" => "Jeffreys",
            _ => "Logit",
        };

        if !quiet {
            if !noheader {
                let obs_s = coef_table::fmt_int_commas(n_obs_eff);
                println!("{title:<48}Number of obs = {obs_s:>6}");
                println!();
            }
            let mult = if percent { 100.0 } else { 1.0 };
            let col_head = if percent { "Percent" } else { "Proportion" };
            if coeflegend {
                println!("{}", "-".repeat(78));
                println!("{:>18} {:>11}   Legend", "", col_head);
                println!("{}", "-".repeat(78));
                let mut last_eq = String::new();
                for i in 0..p {
                    let (ref eq, ref lbl) = display_labels[i];
                    if eq != &last_eq {
                        println!("{eq:>18}");
                        last_eq = eq.clone();
                    }
                    let phat = b_vec[i];
                    let val_s = if percent {
                        format!("{:>11.2}", phat * mult)
                    } else {
                        ee_fmt_num_col(phat, 11)
                    };
                    println!("{lbl:>18} {val_s}   _b[{}]", names[i]);
                }
                println!("{}", "-".repeat(78));
            } else {
                let lvl_txt = ee_fmt_level(level);
                let ci_hdr = format!("[{lvl_txt}% conf. interval]");
                println!("{:>52}{ci_label}", "");
                println!("{}", "-".repeat(78));
                println!(
                    "{:>18} {:>11} {:>11}     {ci_hdr}",
                    "", col_head, "Std. err."
                );
                println!("{}", "-".repeat(78));
                let mut last_eq = String::new();
                for i in 0..p {
                    let (ref eq, ref lbl) = display_labels[i];
                    if eq != &last_eq {
                        println!("{eq:>18}");
                        last_eq = eq.clone();
                    }
                    let phat = b_vec[i];
                    let se = ses[i];
                    let n_g = n_sub_vec[i];
                    if phat <= 0.0 || se <= 0.0 {
                        let val_s = if percent {
                            format!("{:>11.2}", phat * mult)
                        } else {
                            ee_fmt_num_col(phat, 11)
                        };
                        println!("{lbl:>18} {val_s}  (no observations)");
                        continue;
                    }
                    let (lb, ub) = ee_proportion_ci(
                        phat,
                        se,
                        n_g,
                        alpha,
                        t_crit,
                        z_crit,
                        use_linearized,
                        &citype,
                    );
                    if percent {
                        println!(
                            "{lbl:>18} {:>11.2} {:>11.2}   {:>11.2} {:>11.2}",
                            phat * 100.0,
                            se * 100.0,
                            lb * 100.0,
                            ub * 100.0
                        );
                    } else {
                        println!(
                            "{lbl:>18} {} {}   {} {}",
                            ee_fmt_num_col(phat, 11),
                            ee_fmt_num_col(se, 11),
                            ee_fmt_num_col(lb, 11),
                            ee_fmt_num_col(ub, 11)
                        );
                    }
                }
                println!("{}", "-".repeat(78));
            }
        }

        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("proportion".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("proportion {rest}")));
        eres.insert("title".to_string(), Cell::String(title.to_string()));
        eres.insert("varlist".to_string(), Cell::String(term_names.join(" ")));
        eres.insert("estat_cmd".to_string(), Cell::String("proportion_estat".to_string()));
        eres.insert("marginsnotok".to_string(), Cell::String("stdp".to_string()));
        eres.insert("N".to_string(), Cell::Number(n_obs_eff as f64));
        eres.insert("k_eq".to_string(), Cell::Number(term_cols.len() as f64));
        eres.insert("N_over".to_string(), Cell::Number(g_count as f64));
        if !over_vars.is_empty() {
            eres.insert("over".to_string(), Cell::String(over_vars.join(" ")));
        }
        eres.insert(
            "vce".to_string(),
            Cell::String(if cl_col.is_some() { "cluster" } else { "analytic" }.to_string()),
        );
        if let Some(g) = n_clust_opt {
            eres.insert("N_clust".to_string(), Cell::Number(g as f64));
            if let Some(cv) = cluster_var {
                eres.insert("clustvar".to_string(), Cell::String(cv));
            }
        }
        let n_mat = StataMatrix {
            rows: 1,
            cols: p,
            data: n_sub_vec.clone(),
            row_names: vec!["r1".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: names.clone(),
            col_eqs: vec!["_".to_string(); p],
        };
        let freq_mat = StataMatrix {
            rows: 1,
            cols: p,
            data: freq_vec,
            row_names: vec!["r1".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: names.clone(),
            col_eqs: vec!["_".to_string(); p],
        };
        let error_mat = StataMatrix {
            rows: 1,
            cols: p,
            data: vec![0.0; p],
            row_names: vec!["r1".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: names.clone(),
            col_eqs: vec!["_".to_string(); p],
        };
        ee_commit_eclass_only(
            self,
            &names,
            &b_vec,
            &vcov,
            sample_mask,
            Some(df_r as f64),
            eres,
            vec![
                ("_N".to_string(), n_mat),
                ("freq".to_string(), freq_mat),
                ("error".to_string(), error_mat),
            ],
        );
        // Update r(table) ll/ul rows to match the active CI type (default logit).
        if let Some(rt) = self.r_matrices.get_mut("table") {
            if rt.rows >= 6 && rt.cols == p {
                for j in 0..p {
                    let phat = b_vec[j];
                    let se = ses[j];
                    if phat > 0.0 && se > 0.0 && se.is_finite() {
                        let (lb, ub) = ee_proportion_ci(
                            phat,
                            se,
                            n_sub_vec[j],
                            alpha,
                            t_crit,
                            z_crit,
                            use_linearized,
                            &citype,
                        );
                        rt.data[4 * p + j] = lb;
                        rt.data[5 * p + j] = ub;
                    } else {
                        rt.data[4 * p + j] = f64::NAN;
                        rt.data[5 * p + j] = f64::NAN;
                    }
                }
            }
        }
        Ok(())
    }
}

#[allow(clippy::too_many_arguments)]
fn ee_proportion_ci(
    p: f64,
    se: f64,
    n: f64,
    alpha: f64,
    t_crit: f64,
    z_crit: f64,
    use_linearized: bool,
    citype: &str,
) -> (f64, f64) {
    let n_eff_nonwald = || -> f64 {
        if use_linearized && se > 0.0 && t_crit > 0.0 {
            let ratio = z_crit / t_crit;
            (p * (1.0 - p) / (se * se)) * ratio * ratio
        } else {
            n
        }
    };
    match citype {
        "normal" | "wald" => ((p - t_crit * se).clamp(0.0, 1.0), (p + t_crit * se).clamp(0.0, 1.0)),
        "wilson" => {
            let z2 = z_crit * z_crit;
            let n_eff = n_eff_nonwald();
            let denom = 1.0 + z2 / n_eff;
            let center = (p + z2 / (2.0 * n_eff)) / denom;
            let half =
                z_crit * ((p * (1.0 - p) / n_eff + z2 / (4.0 * n_eff * n_eff)).max(0.0)).sqrt()
                    / denom;
            ((center - half).clamp(0.0, 1.0), (center + half).clamp(0.0, 1.0))
        }
        "agresti" => {
            let z2 = z_crit * z_crit;
            let n_eff = n_eff_nonwald();
            let n_t = n_eff + z2;
            let p_t = (p * n_eff + 0.5 * z2) / n_t;
            let half = z_crit * (p_t * (1.0 - p_t) / n_t).max(0.0).sqrt();
            ((p_t - half).clamp(0.0, 1.0), (p_t + half).clamp(0.0, 1.0))
        }
        "exact" => {
            let n_eff = n_eff_nonwald();
            let k = p * n_eff;
            let lb = if k <= 0.0 {
                0.0
            } else {
                ee_beta_inv(alpha / 2.0, k, n_eff - k + 1.0)
            };
            let ub = if k >= n_eff {
                1.0
            } else {
                ee_beta_inv(1.0 - alpha / 2.0, k + 1.0, n_eff - k)
            };
            (lb, ub)
        }
        "jeffreys" => {
            let n_eff = n_eff_nonwald();
            let k = p * n_eff;
            let lb = ee_beta_inv(alpha / 2.0, k + 0.5, n_eff - k + 0.5);
            let ub = ee_beta_inv(1.0 - alpha / 2.0, k + 0.5, n_eff - k + 0.5);
            (lb, ub)
        }
        _ => {
            // Logit-transformed CI (Stata 19 default)
            if p <= 0.0 || p >= 1.0 || se <= 0.0 {
                return (p.clamp(0.0, 1.0), p.clamp(0.0, 1.0));
            }
            let eta = (p / (1.0 - p)).ln();
            let se_logit = se / (p * (1.0 - p));
            (ee_logistic(eta - t_crit * se_logit), ee_logistic(eta + t_crit * se_logit))
        }
    }
}

fn ee_beta_inv(p: f64, a: f64, b: f64) -> f64 {
    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let cdf = reg_incomplete_beta(mid, a, b);
        if cdf < p {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-12 {
            break;
        }
    }
    0.5 * (lo + hi)
}

// ---------------------------------------------------------------------------
// 2. ratio
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_ratio(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest);
        let (main_no_w, weight_raw) = split_weight_clause(main_raw)?;
        let (specs_raw, qualifiers) = split_qualifiers(&main_no_w)?;

        let mut over_vars: Vec<String> = Vec::new();
        let mut cluster_var: Option<String> = None;
        let mut noheader = false;
        let mut nolegend = false;
        let mut level = self.level;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["over"]) {
                over_vars = inner.split_whitespace().map(str::to_string).collect();
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vt, vr) = split_word(inner.trim());
                match vt.to_ascii_lowercase().as_str() {
                    "linearized" | "lin" | "analytic" => {}
                    "cluster" | "cl" | "clust" => {
                        if vr.trim().is_empty() {
                            return Err(rc_err(198, "vce(cluster) requires a variable name"));
                        }
                        cluster_var = Some(vr.trim().to_string());
                    }
                    other => return Err(rc_err(198, format!("ratio: vce({other}) not supported"))),
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("noheader") || opt.eq_ignore_ascii_case("nohead") {
                noheader = true;
                nolegend = true;
            } else if opt.eq_ignore_ascii_case("nolegend") || opt.eq_ignore_ascii_case("noleg") {
                nolegend = true;
            } else if opt.eq_ignore_ascii_case("nolabel")
                || opt.eq_ignore_ascii_case("coeflegend")
                || opt.eq_ignore_ascii_case("dofsubpop")
                || opt.eq_ignore_ascii_case("nostdrescale")
                || parse_paren_option(&opt, &["stdize", "stdweight"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        // Parse ratio specifications: `[name:] num/den` or `([name:] num/den) (...)`
        let trimmed = specs_raw.trim();
        let raw_items: Vec<String> = if trimmed.starts_with('(') {
            split_parenthesized_exprs(trimmed)?
        } else {
            vec![trimmed.to_string()]
        };
        let mut specs: Vec<(String, String, String)> = Vec::new();
        for (idx, item) in raw_items.iter().enumerate() {
            let (name, expr) = if let Some((nm, rhs)) = item.split_once(':') {
                (nm.trim().to_string(), rhs.trim().to_string())
            } else {
                (format!("_ratio_{}", idx + 1), item.trim().to_string())
            };
            let (num, den) = if let Some((n, d)) = expr.split_once('/') {
                (n.trim().to_string(), d.trim().to_string())
            } else {
                let parts = split_names(&expr);
                if parts.len() != 2 {
                    return Err(rc_err(198, format!("invalid ratio specification: {item}")));
                }
                (parts[0].clone(), parts[1].clone())
            };
            specs.push((name, num, den));
        }
        if specs.is_empty() {
            return Err(rc_err(100, "ratio requires at least one numerator/denominator pair"));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut spec_cols: Vec<(String, usize, usize, String, String)> = Vec::new();
        for (name, num, den) in &specs {
            let nc = ds.column_index(num)?;
            let dc = ds.column_index(den)?;
            spec_cols.push((
                name.clone(),
                nc,
                dc,
                ds.variables[nc].name.clone(),
                ds.variables[dc].name.clone(),
            ));
        }
        let mut over_cols = Vec::new();
        for ov in &over_vars {
            over_cols.push(ds.column_index(ov)?);
        }
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let cl_col = match &cluster_var {
            Some(cv) => Some(ds.column_index(cv)?),
            None => None,
        };

        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut sample_mask = vec![false; ds.row_count()];
        let mut valid_rows = Vec::new();
        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            let ok_vars = spec_cols.iter().all(|&(_, nc, dc, _, _)| {
                ds.rows[r][nc].as_number().is_some() && ds.rows[r][dc].as_number().is_some()
            });
            let ok_over = over_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some());
            if !ok_vars || !ok_over {
                continue;
            }
            if let Some(ws) = wspec {
                if ee_row_weight(ds, r, Some(ws)).is_none() {
                    continue;
                }
            }
            sample_mask[r] = true;
            valid_rows.push(r);
        }
        if valid_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        // Over groups
        let mut over_keys: Vec<Vec<f64>> = Vec::new();
        let mut row_over_idx: HashMap<usize, usize> = HashMap::with_capacity(valid_rows.len());
        if over_cols.is_empty() {
            over_keys.push(Vec::new());
            for &r in &valid_rows {
                row_over_idx.insert(r, 0);
            }
        } else {
            for &r in &valid_rows {
                let key: Vec<f64> = over_cols
                    .iter()
                    .map(|&c| ds.rows[r][c].as_number().unwrap())
                    .collect();
                if let Some(pos) = over_keys.iter().position(|u| {
                    u.iter().zip(&key).all(|(a, b)| (a - b).abs() < 1e-12)
                }) {
                    row_over_idx.insert(r, pos);
                } else {
                    row_over_idx.insert(r, over_keys.len());
                    over_keys.push(key);
                }
            }
        }
        let mut names = Vec::new();
        let mut b_vec = Vec::new();
        let mut den_totals = Vec::new();
        let mut cell_spec = Vec::new();
        let mut cell_group = Vec::new();

        for (si, (sname, nc, dc, _, _)) in spec_cols.iter().enumerate() {
            for (g, key_vals) in over_keys.iter().enumerate() {
                let mut sum_y = 0.0;
                let mut sum_x = 0.0;
                for &r in &valid_rows {
                    if row_over_idx[&r] == g {
                        let w = ee_row_weight(ds, r, wspec).unwrap_or(1.0);
                        sum_y += w * ds.rows[r][*nc].as_number().unwrap();
                        sum_x += w * ds.rows[r][*dc].as_number().unwrap();
                    }
                }
                let r_hat = if sum_x.abs() > 0.0 { sum_y / sum_x } else { f64::NAN };
                let pname = if over_cols.is_empty() {
                    sname.clone()
                } else {
                    let gkey = key_vals
                        .iter()
                        .enumerate()
                        .map(|(oi, &v)| format!("{}.{}", ee_fmt_cat_val(v), ds.variables[over_cols[oi]].name))
                        .collect::<Vec<_>>()
                        .join("#");
                    format!("{sname}@{gkey}")
                };
                names.push(pname);
                b_vec.push(r_hat);
                den_totals.push(sum_x);
                cell_spec.push(si);
                cell_group.push(g);
            }
        }

        let p = names.len();
        let mut cluster_scores: BTreeMap<String, Vec<f64>> = BTreeMap::new();
        for &r in &valid_rows {
            let g = row_over_idx[&r];
            let w = ee_row_weight(ds, r, wspec).unwrap_or(1.0);
            let ckey = match cl_col {
                Some(cc) => format_cell_for_display(&ds.rows[r][cc]),
                None => r.to_string(),
            };
            let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
            for idx in 0..p {
                if cell_group[idx] == g {
                    let (_, nc, dc, _, _) = spec_cols[cell_spec[idx]];
                    let y = ds.rows[r][nc].as_number().unwrap();
                    let x = ds.rows[r][dc].as_number().unwrap();
                    let den = den_totals[idx];
                    if den.abs() > 0.0 {
                        sc[idx] += w * (y - b_vec[idx] * x) / den;
                    }
                }
            }
        }
        let m_cl = cluster_scores.len();
        let fac = if m_cl > 1 {
            m_cl as f64 / (m_cl - 1) as f64
        } else {
            1.0
        };
        let mut vcov = vec![vec![0.0; p]; p];
        for sc in cluster_scores.values() {
            for a in 0..p {
                for b in 0..p {
                    vcov[a][b] += fac * sc[a] * sc[b];
                }
            }
        }

        let n_obs = valid_rows.len();
        let df_r = m_cl.saturating_sub(1);
        let ses = ee_diag_sqrt(&vcov);
        let alpha = 1.0 - level / 100.0;
        let t_crit = if df_r > 0 {
            t_inv_two_sided(alpha, df_r as f64)
        } else {
            normal_inv_cdf(1.0 - alpha / 2.0)
        };

        if !quiet {
            if !noheader {
                let obs_s = coef_table::fmt_int_commas(n_obs);
                println!("{:<48}Number of obs = {obs_s:>6}", "Ratio estimation");
            }
            if !nolegend {
                for (sname, _, _, nn, dn) in &spec_cols {
                    println!("{sname:>14}: {nn}/{dn}");
                }
            }
            println!();
            let lvl_txt = ee_fmt_level(level);
            println!("{:>29}Linearized", "");
            println!("{}", "-".repeat(78));
            println!(
                "{:>14} {:>11} {:>11}     [{lvl_txt}% conf. interval]",
                "", "Ratio", "std. err."
            );
            println!("{}", "-".repeat(78));
            for i in 0..p {
                let lb = b_vec[i] - t_crit * ses[i];
                let ub = b_vec[i] + t_crit * ses[i];
                println!(
                    "{:>14} {} {}   {} {}",
                    names[i],
                    ee_fmt_num_col(b_vec[i], 11),
                    ee_fmt_num_col(ses[i], 11),
                    ee_fmt_num_col(lb, 11),
                    ee_fmt_num_col(ub, 11),
                );
            }
            println!("{}", "-".repeat(78));
        }

        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("ratio".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("ratio {rest}")));
        eres.insert("title".to_string(), Cell::String("Ratio estimation".to_string()));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("k_eq".to_string(), Cell::Number(spec_cols.len() as f64));
        eres.insert(
            "namelist".to_string(),
            Cell::String(spec_cols.iter().map(|s| s.0.clone()).collect::<Vec<_>>().join(" ")),
        );
        eres.insert("vce".to_string(), Cell::String("linearized".to_string()));
        eres.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        if cl_col.is_some() {
            eres.insert("N_clust".to_string(), Cell::Number(m_cl as f64));
            if let Some(cv) = cluster_var {
                eres.insert("clustvar".to_string(), Cell::String(cv));
            }
        }
        ee_commit_eclass_only(
            self,
            &names,
            &b_vec,
            &vcov,
            sample_mask,
            Some(df_r as f64),
            eres,
            Vec::new(),
        );
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 3. vwls (Variance-weighted least squares)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_vwls(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("vwls", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let sd_var = opts.value(&["sd"]);
        opts.accept_value(&["level", "l"]);
        opts.accept_flag(&["coeflegend"]);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main_raw)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "vwls requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let sd_col = match &sd_var {
            Some(sv) => Some(ds.column_index(sv)?),
            None => None,
        };
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };

        let k_x = terms.len();
        let p = k_x + if noconstant { 0 } else { 1 };
        let mut sample_mask = vec![false; ds.row_count()];

        // Build (y, x_row, inv_var) observations.
        let mut y_vec: Vec<f64> = Vec::new();
        let mut x_mat: Vec<Vec<f64>> = Vec::new();
        let mut w_vec: Vec<f64> = Vec::new();
        let mut n_obs_reported: usize = 0;

        if let Some(sc) = sd_col {
            for &r in &row_indices {
                let Some(y) = ds.rows[r][depvar_col].as_number() else {
                    continue;
                };
                let Some(s) = ds.rows[r][sc].as_number() else {
                    continue;
                };
                if !s.is_finite() || s <= 0.0 {
                    continue;
                }
                let mut x = Vec::with_capacity(p);
                let mut ok = true;
                for term in &terms {
                    match term.eval(&ds.rows[r]) {
                        Some(v) => x.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                if !noconstant {
                    x.push(1.0);
                }
                sample_mask[r] = true;
                y_vec.push(y);
                x_mat.push(x);
                w_vec.push(1.0 / (s * s));
            }
            n_obs_reported = y_vec.len();
        } else {
            // Grouped categorical VWLS: group by all X rows, compute mean and sd/sqrt(n).
            let mut groups: BTreeMap<String, (Vec<f64>, Vec<f64>, f64)> = BTreeMap::new();
            for &r in &row_indices {
                let Some(y) = ds.rows[r][depvar_col].as_number() else {
                    continue;
                };
                let fw = ee_row_weight(ds, r, wspec).unwrap_or(1.0);
                let mut x = Vec::with_capacity(p);
                let mut ok = true;
                for term in &terms {
                    match term.eval(&ds.rows[r]) {
                        Some(v) => x.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                if !noconstant {
                    x.push(1.0);
                }
                let key = x
                    .iter()
                    .map(|v| format!("{v:.12}"))
                    .collect::<Vec<_>>()
                    .join("|");
                sample_mask[r] = true;
                let entry = groups.entry(key).or_insert_with(|| (x, Vec::new(), 0.0));
                entry.1.push(y);
                entry.2 += fw;
                n_obs_reported += fw.round() as usize;
            }
            for (x, ys, sum_w) in groups.into_values() {
                if ys.len() < 2 {
                    continue;
                }
                let n = ys.len() as f64;
                let mean = ys.iter().sum::<f64>() / n;
                let var = ys.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
                if var > 0.0 {
                    y_vec.push(mean);
                    x_mat.push(x);
                    w_vec.push(sum_w / var);
                }
            }
        }

        let n_eff = y_vec.len();
        if n_eff < p {
            return Err(rc_err(2001, "insufficient observations for vwls"));
        }

        // X' W X and X' W y
        let mut xwx = vec![vec![0.0; p]; p];
        let mut xwy = vec![0.0; p];
        for i in 0..n_eff {
            let wi = w_vec[i];
            for a in 0..p {
                xwy[a] += wi * x_mat[i][a] * y_vec[i];
                for b in 0..p {
                    xwx[a][b] += wi * x_mat[i][a] * x_mat[i][b];
                }
            }
        }
        let vcov = invert_matrix(&xwx)?;
        let coefs = solve_linear_system(&xwx, &xwy)?;
        let ses = ee_diag_sqrt(&vcov);

        // Goodness-of-fit chi2 = sum_i w_i * (y_i - x_i' beta)^2
        let mut chi2_gf = 0.0;
        for i in 0..n_eff {
            let yhat: f64 = x_mat[i].iter().zip(&coefs).map(|(x, b)| x * b).sum();
            let res = y_vec[i] - yhat;
            chi2_gf += w_vec[i] * res * res;
        }
        let df_gf = n_eff.saturating_sub(p);
        let p_gf = if df_gf > 0 {
            chi2_sf(chi2_gf, df_gf as f64)
        } else {
            f64::NAN
        };

        // Model Wald chi2 on all non-constant coefficients
        let slope_idxs: Vec<usize> = (0..k_x).collect();
        let (chi2_m, df_m) = ee_wald_chi2(&coefs, &vcov, &slope_idxs).unwrap_or((0.0, slope_idxs.len()));
        let p_m = if df_m > 0 {
            chi2_sf(chi2_m, df_m as f64)
        } else {
            f64::NAN
        };

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names,
            terms,
            coefs: coefs.clone(),
            ses: ses.clone(),
            vcov: vcov.clone(),
            noconstant,
            sample_mask,
            n_obs: n_obs_reported,
            df_m,
            df_r: 0, // z-table in vwls
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: chi2_gf,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 1.0,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: Some(chi2_m),
            r2_p: None,
            rank: p,
            vce: VceMode::Oim,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs_reported);
            println!(
                "{:<48}Number of obs   = {:>7}",
                "Variance-weighted least-squares regression", obs_s
            );
            println!(
                "Goodness-of-fit chi2({df_gf})    = {:>7.2}{:<14}Model chi2({df_m})   = {:>7.2}",
                chi2_gf, "", chi2_m
            );
            println!(
                "Prob > chi2                = {:>7.4}{:<14}Prob > chi2     = {:>7.4}",
                p_gf, "", p_m
            );
            coef_table::print_stata_coef_table(&fitted, Some(ds), &depvar_name, None, None, self.level, &[]);
        }

        let extra = vec![
            ("chi2_gf".to_string(), Cell::Number(chi2_gf)),
            ("df_gf".to_string(), Cell::Number(df_gf as f64)),
            ("p_gf".to_string(), Cell::Number(p_gf)),
            ("chi2".to_string(), Cell::Number(chi2_m)),
            ("p".to_string(), Cell::Number(p_m)),
            ("vce".to_string(), Cell::String("vwls".to_string())),
        ];
        ee_commit_model(self, fitted, format!("vwls {rest}"), Some("vwls"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 4. iqreg (Interquantile range regression)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_iqreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("iqreg", options);
        let q_str = opts.value(&["quantiles", "quantile", "q"]);
        let reps_str = opts.value(&["reps", "r"]);
        opts.accept_value(&["level", "l"]);
        opts.accept_flag(&["nodots", "nolog"]);
        opts.finish()?;

        let (q1, q2) = if let Some(qs) = q_str {
            let parts: Vec<f64> = qs
                .split_whitespace()
                .filter_map(|s| s.parse::<f64>().ok())
                .collect();
            if parts.len() != 2 {
                return Err(rc_err(198, "iqreg quantiles() requires exactly two quantiles"));
            }
            (parts[0], parts[1])
        } else {
            (0.25, 0.75)
        };
        let reps: usize = reps_str
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(20)
            .max(2);

        let (varlist_str, qualifiers) = split_qualifiers(main_raw)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "iqreg requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut fit1 = crate::regression::fit_qreg(ds, depvar, rhs_tokens, &mask, q1)?;
        let mut fit2 = crate::regression::fit_qreg(ds, depvar, rhs_tokens, &mask, q2)?;
        Self::qreg_enrich_stats(ds, &mut fit1, q1);
        Self::qreg_enrich_stats(ds, &mut fit2, q2);
        let p = fit2.coefs.len();
        let coefs: Vec<f64> = (0..p).map(|j| fit2.coefs[j] - fit1.coefs[j]).collect();

        // Bootstrap VCE using valid rows
        let valid_rows: Vec<usize> = fit2
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let n_obs = valid_rows.len();

        let mut boot_draws: Vec<Vec<f64>> = Vec::with_capacity(reps);
        let mut rng = self.rng_state.borrow().clone();
        for _ in 0..reps {
            let mut b_rows = Vec::with_capacity(n_obs);
            for _ in 0..n_obs {
                let idx = (ee_uniform(&mut rng) * n_obs as f64) as usize;
                b_rows.push(ds.rows[valid_rows[idx.min(n_obs - 1)]].clone());
            }
            let b_ds = Dataset {
                release: ds.release,
                byte_order: ds.byte_order,
                dataset_label: ds.dataset_label.clone(),
                timestamp: ds.timestamp,
                variables: ds.variables.clone(),
                rows: b_rows,
                value_labels: ds.value_labels.clone(),
                characteristics: ds.characteristics.clone(),
                sort_order: ds.sort_order.clone(),
                sort_preserve_tags: Vec::new(),
            };
            let b_mask = vec![true; n_obs];
            if let (Ok(bf1), Ok(bf2)) = (
                crate::regression::fit_qreg(&b_ds, depvar, rhs_tokens, &b_mask, q1),
                crate::regression::fit_qreg(&b_ds, depvar, rhs_tokens, &b_mask, q2),
            ) {
                if bf1.coefs.len() == p && bf2.coefs.len() == p {
                    boot_draws.push((0..p).map(|j| bf2.coefs[j] - bf1.coefs[j]).collect());
                }
            }
        }
        *self.rng_state.borrow_mut() = rng;

        let mut vcov = vec![vec![0.0; p]; p];
        if boot_draws.len() >= 2 {
            let r_f = boot_draws.len() as f64;
            let mut mean = vec![0.0; p];
            for d in &boot_draws {
                for j in 0..p {
                    mean[j] += d[j] / r_f;
                }
            }
            for d in &boot_draws {
                for a in 0..p {
                    for b in 0..p {
                        vcov[a][b] += (d[a] - mean[a]) * (d[b] - mean[b]) / (r_f - 1.0);
                    }
                }
            }
        }
        let ses = ee_diag_sqrt(&vcov);
        let df_r = n_obs.saturating_sub(p);
        let depvar_name = fit2.depvar_name.clone();

        let fitted = FittedRegression {
            kind: ModelKind::Qreg,
            depvar_col: fit2.depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: fit2.term_names,
            terms: fit2.terms,
            coefs,
            ses,
            vcov,
            noconstant: fit2.noconstant,
            sample_mask: fit2.sample_mask,
            n_obs,
            df_m: fit2.df_m,
            df_r,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: None,
            r2_p: Some((fit2.r2_p.unwrap_or(0.0) + fit1.r2_p.unwrap_or(0.0)) * 0.5),
            rank: p,
            vce: VceMode::Ols,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            let q2s = format!("{q2:.2}");
            let q1s = format!("{q1:.2}");
            println!(
                "{:<48}Number of obs = {:>6}",
                format!("{q2}-{q1} Interquantile regression"),
                obs_s
            );
            println!(
                "{:<48}{} Pseudo R2 = {:>7.4}",
                format!("  bootstrap({reps}) SEs"),
                q2s.trim_start_matches('0'),
                fit2.r2_p.unwrap_or(0.0),
            );
            println!(
                "{:<48}{} Pseudo R2 = {:>7.4}",
                format!("  Bootstrap reps = {:>5}", boot_draws.len()),
                q1s.trim_start_matches('0'),
                fit1.r2_p.unwrap_or(0.0),
            );
            coef_table::print_stata_coef_table(
                &fitted,
                Some(ds),
                &depvar_name,
                Some(df_r as f64),
                None,
                self.level,
                &[],
            );
        }

        let extra = vec![
            ("q0".to_string(), Cell::Number(q1)),
            ("q1".to_string(), Cell::Number(q2)),
            ("reps".to_string(), Cell::Number(boot_draws.len() as f64)),
            ("convcode".to_string(), Cell::Number(0.0)),
            ("r2_p_q0".to_string(), Cell::Number(fit1.r2_p.unwrap_or(0.0))),
            ("r2_p_q1".to_string(), Cell::Number(fit2.r2_p.unwrap_or(0.0))),
            (
                "sumrdev0".to_string(),
                Cell::Number(fit1.extra_e.get("sum_rdev").and_then(Cell::as_number).unwrap_or(0.0)),
            ),
            (
                "sumrdev1".to_string(),
                Cell::Number(fit2.extra_e.get("sum_rdev").and_then(Cell::as_number).unwrap_or(0.0)),
            ),
            (
                "sumadev0".to_string(),
                Cell::Number(fit1.extra_e.get("sum_adev").and_then(Cell::as_number).unwrap_or(0.0)),
            ),
            (
                "sumadev1".to_string(),
                Cell::Number(fit2.extra_e.get("sum_adev").and_then(Cell::as_number).unwrap_or(0.0)),
            ),
            ("vce".to_string(), Cell::String("bootstrap".to_string())),
            ("vcetype".to_string(), Cell::String("Bootstrap".to_string())),
        ];
        ee_commit_model(self, fitted, format!("iqreg {rest}"), Some("iqreg"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 5. tnbreg (Truncated negative binomial regression)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_tnbreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("tnbreg", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let irr = opts.flag(&["irr"]);
        let ll_opt = opts.value(&["ll"]);
        let disp_opt = opts.value(&["dispersion", "disp"]).unwrap_or_else(|| "mean".into());
        let is_const_disp = disp_opt.to_ascii_lowercase().starts_with('c');
        let (offset_var, offset_is_log) = if let Some(inner) = opts.value(&["exposure", "exp"]) {
            (Some(inner), true)
        } else if let Some(inner) = opts.value(&["offset", "off"]) {
            (Some(inner), false)
        } else {
            (None, false)
        };
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "nolrtest", "coef", "nocnsreport"]);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "tnbreg requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let offset_col = match &offset_var {
            Some(ov) => Some(ds.column_index(ov)?),
            None => None,
        };
        let cl_col = match &vce {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        let vce = match (vce, cl_col) {
            (VceMode::Cluster(_), Some(cc)) => VceMode::Cluster(ds.variables[cc].name.clone()),
            (v, _) => v,
        };

        // Truncation point (constant or variable)
        let (ll_const, ll_col): (Option<i64>, Option<usize>) = match &ll_opt {
            None => (Some(0), None),
            Some(s) => match s.trim().parse::<i64>() {
                Ok(v) => (Some(v), None),
                Err(_) => (None, Some(ds.column_index(s.trim())?)),
            },
        };

        let k_x = terms.len();
        let k_beta = k_x + if noconstant { 0 } else { 1 };
        let p = k_beta + 1; // + lnalpha

        let mut y_vec = Vec::new();
        let mut x_mat = Vec::new();
        let mut off_vec = Vec::new();
        let mut w_vec = Vec::new();
        let mut ll_vec = Vec::new();
        let mut cl_vec = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];

        for &r in &row_indices {
            let Some(y) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let ll_i = match (ll_const, ll_col) {
                (Some(c), _) => c,
                (None, Some(lc)) => match ds.rows[r][lc].as_number() {
                    Some(v) => v.round() as i64,
                    None => continue,
                },
                _ => 0,
            };
            if y <= ll_i as f64 {
                continue;
            }
            let off_i = match offset_col {
                None => 0.0,
                Some(oc) => match ds.rows[r][oc].as_number() {
                    Some(v) => {
                        if offset_is_log {
                            if v <= 0.0 {
                                continue;
                            }
                            v.ln()
                        } else {
                            v
                        }
                    }
                    None => continue,
                },
            };
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            let mut x = Vec::with_capacity(k_beta);
            let mut ok = true;
            for term in &terms {
                match term.eval(&ds.rows[r]) {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if !noconstant {
                x.push(1.0);
            }
            sample_mask[r] = true;
            y_vec.push(y);
            x_mat.push(x);
            off_vec.push(off_i);
            w_vec.push(wi);
            ll_vec.push(ll_i);
            if let Some(cc) = cl_col {
                cl_vec.push(format_cell_for_display(&ds.rows[r][cc]));
            }
        }
        let n_obs = y_vec.len();
        if n_obs < p {
            return Err(rc_err(2001, "insufficient observations for tnbreg"));
        }

        // Single-observation truncated NB log-likelihood (exact log-space survival)
        let obs_ll = |i: usize, theta: &[f64]| -> f64 {
            let mut eta = off_vec[i];
            for j in 0..k_beta {
                eta += x_mat[i][j] * theta[j];
            }
            let eta = eta.clamp(-30.0, 30.0);
            let mu = eta.exp();
            let lna = theta[k_beta].clamp(-18.0, 18.0);
            let alpha = lna.exp();
            let (r_nb, p_nb, q_nb) = if is_const_disp {
                let denom = 1.0 + alpha;
                (mu / alpha, 1.0 / denom, alpha / denom)
            } else {
                let r = 1.0 / alpha;
                let denom = r + mu;
                (r, r / denom, mu / denom)
            };
            let ln_p = if q_nb < 0.5 {
                (-q_nb).ln_1p()
            } else {
                p_nb.max(1e-300).ln()
            };
            let ln_q = if p_nb < 0.5 {
                (-p_nb).ln_1p()
            } else {
                q_nb.max(1e-300).ln()
            };
            let y = y_vec[i];
            let ll_untr = ln_gamma(y + r_nb) - ln_gamma(r_nb) - ln_gamma(y + 1.0)
                + r_nb * ln_p
                + y * ln_q;
            let ln_surv = ee_nb_ln_surv(r_nb, p_nb, q_nb, ln_p, ln_q, ll_vec[i]);
            w_vec[i] * (ll_untr - ln_surv)
        };

        let total_ll = |theta: &[f64]| -> f64 {
            let mut s = 0.0;
            for i in 0..n_obs {
                let v = obs_ll(i, theta);
                if !v.is_finite() {
                    return f64::NEG_INFINITY;
                }
                s += v;
            }
            s
        };

        let grad_fn = |theta: &[f64]| ee_num_grad(&total_ll, theta);
        let hess_fn = |theta: &[f64]| ee_num_hess_from_grad(&grad_fn, theta);

        // Warm start from Poisson MLE
        let mut x0 = vec![0.0; p];
        if let Ok(pf) = crate::regression::fit_poisson_mle(
            ds,
            depvar_col,
            depvar_name.clone(),
            term_names.clone(),
            terms.clone(),
            &row_indices,
            noconstant,
            VceMode::Oim,
            wspec,
            offset_col,
            offset_is_log,
        ) {
            let n_coef = k_beta.min(pf.coefs.len());
            x0[..n_coef].copy_from_slice(&pf.coefs[..n_coef]);
        }
        x0[k_beta] = -0.5;

        let (x_bfgs, _, _) = ee_bfgs_maximize(&total_ll, &grad_fn, &x0, 200, 1e-7);
        let (coefs, ll, _, _) = ee_nr_maximize(&total_ll, &grad_fn, &hess_fn, &x_bfgs, 60, 1e-10);
        let h_final = ee_num_hess_per_obs(&obs_ll, n_obs, &coefs);
        let mut neg_h = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                neg_h[i][j] = -h_final[i][j];
            }
        }
        let bread = ee_safe_invert_pos(&neg_h);

        // Robust / cluster VCE via numerical per-observation scores
        let (vcov, n_clust) = match &vce {
            VceMode::Oim => (bread, None),
            _ => {
                let mut scores = vec![vec![0.0; p]; n_obs];
                let mut tp = coefs.clone();
                for (j, &cj) in coefs.iter().enumerate().take(p) {
                    let h = 1e-6 * cj.abs().max(1.0);
                    tp[j] = cj + h;
                    for (i, row) in scores.iter_mut().enumerate().take(n_obs) {
                        row[j] = obs_ll(i, &tp);
                    }
                    tp[j] = cj - h;
                    for (i, row) in scores.iter_mut().enumerate().take(n_obs) {
                        row[j] = (row[j] - obs_ll(i, &tp)) / (2.0 * h);
                    }
                    tp[j] = cj;
                }
                let cl_slice = if cl_col.is_some() {
                    Some(cl_vec.as_slice())
                } else {
                    None
                };
                ee_sandwich_from_scores(&bread, &scores, cl_slice, true)
            }
        };
        let ses = ee_diag_sqrt(&vcov);

        // Null model LL (intercept + lnalpha only) for pseudo R2
        let ll_0 = if !noconstant && k_x > 0 {
            let null_ll = |t2: &[f64]| -> f64 {
                let mut th = vec![0.0; p];
                th[k_beta - 1] = t2[0];
                th[k_beta] = t2[1];
                total_ll(&th)
            };
            let null_g = |t2: &[f64]| ee_num_grad(&null_ll, t2);
            let null_h = |t2: &[f64]| ee_num_hess_from_grad(&null_g, t2);
            let y_mean = y_vec.iter().sum::<f64>() / n_obs as f64;
            let (nb0, _, _) = ee_bfgs_maximize(&null_ll, &null_g, &[y_mean.max(0.5).ln(), -0.5], 100, 1e-7);
            let (_, l0, _, _) = ee_nr_maximize(&null_ll, &null_g, &null_h, &nb0, 40, 1e-10);
            Some(l0)
        } else {
            None
        };
        let r2_p = ll_0.map(|l0| 1.0 - ll / l0);
        let slope_idxs: Vec<usize> = (0..k_x).collect();
        let (chi2_m, df_m) = ee_wald_chi2(&coefs, &vcov, &slope_idxs).unwrap_or((0.0, k_x));

        let mut full_names = term_names.clone();
        if !noconstant {
            full_names.push("_cons".to_string());
        }
        full_names.push(if is_const_disp {
            "lndelta:_cons".to_string()
        } else {
            "lnalpha:_cons".to_string()
        });

        let fitted = FittedRegression {
            kind: ModelKind::Nbreg,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: full_names,
            terms,
            coefs: coefs.clone(),
            ses: ses.clone(),
            vcov,
            noconstant,
            sample_mask,
            n_obs,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(ll),
            ll_0,
            chi2: Some(chi2_m),
            r2_p,
            rank: p,
            vce: vce.clone(),
            n_clust,
            offset_col,
            offset_is_log,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            let ll_lbl = if matches!(vce, VceMode::Oim) {
                "Log likelihood"
            } else {
                "Log pseudolikelihood"
            };
            println!(
                "{:<48}Number of obs = {:>6}",
                "Truncated negative binomial regression", obs_s
            );
            if let Some(lc) = ll_const {
                println!(
                    "Truncation point = {lc:<29}Wald chi2({df_m}) = {:>6.2}",
                    chi2_m
                );
            } else if let Some(lc) = ll_col {
                let lv = &ds.variables[lc].name;
                println!(
                    "Truncation points: {lv:<29}Wald chi2({df_m}) = {:>6.2}",
                    chi2_m
                );
            }
            println!(
                "Dispersion: {:<36}Prob > chi2   = {:>6.4}",
                if is_const_disp { "constant" } else { "mean" },
                chi2_sf(chi2_m, df_m.max(1) as f64)
            );
            println!(
                "{ll_lbl} = {:<27}Pseudo R2     = {:>6.4}",
                coef_table::fmt_g(ll, 10),
                r2_p.unwrap_or(0.0)
            );
            if let Some(g) = n_clust {
                if let VceMode::Cluster(ref cv) = vce {
                    println!(
                        "{:>28}(Std. err. adjusted for {g} clusters in {cv})",
                        ""
                    );
                }
            }
            // Display main equation via standard table helper, then /lnalpha (or /lndelta) and alpha (or delta).
            let mut main_fitted = fitted.clone();
            main_fitted.term_names = term_names.clone();
            if !noconstant && main_fitted.term_names.len() < k_beta {
                main_fitted.term_names.push("_cons".to_string());
            }
            main_fitted.noconstant = noconstant;
            main_fitted.coefs = coefs[..k_beta].to_vec();
            main_fitted.ses = ses[..k_beta].to_vec();
            coef_table::print_stata_coef_table_opts(
                &main_fitted,
                Some(ds),
                &depvar_name,
                None,
                if irr { Some("IRR") } else { None },
                irr,
                self.level,
                &[],
            );
            let lna = coefs[k_beta];
            let se_lna = ses[k_beta];
            let alpha_val = lna.exp();
            let se_alpha = alpha_val * se_lna;
            let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            let ln_disp_lbl = if is_const_disp { "/lndelta" } else { "/lnalpha" };
            let disp_lbl = if is_const_disp { "delta" } else { "alpha" };
            println!(
                "{ln_disp_lbl:>12}   {} {}                         {} {}",
                ee_fmt_num_col(lna, 11),
                ee_fmt_num_col(se_lna, 10),
                ee_fmt_num_col(lna - zcrit * se_lna, 10),
                ee_fmt_num_col(lna + zcrit * se_lna, 10)
            );
            println!(
                "{disp_lbl:>12}   {} {}                         {} {}",
                ee_fmt_num_col(alpha_val, 11),
                ee_fmt_num_col(se_alpha, 10),
                ee_fmt_num_col((lna - zcrit * se_lna).exp(), 10),
                ee_fmt_num_col((lna + zcrit * se_lna).exp(), 10)
            );
            println!("{}", "-".repeat(78));
        }

        let mut extra = vec![
            ("alpha".to_string(), Cell::Number(coefs[k_beta].exp())),
            ("lnalpha".to_string(), Cell::Number(coefs[k_beta])),
            ("dispersion".to_string(), Cell::String(if is_const_disp { "constant" } else { "mean" }.to_string())),
        ];
        if let Some(lc) = ll_const {
            extra.push(("ll_trunc".to_string(), Cell::Number(lc as f64)));
            extra.push(("llopt".to_string(), Cell::String(lc.to_string())));
        } else if let Some(lc) = ll_col {
            extra.push(("llopt".to_string(), Cell::String(ds.variables[lc].name.clone())));
        }
        ee_commit_model(self, fitted, format!("tnbreg {rest}"), Some("tnbreg"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 6. tpoisson (Truncated Poisson regression)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_tpoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("tpoisson", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let irr = opts.flag(&["irr"]);
        let ll_opt = opts.value(&["ll"]);
        let ul_opt = opts.value(&["ul"]);
        let (offset_var, offset_is_log) = if let Some(inner) = opts.value(&["exposure", "exp"]) {
            (Some(inner), true)
        } else if let Some(inner) = opts.value(&["offset", "off"]) {
            (Some(inner), false)
        } else {
            (None, false)
        };
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "coef", "nocnsreport"]);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "tpoisson requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let offset_col = match &offset_var {
            Some(ov) => Some(ds.column_index(ov)?),
            None => None,
        };
        let cl_col = match &vce {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        let vce = match (vce, cl_col) {
            (VceMode::Cluster(_), Some(cc)) => VceMode::Cluster(ds.variables[cc].name.clone()),
            (v, _) => v,
        };

        let (ll_const, ll_col): (Option<i64>, Option<usize>) = match (&ll_opt, &ul_opt) {
            (None, None) => (Some(0), None),
            (None, Some(_)) => (None, None),
            (Some(s), _) => match s.trim().parse::<i64>() {
                Ok(v) => (Some(v), None),
                Err(_) => (None, Some(ds.column_index(s.trim())?)),
            },
        };
        let (ul_const, ul_col): (Option<i64>, Option<usize>) = match &ul_opt {
            None => (None, None),
            Some(s) => match s.trim().parse::<i64>() {
                Ok(v) => (Some(v), None),
                Err(_) => (None, Some(ds.column_index(s.trim())?)),
            },
        };

        let k_x = terms.len();
        let p = k_x + if noconstant { 0 } else { 1 };
        let mut y_vec = Vec::new();
        let mut x_mat = Vec::new();
        let mut off_vec = Vec::new();
        let mut w_vec = Vec::new();
        let mut ll_vec: Vec<Option<i64>> = Vec::new();
        let mut ul_vec: Vec<Option<i64>> = Vec::new();
        let mut cl_vec = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];

        for &r in &row_indices {
            let Some(y) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let li = match (ll_const, ll_col) {
                (Some(c), _) => Some(c),
                (None, Some(lc)) => match ds.rows[r][lc].as_number() {
                    Some(v) => Some(v.round() as i64),
                    None => continue,
                },
                _ => None,
            };
            let ui = match (ul_const, ul_col) {
                (Some(c), _) => Some(c),
                (None, Some(uc)) => match ds.rows[r][uc].as_number() {
                    Some(v) => Some(v.round() as i64),
                    None => continue,
                },
                _ => None,
            };
            if let Some(l) = li {
                if y <= l as f64 {
                    continue;
                }
            }
            if let Some(u) = ui {
                if y >= u as f64 {
                    continue;
                }
            }
            let off_i = match offset_col {
                None => 0.0,
                Some(oc) => match ds.rows[r][oc].as_number() {
                    Some(v) => {
                        if offset_is_log {
                            if v <= 0.0 {
                                continue;
                            }
                            v.ln()
                        } else {
                            v
                        }
                    }
                    None => continue,
                },
            };
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            let mut x = Vec::with_capacity(p);
            let mut ok = true;
            for term in &terms {
                match term.eval(&ds.rows[r]) {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if !noconstant {
                x.push(1.0);
            }
            sample_mask[r] = true;
            y_vec.push(y);
            x_mat.push(x);
            off_vec.push(off_i);
            w_vec.push(wi);
            ll_vec.push(li);
            ul_vec.push(ui);
            if let Some(cc) = cl_col {
                cl_vec.push(format_cell_for_display(&ds.rows[r][cc]));
            }
        }
        let n_obs = y_vec.len();
        if n_obs < p {
            return Err(rc_err(2001, "insufficient observations for tpoisson"));
        }

        let obs_ll = |i: usize, theta: &[f64]| -> f64 {
            let mut eta = off_vec[i];
            for j in 0..p {
                eta += x_mat[i][j] * theta[j];
            }
            let eta = eta.clamp(-30.0, 30.0);
            let lam = eta.exp();
            let y = y_vec[i];
            let ll_untr = y * eta - lam - ln_gamma(y + 1.0);
            let ln_p_trunc = ee_pois_ln_prob(eta, lam, ll_vec[i], ul_vec[i]);
            w_vec[i] * (ll_untr - ln_p_trunc)
        };

        let total_ll = |theta: &[f64]| -> f64 {
            let mut s = 0.0;
            for i in 0..n_obs {
                let v = obs_ll(i, theta);
                if !v.is_finite() {
                    return f64::NEG_INFINITY;
                }
                s += v;
            }
            s
        };

        let all_left_trunc = ll_vec.iter().all(|l| l.is_some()) && ul_vec.iter().all(|u| u.is_none());
        let grad_fn = |theta: &[f64]| -> Vec<f64> {
            if !all_left_trunc {
                return ee_num_grad(&total_ll, theta);
            }
            let mut g = vec![0.0; p];
            for i in 0..n_obs {
                let mut eta = off_vec[i];
                for j in 0..p {
                    eta += x_mat[i][j] * theta[j];
                }
                let eta = eta.clamp(-30.0, 30.0);
                let lam = eta.exp();
                let (cm, _) = ee_pois_trunc_moments(eta, lam, ll_vec[i].unwrap());
                let d_eta = w_vec[i] * (y_vec[i] - cm);
                for j in 0..p {
                    g[j] += d_eta * x_mat[i][j];
                }
            }
            g
        };
        let hess_fn = |theta: &[f64]| -> Vec<Vec<f64>> {
            if !all_left_trunc {
                return ee_num_hess_from_grad(&grad_fn, theta);
            }
            let mut h = vec![vec![0.0; p]; p];
            for i in 0..n_obs {
                let mut eta = off_vec[i];
                for j in 0..p {
                    eta += x_mat[i][j] * theta[j];
                }
                let eta = eta.clamp(-30.0, 30.0);
                let lam = eta.exp();
                let (_, var) = ee_pois_trunc_moments(eta, lam, ll_vec[i].unwrap());
                let wt = w_vec[i] * var;
                for a in 0..p {
                    for b in 0..p {
                        h[a][b] -= wt * x_mat[i][a] * x_mat[i][b];
                    }
                }
            }
            h
        };

        let mut x0 = vec![0.0; p];
        if !noconstant {
            let ym = y_vec.iter().sum::<f64>() / n_obs as f64;
            x0[p - 1] = ym.max(0.5).ln();
        }
        let (coefs, ll, bread, _) = ee_nr_maximize(&total_ll, &grad_fn, &hess_fn, &x0, 60, 1e-10);

        let (vcov, n_clust) = match &vce {
            VceMode::Oim => (bread, None),
            _ => {
                let mut scores = vec![vec![0.0; p]; n_obs];
                for i in 0..n_obs {
                    let mut eta = off_vec[i];
                    for j in 0..p {
                        eta += x_mat[i][j] * coefs[j];
                    }
                    let eta = eta.clamp(-30.0, 30.0);
                    let lam = eta.exp();
                    if all_left_trunc {
                        let (cm, _) = ee_pois_trunc_moments(eta, lam, ll_vec[i].unwrap());
                        let d_eta = w_vec[i] * (y_vec[i] - cm);
                        for j in 0..p {
                            scores[i][j] = d_eta * x_mat[i][j];
                        }
                    } else {
                        let mut tp = coefs.clone();
                        for j in 0..p {
                            let h = 1e-6 * coefs[j].abs().max(1.0);
                            tp[j] = coefs[j] + h;
                            let fp = obs_ll(i, &tp);
                            tp[j] = coefs[j] - h;
                            let fm = obs_ll(i, &tp);
                            tp[j] = coefs[j];
                            scores[i][j] = (fp - fm) / (2.0 * h);
                        }
                    }
                }
                let cl_slice = if cl_col.is_some() {
                    Some(cl_vec.as_slice())
                } else {
                    None
                };
                ee_sandwich_from_scores(&bread, &scores, cl_slice, true)
            }
        };
        let ses = ee_diag_sqrt(&vcov);

        // Exact truncated-Poisson intercept-only MLE for ll_0 (strictly concave 1D problem)
        let ll_0 = if !noconstant && k_x > 0 {
            let null_ll = |t0: f64| -> f64 {
                let mut s = 0.0;
                for i in 0..n_obs {
                    let eta = (off_vec[i] + t0).clamp(-30.0, 30.0);
                    let lam = eta.exp();
                    let y = y_vec[i];
                    let ll_untr = y * eta - lam - ln_gamma(y + 1.0);
                    let ln_p_trunc = ee_pois_ln_prob(eta, lam, ll_vec[i], ul_vec[i]);
                    let v = w_vec[i] * (ll_untr - ln_p_trunc);
                    if !v.is_finite() {
                        return f64::NEG_INFINITY;
                    }
                    s += v;
                }
                s
            };
            let ym = y_vec.iter().sum::<f64>() / n_obs as f64;
            let mut t0 = ym.max(0.5).ln();
            let mut f0 = null_ll(t0);
            for _ in 0..80 {
                let (g0, h0) = if all_left_trunc {
                    let mut g = 0.0;
                    let mut h = 0.0;
                    for i in 0..n_obs {
                        let eta = (off_vec[i] + t0).clamp(-30.0, 30.0);
                        let lam = eta.exp();
                        let (cm, var) = ee_pois_trunc_moments(eta, lam, ll_vec[i].unwrap());
                        g += w_vec[i] * (y_vec[i] - cm);
                        h -= w_vec[i] * var;
                    }
                    (g, h)
                } else {
                    let eps = 1e-5;
                    let fp = null_ll(t0 + eps);
                    let fm = null_ll(t0 - eps);
                    ((fp - fm) / (2.0 * eps), (fp - 2.0 * f0 + fm) / (eps * eps))
                };
                if g0.abs() < 1e-11 {
                    break;
                }
                let raw_step = if h0 < -1e-12 { -g0 / h0 } else { g0.signum() * 0.5 };
                let step = raw_step.clamp(-2.0, 2.0);
                let mut alpha = 1.0;
                let mut accepted = false;
                for _ in 0..30 {
                    let tn = t0 + alpha * step;
                    let fnv = null_ll(tn);
                    if fnv.is_finite() && fnv >= f0 - 1e-12 * (1.0 + f0.abs()) {
                        t0 = tn;
                        f0 = fnv;
                        accepted = true;
                        break;
                    }
                    alpha *= 0.5;
                }
                if !accepted || (alpha * step).abs() < 1e-12 {
                    break;
                }
            }
            Some(f0)
        } else {
            None
        };
        let chi2_lr = ll_0.map(|l0| 2.0 * (ll - l0).max(0.0));
        let r2_p = ll_0.map(|l0| 1.0 - ll / l0);
        let slope_idxs: Vec<usize> = (0..k_x).collect();
        let (wald_chi2, df_m) = ee_wald_chi2(&coefs, &vcov, &slope_idxs).unwrap_or((0.0, k_x));
        let report_chi2 = if matches!(vce, VceMode::Oim) {
            chi2_lr.unwrap_or(wald_chi2)
        } else {
            wald_chi2
        };

        let fitted = FittedRegression {
            kind: ModelKind::Poisson,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names,
            terms,
            coefs,
            ses,
            vcov,
            noconstant,
            sample_mask,
            n_obs,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(ll),
            ll_0,
            chi2: Some(report_chi2),
            r2_p,
            rank: p,
            vce: vce.clone(),
            n_clust,
            offset_col,
            offset_is_log,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!(
                "{:<48}Number of obs = {:>6}",
                "Truncated Poisson regression", obs_s
            );
            let l_txt = match (ll_const, ll_col) {
                (Some(c), _) => format!("{c}"),
                (None, Some(lc)) => ds.variables[lc].name.clone(),
                _ => "-inf".to_string(),
            };
            let u_txt = match (ul_const, ul_col) {
                (Some(c), _) => format!("{c}"),
                (None, Some(uc)) => ds.variables[uc].name.clone(),
                _ => "+inf".to_string(),
            };
            let chi2_lbl = if matches!(vce, VceMode::Oim) {
                format!("LR chi2({df_m})")
            } else {
                format!("Wald chi2({df_m})")
            };
            println!(
                "Limits: lower = {l_txt:<32}{chi2_lbl:<14} = {:>6.2}",
                report_chi2
            );
            println!(
                "         upper = {u_txt:<31}Prob > chi2   = {:>6.4}",
                chi2_sf(report_chi2, df_m.max(1) as f64)
            );
            println!(
                "Log likelihood = {:<31}Pseudo R2     = {:>6.4}",
                coef_table::fmt_g(ll, 10),
                r2_p.unwrap_or(0.0)
            );
            coef_table::print_stata_coef_table_opts(
                &fitted,
                Some(ds),
                &depvar_name,
                None,
                if irr { Some("IRR") } else { None },
                irr,
                self.level,
                &[],
            );
        }

        let mut extra = vec![
            ("ll_trunc".to_string(), Cell::Number(ll_const.unwrap_or(0) as f64)),
        ];
        if let Some(u) = ul_const {
            extra.push(("ul_trunc".to_string(), Cell::Number(u as f64)));
        }
        ee_commit_model(self, fitted, format!("tpoisson {rest}"), Some("tpoisson"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 7. scobit (Skewed logistic regression)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_scobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("scobit", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let or_mode = opts.flag(&["or"]);
        let offset_var = opts.value(&["offset", "off"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        let iterate_opt = match opts.value(&["iterate", "iter"]) {
            Some(s) => match s.trim().parse::<usize>() {
                Ok(v) => Some(v),
                Err(_) => return Err(rc_err(198, format!("invalid iterate({s})"))),
            },
            None => None,
        };
        let nrtol_opt = match opts.value(&["nrtolerance", "nrtol"]) {
            Some(s) => match s.trim().parse::<f64>() {
                Ok(v) if v.is_finite() && v >= 0.0 => Some(v),
                _ => return Err(rc_err(198, format!("invalid nrtolerance({s})"))),
            },
            None => None,
        };
        let tol_opt = match opts.value(&["tolerance", "tol"]) {
            Some(s) => match s.trim().parse::<f64>() {
                Ok(v) if v.is_finite() && v >= 0.0 => Some(v),
                _ => return Err(rc_err(198, format!("invalid tolerance({s})"))),
            },
            None => None,
        };
        opts.accept_flag(&["nolog", "coef", "nocnsreport"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "scobit requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let offset_col = match &offset_var {
            Some(ov) => Some(ds.column_index(ov)?),
            None => None,
        };
        let cl_col = match &vce {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        let vce = match (vce, cl_col) {
            (VceMode::Cluster(_), Some(cc)) => VceMode::Cluster(ds.variables[cc].name.clone()),
            (v, _) => v,
        };

        let k_x = terms.len();
        let k_beta = k_x + if noconstant { 0 } else { 1 };
        let p = k_beta + 1; // + lnalpha

        let mut y_vec = Vec::new();
        let mut x_mat = Vec::new();
        let mut off_vec = Vec::new();
        let mut w_vec = Vec::new();
        let mut cl_vec = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];
        let mut n_zero = 0usize;
        let mut n_pos = 0usize;

        for &r in &row_indices {
            let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let off_i = match offset_col {
                None => 0.0,
                Some(oc) => match ds.rows[r][oc].as_number() {
                    Some(v) => v,
                    None => continue,
                },
            };
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            let mut x = Vec::with_capacity(k_beta);
            let mut ok = true;
            for term in &terms {
                match term.eval(&ds.rows[r]) {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if !noconstant {
                x.push(1.0);
            }
            let is_pos = yv != 0.0;
            if is_pos {
                n_pos += 1;
            } else {
                n_zero += 1;
            }
            sample_mask[r] = true;
            y_vec.push(if is_pos { 1.0 } else { 0.0 });
            x_mat.push(x);
            off_vec.push(off_i);
            w_vec.push(wi);
            if let Some(cc) = cl_col {
                cl_vec.push(format_cell_for_display(&ds.rows[r][cc]));
            }
        }
        let n_obs = y_vec.len();
        if n_obs < p {
            return Err(rc_err(2001, "insufficient observations for scobit"));
        }

        // Fit logit warm-start & LR test reference (alpha = 1 -> lnalpha = 0)
        let mut x0 = vec![0.0; p];
        let logit_ll = if let Ok(lf) = crate::regression::fit_binary_mle(
            ds,
            depvar,
            rhs_tokens,
            &mask,
            noconstant,
            VceMode::Oim,
            ModelKind::Logit,
            wspec,
        ) {
            let n_coef = k_beta.min(lf.coefs.len());
            x0[..n_coef].copy_from_slice(&lf.coefs[..n_coef]);
            lf.ll
        } else {
            None
        };

        // P(y=1) = 1 - (1 + exp(eta))^(-alpha) = 1 - exp(-alpha * softplus(eta))
        let obs_ll = |i: usize, theta: &[f64]| -> f64 {
            let mut eta = off_vec[i];
            for j in 0..k_beta {
                eta += x_mat[i][j] * theta[j];
            }
            let sp = ee_softplus(eta.clamp(-40.0, 40.0));
            let alpha = theta[k_beta].clamp(-20.0, 20.0).exp();
            let log_p0 = -alpha * sp;
            let li = if y_vec[i] == 0.0 {
                log_p0
            } else {
                // ln(1 - exp(log_p0)) without cancellation when |log_p0| is small
                (-log_p0.exp_m1()).max(1e-300).ln()
            };
            w_vec[i] * li
        };
        let total_ll = |theta: &[f64]| -> f64 {
            let mut s = 0.0;
            for i in 0..n_obs {
                let v = obs_ll(i, theta);
                if !v.is_finite() {
                    return f64::NEG_INFINITY;
                }
                s += v;
            }
            s
        };
        let grad_fn = |theta: &[f64]| -> Vec<f64> {
            let mut g = vec![0.0; p];
            let alpha = theta[k_beta].clamp(-20.0, 20.0).exp();
            for i in 0..n_obs {
                let mut eta = off_vec[i];
                for j in 0..k_beta {
                    eta += x_mat[i][j] * theta[j];
                }
                let ec = eta.clamp(-40.0, 40.0);
                let sp = ee_softplus(ec);
                let sig = ee_logistic(ec);
                let (d_eta, d_lna) = if y_vec[i] == 0.0 {
                    (-alpha * sig, -alpha * sp)
                } else {
                    let log_p0 = -alpha * sp;
                    let p0 = log_p0.exp();
                    let p1 = (-log_p0.exp_m1()).max(1e-300);
                    let ratio = p0 / p1;
                    (ratio * alpha * sig, ratio * alpha * sp)
                };
                let wi = w_vec[i];
                for j in 0..k_beta {
                    g[j] += wi * d_eta * x_mat[i][j];
                }
                g[k_beta] += wi * d_lna;
            }
            g
        };
        let hess_fn = |theta: &[f64]| -> Vec<Vec<f64>> {
            let mut h = vec![vec![0.0; p]; p];
            let alpha = theta[k_beta].clamp(-20.0, 20.0).exp();
            for i in 0..n_obs {
                let mut eta = off_vec[i];
                for j in 0..k_beta {
                    eta += x_mat[i][j] * theta[j];
                }
                let ec = eta.clamp(-40.0, 40.0);
                let sp = ee_softplus(ec);
                let sig = ee_logistic(ec);
                let dsig = sig * (1.0 - sig);
                let u = alpha * sp;
                let du_deta = alpha * sig;
                let (lp, lpp) = if y_vec[i] == 0.0 {
                    (-1.0, 0.0)
                } else {
                    let log_p0 = -u;
                    let p0 = log_p0.exp();
                    let p1 = (-log_p0.exp_m1()).max(1e-300);
                    let r = p0 / p1;
                    (r, -r * (1.0 + r))
                };
                let wi = w_vec[i];
                let h_ee = wi * (lpp * du_deta * du_deta + lp * alpha * dsig);
                let h_eg = wi * (lpp * du_deta * u + lp * du_deta);
                let h_gg = wi * (lpp * u * u + lp * u);
                for a in 0..k_beta {
                    let xa = x_mat[i][a];
                    for b in a..k_beta {
                        h[a][b] += h_ee * xa * x_mat[i][b];
                    }
                    h[a][k_beta] += h_eg * xa;
                }
                h[k_beta][k_beta] += h_gg;
            }
            let lower_vals: Vec<Vec<f64>> = (0..p)
                .map(|a| (0..a).map(|b| h[b][a]).collect())
                .collect();
            for (row, vals) in h.iter_mut().zip(lower_vals) {
                row[..vals.len()].copy_from_slice(&vals);
            }
            h
        };

        let (x_b, bfgs_iters) = if nrtol_opt.is_some() {
            // Run NR directly from the logit starting point so Stata's scaled-gradient
            // nrtol() stopping criterion triggers before BFGS drifts along the flat cloglog ridge.
            (x0.clone(), 0usize)
        } else {
            let bfgs_max_iter = iterate_opt.unwrap_or(200);
            let bfgs_tol = tol_opt.unwrap_or(1e-6);
            let (xb, _, it) = ee_bfgs_maximize(&total_ll, &grad_fn, &x0, bfgs_max_iter, bfgs_tol);
            (xb, it)
        };
        let nr_max_iter = match iterate_opt {
            Some(m) => m.saturating_sub(if m == 0 || nrtol_opt.is_some() {
                0
            } else {
                bfgs_iters.saturating_add(1)
            }),
            None => 40,
        };
        let nr_tol = tol_opt.unwrap_or(1e-8);
        let nrtol_step_tol = tol_opt.unwrap_or(1e-6);
        let (coefs, ll, bread, _) = ee_nr_maximize_opts(
            &total_ll,
            &grad_fn,
            &hess_fn,
            &x_b,
            nr_max_iter,
            nr_tol,
            nrtol_step_tol,
            nrtol_opt,
        );

        let (vcov, n_clust) = match &vce {
            VceMode::Oim => (bread, None),
            _ => {
                let mut scores = vec![vec![0.0; p]; n_obs];
                let alpha = coefs[k_beta].clamp(-20.0, 20.0).exp();
                for i in 0..n_obs {
                    let mut eta = off_vec[i];
                    for j in 0..k_beta {
                        eta += x_mat[i][j] * coefs[j];
                    }
                    let ec = eta.clamp(-40.0, 40.0);
                    let sp = ee_softplus(ec);
                    let sig = ee_logistic(ec);
                    let (d_eta, d_lna) = if y_vec[i] == 0.0 {
                        (-alpha * sig, -alpha * sp)
                    } else {
                        let log_p0 = -alpha * sp;
                        let p0 = log_p0.exp();
                        let ratio = p0 / (-log_p0.exp_m1()).max(1e-300);
                        (ratio * alpha * sig, ratio * alpha * sp)
                    };
                    let wi = w_vec[i];
                    for j in 0..k_beta {
                        scores[i][j] = wi * d_eta * x_mat[i][j];
                    }
                    scores[i][k_beta] = wi * d_lna;
                }
                let cl_slice = if cl_col.is_some() {
                    Some(cl_vec.as_slice())
                } else {
                    None
                };
                ee_sandwich_from_scores(&bread, &scores, cl_slice, true)
            }
        };
        let ses = ee_diag_sqrt(&vcov);

        let ll_c = logit_ll.unwrap_or_else(|| {
            let mut tl = coefs.clone();
            tl[k_beta] = 0.0;
            total_ll(&tl)
        });
        let chi2_c = 2.0 * (ll - ll_c).max(0.0);
        let p_c = chi2_sf(chi2_c, 1.0);

        let mut main_names = term_names;
        if !noconstant {
            main_names.push("_cons".to_string());
        }
        let mut full_names = main_names.clone();
        full_names.push("lnalpha:_cons".to_string());

        let slope_idxs: Vec<usize> = (0..k_x).collect();
        let (wald_chi2, df_m) = ee_wald_chi2(&coefs, &vcov, &slope_idxs).unwrap_or((0.0, k_x));

        let fitted = FittedRegression {
            kind: ModelKind::Logit,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: full_names,
            terms,
            coefs: coefs.clone(),
            ses: ses.clone(),
            vcov,
            noconstant,
            sample_mask,
            n_obs,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(ll),
            ll_0: Some(ll_c),
            chi2: Some(wald_chi2),
            r2_p: None,
            rank: p,
            vce: vce.clone(),
            n_clust,
            offset_col,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: {
                let mut m = HashMap::new();
                m.insert("cmd".to_string(), Cell::String("scobit".to_string()));
                m.insert("lnalpha".to_string(), Cell::Number(coefs[k_beta]));
                m
            },
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            let z_s = coef_table::fmt_int_commas(n_zero);
            let p_s = coef_table::fmt_int_commas(n_pos);
            let is_robust = !matches!(vce, VceMode::Oim);
            let ll_lbl = if is_robust {
                "Log pseudolikelihood"
            } else {
                "Log likelihood"
            };
            println!(
                "{:<48}Number of obs    = {:>7}",
                "Skewed logistic regression", obs_s
            );
            println!("{:<48}Zero outcomes    = {:>7}", "", z_s);
            println!(
                "{ll_lbl} = {:<27}Nonzero outcomes = {:>7}",
                coef_table::fmt_g(ll, 10),
                p_s
            );
            if let (Some(g), VceMode::Cluster(ref cv)) = (n_clust, &vce) {
                let g_s = coef_table::fmt_int_commas(g);
                println!("{:>35}(Std. err. adjusted for {g_s} clusters in {cv})", "");
            }
            if is_robust {
                println!("{:>38}", "Robust");
            }
            let mut main_fitted = fitted.clone();
            main_fitted.term_names = main_names;
            main_fitted.coefs = coefs[..k_beta].to_vec();
            main_fitted.ses = ses[..k_beta].to_vec();
            coef_table::print_stata_coef_table_opts(
                &main_fitted,
                Some(ds),
                &depvar_name,
                None,
                if or_mode { Some("Odds ratio") } else { None },
                or_mode,
                self.level,
                &[],
            );
            let lna = coefs[k_beta];
            let se_lna = ses[k_beta];
            let z_lna = if se_lna > 0.0 && se_lna.is_finite() {
                lna / se_lna
            } else {
                f64::NAN
            };
            let p_lna = if z_lna.is_finite() {
                2.0 * (1.0 - normal_cdf(z_lna.abs()))
            } else {
                f64::NAN
            };
            let z_lna_s = if z_lna.is_finite() {
                format!("{z_lna:.2}")
            } else {
                ".".to_string()
            };
            let p_lna_s = if p_lna.is_finite() {
                format!("{p_lna:.3}")
            } else {
                ".".to_string()
            };
            let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!(
                "{:>12}   {:>11} {:>10} {z_lna_s:>7} {p_lna_s:>8} {:>11} {:>11}",
                "/lnalpha",
                coef_table::fmt_with_cformat(lna, 9, None),
                coef_table::fmt_with_cformat(se_lna, 9, None),
                coef_table::fmt_with_cformat(lna - zcrit * se_lna, 9, None),
                coef_table::fmt_with_cformat(lna + zcrit * se_lna, 9, None)
            );
            println!("{}", "-".repeat(78));
            let alpha_v = lna.exp();
            let se_alpha = alpha_v * se_lna;
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                "alpha",
                coef_table::fmt_with_cformat(alpha_v, 9, None),
                coef_table::fmt_with_cformat(se_alpha, 9, None),
                "",
                "",
                coef_table::fmt_with_cformat((lna - zcrit * se_lna).exp(), 9, None),
                coef_table::fmt_with_cformat((lna + zcrit * se_lna).exp(), 9, None)
            );
            println!("{}", "-".repeat(78));
            if matches!(vce, VceMode::Oim) {
                println!(
                    "LR test of alpha=1: chi2(1) = {:>5.2}{:<24}Prob > chi2 = {:>6.4}",
                    chi2_c, "", p_c
                );
            }
        }

        let extra = vec![
            ("alpha".to_string(), Cell::Number(coefs[k_beta].exp())),
            ("lnalpha".to_string(), Cell::Number(coefs[k_beta])),
            ("ll_c".to_string(), Cell::Number(ll_c)),
            ("chi2_c".to_string(), Cell::Number(chi2_c)),
            ("p_c".to_string(), Cell::Number(p_c)),
            ("N_fail".to_string(), Cell::Number(n_zero as f64)),
            ("N_succ".to_string(), Cell::Number(n_pos as f64)),
        ];
        ee_commit_model(self, fitted, format!("scobit {rest}"), Some("scobit"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 8. mprobit (Multinomial probit regression via Gauss-Hermite quadrature)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_mprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("mprobit", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let base_opt = opts.value(&["baseoutcome", "base", "b"]);
        let pts_opt = opts.value(&["intpoints", "intp"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "probitparam", "coef", "nocnsreport"]);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;

        let intpoints: usize = pts_opt
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(30)
            .clamp(5, 60);

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "mprobit requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let cl_col = match &vce {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        let vce = match (vce, cl_col) {
            (VceMode::Cluster(_), Some(cc)) => VceMode::Cluster(ds.variables[cc].name.clone()),
            (v, _) => v,
        };

        let k_x = terms.len();
        let k_eq_p = k_x + if noconstant { 0 } else { 1 };

        let mut y_raw = Vec::new();
        let mut x_mat = Vec::new();
        let mut w_vec = Vec::new();
        let mut cl_vec = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];

        for &r in &row_indices {
            let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            let mut x = Vec::with_capacity(k_eq_p);
            let mut ok = true;
            for term in &terms {
                match term.eval(&ds.rows[r]) {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if !noconstant {
                x.push(1.0);
            }
            sample_mask[r] = true;
            y_raw.push(yv);
            x_mat.push(x);
            w_vec.push(wi);
            if let Some(cc) = cl_col {
                cl_vec.push(format_cell_for_display(&ds.rows[r][cc]));
            }
        }
        let n_obs = y_raw.len();
        if n_obs < 2 {
            return Err(rc_err(2000, "no observations"));
        }

        let mut categories = y_raw.clone();
        categories.sort_by(f64::total_cmp);
        categories.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let j_cnt = categories.len();
        if j_cnt < 2 {
            return Err(rc_err(2000, "mprobit requires at least 2 outcome categories"));
        }

        // Default base outcome = most frequent category (matching Stata)
        let mut counts = vec![0usize; j_cnt];
        let mut y_idx = Vec::with_capacity(n_obs);
        for &yv in &y_raw {
            let ci = categories.iter().position(|&c| (c - yv).abs() < 1e-12).unwrap();
            counts[ci] += 1;
            y_idx.push(ci);
        }
        let base_idx = match &base_opt {
            Some(bs) => {
                if let Ok(bv) = bs.trim().parse::<f64>() {
                    categories
                        .iter()
                        .position(|&c| (c - bv).abs() < 1e-12)
                        .ok_or_else(|| rc_err(198, format!("base outcome {bs} not found")))?
                } else {
                    // match value label
                    let mut found = None;
                    for (ci, &cv) in categories.iter().enumerate() {
                        if let Some(lbl) = ee_extract_value_label(Some(ds), &depvar_name, cv) {
                            if lbl.eq_ignore_ascii_case(bs.trim()) {
                                found = Some(ci);
                                break;
                            }
                        }
                    }
                    found.ok_or_else(|| rc_err(198, format!("base outcome '{bs}' not found")))?
                }
            }
            None => counts
                .iter()
                .enumerate()
                .max_by_key(|&(_, c)| c)
                .map(|(i, _)| i)
                .unwrap_or(0),
        };
        let base_outcome = categories[base_idx];
        let non_base: Vec<usize> = (0..j_cnt).filter(|&c| c != base_idx).collect();
        let n_eq = non_base.len();
        let p = n_eq * k_eq_p;

        // Precompute Gauss-Hermite nodes/weights for standard normal integration:
        // E_{u~N(0,1)}[ prod_{j != k} Phi(u - (eta_j - eta_k)) ]
        // = (1/sqrt(pi)) * sum_r w_r * prod_{j != k} Phi(sqrt(2)*z_r - (eta_j - eta_k))
        let (gh_z, gh_w) = ee_gauss_hermite(intpoints);
        let inv_sqrt_pi = 1.0 / std::f64::consts::PI.sqrt();
        let u_nodes: Vec<f64> = gh_z.iter().map(|&z| EE_SQRT_2 * z).collect();
        let u_weights: Vec<f64> = gh_w.iter().map(|&w| w * inv_sqrt_pi).collect();

        // Evaluate log-likelihood and analytical gradient wrt theta
        let eval_ll_and_grad = |theta: &[f64], need_grad: bool| -> (f64, Vec<f64>) {
            let mut ll = 0.0;
            let mut grad = if need_grad { vec![0.0; p] } else { Vec::new() };
            let mut etas = vec![0.0; j_cnt];
            let mut d_etas = vec![0.0; j_cnt];
            let mut phi_vals = vec![0.0; j_cnt];
            let mut pdf_vals = vec![0.0; j_cnt];
            for i in 0..n_obs {
                for (m, &cat_i) in non_base.iter().enumerate() {
                    let off = m * k_eq_p;
                    let mut e = 0.0;
                    for j in 0..k_eq_p {
                        e += x_mat[i][j] * theta[off + j];
                    }
                    etas[cat_i] = e;
                }
                etas[base_idx] = 0.0;
                let k = y_idx[i];
                let eta_k = etas[k];
                let mut prob = 0.0;
                if need_grad {
                    d_etas.fill(0.0);
                }
                for q in 0..intpoints {
                    let uq = u_nodes[q];
                    let wq = u_weights[q];
                    let mut prod = 1.0;
                    for j in 0..j_cnt {
                        if j == k {
                            continue;
                        }
                        let arg = uq - (etas[j] - eta_k);
                        let cj = normal_cdf(arg);
                        phi_vals[j] = cj;
                        prod *= cj;
                        if need_grad {
                            pdf_vals[j] = ee_normal_pdf(arg);
                        }
                    }
                    prob += wq * prod;
                    if need_grad {
                        for m in 0..j_cnt {
                            if m == k {
                                continue;
                            }
                            let other_prod: f64 = phi_vals.iter().enumerate().take(j_cnt).fold(
                                1.0_f64,
                                |acc, (j, &v)| if j != k && j != m { acc * v } else { acc },
                            );
                            // d/d(eta_m) Phi(u - eta_m + eta_k) = -phi(...)
                            let dp_dm = -wq * pdf_vals[m] * other_prod;
                            d_etas[m] += dp_dm;
                            d_etas[k] -= dp_dm;
                        }
                    }
                }
                let prob_safe = prob.max(1e-300);
                ll += w_vec[i] * prob_safe.ln();
                if need_grad {
                    let scale = w_vec[i] / prob_safe;
                    for (m, &cat_i) in non_base.iter().enumerate() {
                        let d = scale * d_etas[cat_i];
                        let off = m * k_eq_p;
                        for j in 0..k_eq_p {
                            grad[off + j] += d * x_mat[i][j];
                        }
                    }
                }
            }
            (ll, grad)
        };

        let ll_fn = |theta: &[f64]| eval_ll_and_grad(theta, false).0;
        let grad_fn = |theta: &[f64]| eval_ll_and_grad(theta, true).1;
        let hess_fn = |theta: &[f64]| ee_num_hess_from_grad(&grad_fn, theta);

        // Warm start from mlogit scaled down to probit scale (~0.8)
        let mut x0 = vec![0.0; p];
        if let Ok(mf) = crate::regression::fit_mlogit_mle(
            ds,
            depvar_col,
            depvar_name.clone(),
            term_names.clone(),
            terms.clone(),
            &row_indices,
            noconstant,
            Some(base_outcome),
            VceMode::Oim,
            wspec,
        ) {
            for (slot, &c) in x0.iter_mut().zip(mf.coefs.iter().take(p)) {
                *slot = c * 0.8;
            }
        }

        let (x_b, _, _) = ee_bfgs_maximize(&ll_fn, &grad_fn, &x0, 120, 1e-5);
        let (coefs, ll, bread, _) = ee_nr_maximize(&ll_fn, &grad_fn, &hess_fn, &x_b, 25, 1e-7);

        let (vcov, n_clust) = match &vce {
            VceMode::Oim => (bread, None),
            _ => {
                let mut scores = vec![vec![0.0; p]; n_obs];
                let mut etas = vec![0.0; j_cnt];
                let mut d_etas = vec![0.0; j_cnt];
                let mut phi_vals = vec![0.0; j_cnt];
                let mut pdf_vals = vec![0.0; j_cnt];
                for i in 0..n_obs {
                    for (m, &cat_i) in non_base.iter().enumerate() {
                        let off = m * k_eq_p;
                        let mut e = 0.0;
                        for j in 0..k_eq_p {
                            e += x_mat[i][j] * coefs[off + j];
                        }
                        etas[cat_i] = e;
                    }
                    etas[base_idx] = 0.0;
                    let k = y_idx[i];
                    let eta_k = etas[k];
                    let mut prob = 0.0;
                    d_etas.fill(0.0);
                    for q in 0..intpoints {
                        let uq = u_nodes[q];
                        let wq = u_weights[q];
                        let mut prod = 1.0;
                        for j in 0..j_cnt {
                            if j == k {
                                continue;
                            }
                            let arg = uq - (etas[j] - eta_k);
                            phi_vals[j] = normal_cdf(arg);
                            pdf_vals[j] = ee_normal_pdf(arg);
                            prod *= phi_vals[j];
                        }
                        prob += wq * prod;
                        for m in 0..j_cnt {
                            if m == k {
                                continue;
                            }
                            let op: f64 = phi_vals.iter().enumerate().take(j_cnt).fold(
                                1.0_f64,
                                |acc, (j, &v)| if j != k && j != m { acc * v } else { acc },
                            );
                            let dp = -wq * pdf_vals[m] * op;
                            d_etas[m] += dp;
                            d_etas[k] -= dp;
                        }
                    }
                    let scale = w_vec[i] / prob.max(1e-300);
                    for (m, &cat_i) in non_base.iter().enumerate() {
                        let d = scale * d_etas[cat_i];
                        let off = m * k_eq_p;
                        for j in 0..k_eq_p {
                            scores[i][off + j] = d * x_mat[i][j];
                        }
                    }
                }
                let cl_slice = if cl_col.is_some() {
                    Some(cl_vec.as_slice())
                } else {
                    None
                };
                ee_sandwich_from_scores(&bread, &scores, cl_slice, true)
            }
        };
        let ses = ee_diag_sqrt(&vcov);

        // Parameter names matching mlogit (`eq:term`)
        let mut full_names = Vec::with_capacity(p);
        for &cat_i in &non_base {
            let eq = ee_fmt_cat_val(categories[cat_i]);
            for tn in &term_names {
                full_names.push(format!("{eq}:{tn}"));
            }
            if !noconstant {
                full_names.push(format!("{eq}:_cons"));
            }
        }
        let mut slope_idxs = Vec::new();
        for m in 0..n_eq {
            for j in 0..k_x {
                slope_idxs.push(m * k_eq_p + j);
            }
        }
        let (chi2_m, df_m) = ee_wald_chi2(&coefs, &vcov, &slope_idxs).unwrap_or((0.0, slope_idxs.len()));

        let fitted = FittedRegression {
            kind: ModelKind::Mlogit,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: full_names,
            terms,
            coefs,
            ses,
            vcov,
            noconstant,
            sample_mask,
            n_obs,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(ll),
            ll_0: None,
            chi2: Some(chi2_m),
            r2_p: None,
            rank: p,
            vce: vce.clone(),
            n_clust,
            offset_col: None,
            offset_is_log: false,
            categories,
            base_outcome: Some(base_outcome),
            extra_e: HashMap::new(),
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!(
                "{:<48}Number of obs = {:>6}",
                "Multinomial probit regression", obs_s
            );
            println!("{:<48}Wald chi2({df_m}) = {:>6.2}", "", chi2_m);
            println!(
                "Log likelihood = {:<31}Prob > chi2   = {:>6.4}",
                coef_table::fmt_g(ll, 10),
                chi2_sf(chi2_m, df_m.max(1) as f64)
            );
            coef_table::print_stata_coef_table(&fitted, Some(ds), &depvar_name, None, None, self.level, &[]);
        }

        let extra = vec![
            ("k_points".to_string(), Cell::Number(intpoints as f64)),
            ("k_out".to_string(), Cell::Number(j_cnt as f64)),
            ("k_eq".to_string(), Cell::Number(n_eq as f64)),
            ("baseout".to_string(), Cell::Number(base_outcome)),
        ];
        ee_commit_model(self, fitted, format!("mprobit {rest}"), Some("mprobit"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 9. slogit (Stereotype logistic regression)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_slogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("slogit", options);
        let dim_opt = opts.value(&["dimension", "dim", "d"]);
        let base_opt = opts.value(&["baseoutcome", "base", "b"]);
        let cns_opt = opts.value(&["constraints", "constraint", "cns"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "nonormalize", "nocnsreport", "coef"]);
        opts.accept_value(&["level", "l", "iterate", "iter", "initialize", "init"]);
        opts.finish()?;

        let dim: usize = dim_opt
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(1)
            .max(1);

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "slogit requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };

        let k_x = terms.len();
        let mut y_raw = Vec::new();
        let mut x_mat = Vec::new();
        let mut w_vec = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];
        for &r in &row_indices {
            let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            let mut x = Vec::with_capacity(k_x);
            let mut ok = true;
            for term in &terms {
                match term.eval(&ds.rows[r]) {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            sample_mask[r] = true;
            y_raw.push(yv);
            x_mat.push(x);
            w_vec.push(wi);
        }
        let n_obs = y_raw.len();
        if n_obs < 2 {
            return Err(rc_err(2000, "no observations"));
        }

        let mut categories = y_raw.clone();
        categories.sort_by(f64::total_cmp);
        categories.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let m_cat = categories.len();
        if m_cat < 3 {
            return Err(rc_err(2000, "slogit requires at least 3 outcome categories"));
        }
        let dim = dim.min(m_cat - 1).min(k_x.max(1));

        // Base outcome defaults to largest category (matching Stata `slogit`)
        let base_idx = match &base_opt {
            Some(bs) => {
                let bv = bs.trim().parse::<f64>().ok();
                if let Some(v) = bv {
                    categories
                        .iter()
                        .position(|&c| (c - v).abs() < 1e-12)
                        .ok_or_else(|| rc_err(198, format!("base outcome {bs} not found")))?
                } else {
                    m_cat - 1
                }
            }
            None => m_cat - 1,
        };
        let base_outcome = categories[base_idx];
        let non_base: Vec<usize> = (0..m_cat).filter(|&i| i != base_idx).collect();
        let n_nb = non_base.len(); // m - 1

        let y_mapped: Vec<usize> = y_raw
            .iter()
            .map(|&yv| {
                if (yv - base_outcome).abs() < 1e-12 {
                    n_nb
                } else {
                    non_base
                        .iter()
                        .position(|&ci| (categories[ci] - yv).abs() < 1e-12)
                        .unwrap()
                }
            })
            .collect();

        // Parameter layout:
        // [beta_{0..d, 0..k_x}, phi_{0..d, 0..n_nb}, theta_{0..n_nb}]
        let n_beta = dim * k_x;
        let n_phi = dim * n_nb;
        let p = n_beta + n_phi + n_nb;

        let cat_tag = |ci: usize, fallback: usize| -> String {
            let v = categories[ci];
            if v.is_finite() && v.fract().abs() < 1e-9 {
                format!("{}", v.round() as i64)
            } else {
                format!("{fallback}")
            }
        };
        let base_tag = cat_tag(base_idx, base_idx + 1);

        let mut full_names = Vec::with_capacity(p);
        for d in 0..dim {
            for tn in &term_names {
                if dim == 1 {
                    full_names.push(tn.clone());
                } else {
                    full_names.push(format!("dim{}:{tn}", d + 1));
                }
            }
        }
        for d in 0..dim {
            for (k, &ci) in non_base.iter().enumerate() {
                full_names.push(format!("phi{}_{}:_cons", d + 1, cat_tag(ci, k + 1)));
            }
        }
        for (k, &ci) in non_base.iter().enumerate() {
            full_names.push(format!("theta{}:_cons", cat_tag(ci, k + 1)));
        }

        // Corner constraints + optional user equality constraints from `constraints()`
        let mut is_fixed = vec![false; p];
        let mut fixed_val = vec![0.0; p];
        let mut is_corner_zero = vec![false; p];
        let mut alias_to: Vec<Option<usize>> = vec![None; p];
        let mut corner_cns: Vec<(usize, bool)> = Vec::new();
        for r in 0..dim {
            for k in 0..dim.min(n_nb) {
                let pi = n_beta + r * n_nb + k;
                is_fixed[pi] = true;
                let is_diag = r == k;
                fixed_val[pi] = if is_diag { 1.0 } else { 0.0 };
                if !is_diag {
                    is_corner_zero[pi] = true;
                }
                corner_cns.push((pi, is_diag));
            }
        }

        // Parse simple constraint IDs like `[phi1_2]_cons = [phi1_1]_cons` or `= #`
        let mut cns_lines = Vec::new();
        if let Some(cs) = cns_opt {
            for tok in cs.split(|c: char| c.is_whitespace() || c == ',') {
                if let Ok(cid) = tok.trim().parse::<usize>() {
                    if let Some(def) = self.constraints.get(&cid) {
                        cns_lines.push((cid, def.clone()));
                        if let Some((lhs, rhs)) = def.split_once('=') {
                            let l_idx = find_param_index(&full_names, lhs.trim()).ok();
                            let r_idx = find_param_index(&full_names, rhs.trim()).ok();
                            let r_num = rhs.trim().parse::<f64>().ok();
                            if let (Some(li), Some(ri)) = (l_idx, r_idx) {
                                if is_fixed[ri] && !is_fixed[li] {
                                    is_fixed[li] = true;
                                    fixed_val[li] = fixed_val[ri];
                                } else if is_fixed[li] && !is_fixed[ri] {
                                    is_fixed[ri] = true;
                                    fixed_val[ri] = fixed_val[li];
                                } else if !is_fixed[li] && !is_fixed[ri] {
                                    alias_to[li] = Some(ri);
                                }
                            } else if let (Some(li), Some(v)) = (l_idx, r_num) {
                                is_fixed[li] = true;
                                fixed_val[li] = v;
                            }
                        }
                    }
                }
            }
        }

        // Build free-parameter index mapping
        let free_idxs: Vec<usize> = (0..p)
            .filter(|&j| !is_fixed[j] && alias_to[j].is_none())
            .collect();
        let pf = free_idxs.len();
        let expand_theta = |th_free: &[f64]| -> Vec<f64> {
            let mut full = fixed_val.clone();
            for (fi, &pi) in free_idxs.iter().enumerate() {
                full[pi] = th_free[fi];
            }
            for j in 0..p {
                if let Some(target) = alias_to[j] {
                    full[j] = full[target];
                }
            }
            full
        };

        // Rescale covariates internally for numerical conditioning during MLE
        let mut x_scale = vec![1.0; k_x];
        for j in 0..k_x {
            let mx = x_mat.iter().map(|r| r[j].abs()).fold(0.0_f64, f64::max);
            if mx > 0.0 && mx.is_finite() {
                x_scale[j] = mx;
            }
        }
        let x_sc: Vec<Vec<f64>> = x_mat
            .iter()
            .map(|r| (0..k_x).map(|j| r[j] / x_scale[j]).collect())
            .collect();

        // eta_k = theta_k - sum_d phi_{d,k} * (x' beta_d)
        let eval_full_ll_grad = |full: &[f64], need_grad: bool| -> (f64, Vec<f64>) {
            let mut ll = 0.0;
            let mut g = if need_grad { vec![0.0; p] } else { Vec::new() };
            let mut xb = vec![0.0; dim];
            let mut etas = vec![0.0; m_cat];
            let mut probs = vec![0.0; m_cat];
            for i in 0..n_obs {
                for (d, xbd) in xb.iter_mut().enumerate() {
                    let off = d * k_x;
                    *xbd = x_sc[i]
                        .iter()
                        .zip(&full[off..off + k_x])
                        .map(|(x, c)| x * c)
                        .sum();
                }
                let mut max_e = 0.0_f64;
                for k in 0..n_nb {
                    let mut e = full[n_beta + n_phi + k];
                    for d in 0..dim {
                        e -= full[n_beta + d * n_nb + k] * xb[d];
                    }
                    etas[k] = e;
                    if e > max_e {
                        max_e = e;
                    }
                }
                etas[n_nb] = 0.0;
                let mut sum_e = 0.0;
                for k in 0..m_cat {
                    let ev = (etas[k] - max_e).exp();
                    probs[k] = ev;
                    sum_e += ev;
                }
                for pval in probs.iter_mut().take(m_cat) {
                    *pval /= sum_e;
                }
                let yi = y_mapped[i];
                ll += w_vec[i] * probs[yi].max(1e-300).ln();
                if need_grad {
                    let wi = w_vec[i];
                    for k in 0..n_nb {
                        let d_ek = wi * ((if yi == k { 1.0 } else { 0.0 }) - probs[k]);
                        g[n_beta + n_phi + k] += d_ek;
                        for d in 0..dim {
                            let phi_dk = full[n_beta + d * n_nb + k];
                            g[n_beta + d * n_nb + k] -= d_ek * xb[d];
                            let off = d * k_x;
                            for j in 0..k_x {
                                g[off + j] -= d_ek * phi_dk * x_sc[i][j];
                            }
                        }
                    }
                }
            }
            (ll, g)
        };

        let project_grad = |g_full: &[f64]| -> Vec<f64> {
            let mut g_free = vec![0.0; pf];
            for (fi, &pi) in free_idxs.iter().enumerate() {
                g_free[fi] = g_full[pi];
                for j in 0..p {
                    if alias_to[j] == Some(pi) {
                        g_free[fi] += g_full[j];
                    }
                }
            }
            g_free
        };

        let f_free = |th_free: &[f64]| -> f64 {
            let full = expand_theta(th_free);
            eval_full_ll_grad(&full, false).0
        };
        let g_free = |th_free: &[f64]| -> Vec<f64> {
            let full = expand_theta(th_free);
            project_grad(&eval_full_ll_grad(&full, true).1)
        };
        let h_free = |th_free: &[f64]| ee_num_hess_from_grad(&g_free, th_free);

        // Initialize with decreasing phi values from 1 toward 0; try both a clean
        // zero-beta start and (when well-scaled) an mlogit-based start, keeping the higher LL.
        let mut init_zero = fixed_val.clone();
        for k in 0..n_nb {
            if !is_fixed[n_beta + k] && alias_to[n_beta + k].is_none() {
                init_zero[n_beta + k] = (n_nb - k) as f64 / n_nb as f64;
            }
            let cnt_k = y_mapped.iter().filter(|&&y| y == k).count().max(1) as f64;
            let cnt_b = y_mapped.iter().filter(|&&y| y == n_nb).count().max(1) as f64;
            init_zero[n_beta + n_phi + k] = (cnt_k / cnt_b).ln();
        }
        let x0_zero: Vec<f64> = free_idxs.iter().map(|&pi| init_zero[pi]).collect();
        let (xb_z, _, _) = ee_bfgs_maximize(&f_free, &g_free, &x0_zero, 400, 1e-8);
        let (mut opt_free, mut ll, mut v_free, _) =
            ee_nr_maximize(&f_free, &g_free, &h_free, &xb_z, 60, 1e-10);

        if let Ok(mf) = crate::regression::fit_mlogit_mle(
            ds,
            depvar_col,
            depvar_name.clone(),
            term_names.clone(),
            terms.clone(),
            &row_indices,
            false,
            Some(base_outcome),
            VceMode::Oim,
            wspec,
        ) {
            let mut init_ml = init_zero.clone();
            let k_ml = k_x + 1;
            let mut sane = true;
            for j in 0..k_x.min(mf.coefs.len()) {
                let v = -mf.coefs[j] * x_scale[j];
                if !v.is_finite() || v.abs() > 10.0 {
                    sane = false;
                }
                init_ml[j] = v;
            }
            for k in 0..n_nb {
                let off = k * k_ml;
                if off + k_x < mf.coefs.len() {
                    let v = mf.coefs[off + k_x];
                    if !v.is_finite() || v.abs() > 20.0 {
                        sane = false;
                    }
                    init_ml[n_beta + n_phi + k] = v;
                }
            }
            if sane {
                let x0_ml: Vec<f64> = free_idxs.iter().map(|&pi| init_ml[pi]).collect();
                let (xb_m, _, _) = ee_bfgs_maximize(&f_free, &g_free, &x0_ml, 400, 1e-8);
                let (opt_m, ll_m, v_m, _) =
                    ee_nr_maximize(&f_free, &g_free, &h_free, &xb_m, 60, 1e-10);
                if ll_m.is_finite() && ll_m > ll + 1e-9 {
                    opt_free = opt_m;
                    ll = ll_m;
                    v_free = v_m;
                }
            }
        }

        // Unscale beta back to original covariate units
        let mut coefs = expand_theta(&opt_free);
        let mut vcov = vec![vec![0.0; p]; p];
        // Map free covariance to full p x p (handling aliases and beta scaling)
        let mut free_map = vec![Vec::<usize>::new(); pf];
        for (fi, &pi) in free_idxs.iter().enumerate() {
            free_map[fi].push(pi);
            for (j, alias) in alias_to.iter().enumerate() {
                if *alias == Some(pi) {
                    free_map[fi].push(j);
                }
            }
        }
        for fa in 0..pf {
            for fb in 0..pf {
                let val = v_free[fa][fb];
                for &pa in &free_map[fa] {
                    for &pb in &free_map[fb] {
                        vcov[pa][pb] = val;
                    }
                }
            }
        }
        let n_beta_scale = dim * k_x;
        for (idx, coef) in coefs.iter_mut().enumerate().take(n_beta_scale) {
            *coef /= x_scale[idx % k_x];
        }
        for (idx, row) in vcov.iter_mut().enumerate().take(n_beta_scale) {
            let scale = x_scale[idx % k_x];
            for cell in row.iter_mut() {
                *cell /= scale;
            }
        }
        let col_scales: Vec<f64> = (0..p)
            .map(|c| if c < n_beta_scale { x_scale[c % k_x] } else { 1.0 })
            .collect();
        for row in vcov.iter_mut().take(p) {
            for (c, cell) in row.iter_mut().enumerate().take(n_beta_scale) {
                *cell /= col_scales[c];
            }
        }
        let ses = ee_diag_sqrt(&vcov);
        let beta_idxs: Vec<usize> = (0..n_beta).collect();
        let (chi2_m, df_m) = ee_wald_chi2(&coefs, &vcov, &beta_idxs).unwrap_or((0.0, n_beta));

        let fitted = FittedRegression {
            kind: ModelKind::Mlogit,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: full_names.clone(),
            terms,
            coefs: coefs.clone(),
            ses: ses.clone(),
            vcov,
            noconstant: true,
            sample_mask,
            n_obs,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(ll),
            ll_0: None,
            chi2: Some(chi2_m),
            r2_p: None,
            rank: ee_matrix_rank(&v_free),
            vce,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: categories.clone(),
            base_outcome: Some(base_outcome),
            extra_e: HashMap::new(),
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!(
                "{:<48}Number of obs = {:>6}",
                "Stereotype logistic regression", obs_s
            );
            println!("{:<48}Wald chi2({df_m}) = {:>6.2}", "", chi2_m);
            println!(
                "Log likelihood = {:<31}Prob > chi2   = {:>6.4}",
                coef_table::fmt_g(ll, 10),
                chi2_sf(chi2_m, df_m.max(1) as f64)
            );
            for (cid, def) in &cns_lines {
                println!(" ({cid:>2})  {def}");
            }
            if cns_lines.is_empty() {
                for (idx, &(pi, is_diag)) in corner_cns.iter().enumerate() {
                    let (eq, cn) = ee_split_eq_name(&full_names[pi]);
                    let rhs_s = if is_diag { "1" } else { "0" };
                    println!(" ({:>2})  [{eq}]{cn} = {rhs_s}", idx + 1);
                }
            }
            let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            let lvl_txt = ee_fmt_level(self.level);
            println!("{}", "-".repeat(78));
            println!(
                "{depvar_name:>12}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                "Coefficient", "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            let print_row = |lbl: &str, i: usize| {
                if is_fixed[i] {
                    let tag = if is_corner_zero[i] {
                        "(omitted)"
                    } else {
                        "(constrained)"
                    };
                    println!("{lbl:>12}   {}  {tag}", ee_fmt_num_col(coefs[i], 11));
                } else {
                    let b = coefs[i];
                    let se = ses[i];
                    let z = if se > 0.0 { b / se } else { 0.0 };
                    let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                    println!(
                        "{lbl:>12}   {} {} {:>7.2} {:>8.3}   {} {}",
                        ee_fmt_num_col(b, 11),
                        ee_fmt_num_col(se, 10),
                        z,
                        pv,
                        ee_fmt_num_col(b - zcrit * se, 10),
                        ee_fmt_num_col(b + zcrit * se, 10)
                    );
                }
            };
            // Coefficient equations (standalone dim1/dim2 headers when dim > 1)
            for d in 0..dim {
                if d > 0 {
                    println!();
                }
                if dim > 1 {
                    println!("dim{}", d + 1);
                }
                let mut last_factor_var = String::new();
                for (j, tn) in term_names.iter().enumerate().take(k_x) {
                    let tn = tn.as_str();
                    let is_simple_factor = tn.contains('.')
                        && !tn.contains('#')
                        && !tn.contains('(')
                        && crate::dataset::parse_ts_op(tn).is_none();
                    let lbl = if is_simple_factor {
                        if let Some((lvl_part, vname)) = tn.split_once('.') {
                            let code_part = lvl_part
                                .trim_end_matches(['b', 'n', 'o']);
                            if vname != last_factor_var {
                                println!();
                                println!("{vname:>12}");
                                last_factor_var = vname.to_string();
                            }
                            coef_table::lookup_value_label(Some(ds), vname, code_part)
                                .unwrap_or_else(|| code_part.to_string())
                        } else {
                            last_factor_var.clear();
                            tn.to_string()
                        }
                    } else {
                        last_factor_var.clear();
                        tn.to_string()
                    };
                    print_row(&lbl, d * k_x + j);
                }
            }
            // Scale parameters (/phi{d}_{cat}) in sorted category order including base outcome
            for d in 0..dim {
                println!();
                for ci in 0..m_cat {
                    if ci == base_idx {
                        println!(
                            "{:>12}   {}  (base outcome)",
                            format!("/phi{}_{}", d + 1, base_tag),
                            ee_fmt_num_col(0.0, 11)
                        );
                    } else if let Some(k) = non_base.iter().position(|&nb| nb == ci) {
                        let pi = n_beta + d * n_nb + k;
                        let eq = ee_split_eq_name(&full_names[pi]).0;
                        print_row(&format!("/{eq}"), pi);
                    }
                }
            }
            // Intercept parameters (/theta{cat}) in sorted category order including base outcome
            println!();
            for ci in 0..m_cat {
                if ci == base_idx {
                    println!(
                        "{:>12}   {}  (base outcome)",
                        format!("/theta{base_tag}"),
                        ee_fmt_num_col(0.0, 11)
                    );
                } else if let Some(k) = non_base.iter().position(|&nb| nb == ci) {
                    let pi = n_beta + n_phi + k;
                    let eq = ee_split_eq_name(&full_names[pi]).0;
                    print_row(&format!("/{eq}"), pi);
                }
            }
            println!("{}", "-".repeat(78));
            let base_lbl = ee_extract_value_label(Some(ds), &depvar_name, base_outcome)
                .unwrap_or_else(|| ee_fmt_cat_val(base_outcome));
            println!("({depvar_name}={base_lbl} is the base outcome)");
        }

        let extra = vec![
            ("k_dim".to_string(), Cell::Number(dim as f64)),
            ("k_out".to_string(), Cell::Number(m_cat as f64)),
            ("baseout".to_string(), Cell::Number(base_outcome)),
            ("k_beta".to_string(), Cell::Number(n_beta as f64)),
            ("k_phi".to_string(), Cell::Number(n_phi as f64)),
        ];
        ee_commit_model(self, fitted, format!("slogit {rest}"), Some("slogit"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 10. ziologit & zioprobit (Zero-inflated ordered logit / probit)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_ziologit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_zio_common(rest, quiet, false)
    }

    pub(super) fn exec_zioprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_zio_common(rest, quiet, true)
    }

    fn exec_zio_common(&mut self, rest: &str, quiet: bool, is_probit: bool) -> Result<(), String> {
        let cmd = if is_probit { "zioprobit" } else { "ziologit" };
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse(cmd, options);
        let or_mode = !is_probit && opts.flag(&["or"]);
        let inflate_opt = opts.value(&["inflate", "inf"]);
        let offset_var = opts.value(&["offset", "off"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "coef", "nocnsreport"]);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;

        // Support replay: `ziologit, or`
        if main.trim().is_empty() {
            if let Some(ref reg) = self.last_regression {
                if !quiet {
                    let title = if is_probit {
                        "Zero-inflated ordered probit regression"
                    } else {
                        "Zero-inflated ordered logit regression"
                    };
                    let obs_s = coef_table::fmt_int_commas(reg.n_obs);
                    println!("{title:<48}Number of obs = {:>6}", obs_s);
                    println!(
                        "{:<48}Wald chi2({}) = {:>6.2}",
                        "",
                        reg.df_m,
                        reg.chi2.unwrap_or(0.0)
                    );
                    println!(
                        "Log likelihood = {:<31}Prob > chi2   = {:>6.4}",
                        coef_table::fmt_g(reg.ll.unwrap_or(0.0), 10),
                        chi2_sf(reg.chi2.unwrap_or(0.0), reg.df_m.max(1) as f64)
                    );
                    coef_table::print_stata_coef_table_opts(
                        reg,
                        self.dataset.as_ref(),
                        &reg.depvar_name,
                        None,
                        if or_mode { Some("Odds ratio") } else { None },
                        false,
                        self.level,
                        &[],
                    );
                }
                return Ok(());
            }
            return Err(rc_err(301, "last estimates not found"));
        }

        let inflate_raw = inflate_opt
            .ok_or_else(|| rc_err(198, format!("option inflate() required for {cmd}")))?;
        let (inf_main, inf_opts) = split_comma(&inflate_raw);
        let inf_nocons = split_option_tokens(inf_opts)
            .iter()
            .any(|t| is_noconstant_opt(t));
        let inf_tokens = split_names(inf_main.trim());

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, format!("{cmd} requires a dependent variable")));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (x_names, x_terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let (z_names, z_terms) = expand_rhs_design(ds, &inf_tokens, &row_indices)?;
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let offset_col = match &offset_var {
            Some(ov) => Some(ds.column_index(ov)?),
            None => None,
        };
        let cl_col = match &vce {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        let vce = match (vce, cl_col) {
            (VceMode::Cluster(_), Some(cc)) => VceMode::Cluster(ds.variables[cc].name.clone()),
            (v, _) => v,
        };

        let k_x = x_terms.len();
        let k_z = z_terms.len() + if inf_nocons { 0 } else { 1 };

        let mut y_raw = Vec::new();
        let mut x_mat = Vec::new();
        let mut z_mat = Vec::new();
        let mut off_vec = Vec::new();
        let mut w_vec = Vec::new();
        let mut cl_vec = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];

        for &r in &row_indices {
            let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let off_i = match offset_col {
                None => 0.0,
                Some(oc) => match ds.rows[r][oc].as_number() {
                    Some(v) => v,
                    None => continue,
                },
            };
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            let mut x = Vec::with_capacity(k_x);
            let mut ok = true;
            for t in &x_terms {
                match t.eval(&ds.rows[r]) {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            let mut z = Vec::with_capacity(k_z);
            for t in &z_terms {
                match t.eval(&ds.rows[r]) {
                    Some(v) => z.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if !inf_nocons {
                z.push(1.0);
            }
            sample_mask[r] = true;
            y_raw.push(yv);
            x_mat.push(x);
            z_mat.push(z);
            off_vec.push(off_i);
            w_vec.push(wi);
            if let Some(cc) = cl_col {
                cl_vec.push(format_cell_for_display(&ds.rows[r][cc]));
            }
        }
        let n_obs = y_raw.len();
        if n_obs < 4 {
            return Err(rc_err(2000, "no observations"));
        }

        let mut categories = y_raw.clone();
        categories.sort_by(f64::total_cmp);
        categories.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let n_cat = categories.len();
        if n_cat < 3 {
            return Err(rc_err(2000, format!("{cmd} requires at least 3 outcome categories")));
        }
        let n_cuts = n_cat - 1;
        let p = k_x + k_z + n_cuts;

        let y_idx: Vec<usize> = y_raw
            .iter()
            .map(|&yv| categories.iter().position(|&c| (c - yv).abs() < 1e-12).unwrap())
            .collect();

        // Standardize continuous columns for fast optimization on large datasets (e.g., 15,000 rows)
        let mut x_mean = vec![0.0; k_x];
        let mut x_sd = vec![1.0; k_x];
        for j in 0..k_x {
            let m = x_mat.iter().map(|r| r[j]).sum::<f64>() / n_obs as f64;
            let v = x_mat.iter().map(|r| (r[j] - m) * (r[j] - m)).sum::<f64>() / n_obs as f64;
            x_mean[j] = m;
            if v > 1e-12 {
                x_sd[j] = v.sqrt();
            }
        }
        let mut z_mean = vec![0.0; k_z];
        let mut z_sd = vec![1.0; k_z];
        let z_slopes = z_terms.len();
        for j in 0..z_slopes {
            let m = z_mat.iter().map(|r| r[j]).sum::<f64>() / n_obs as f64;
            let v = z_mat.iter().map(|r| (r[j] - m) * (r[j] - m)).sum::<f64>() / n_obs as f64;
            z_mean[j] = m;
            if v > 1e-12 {
                z_sd[j] = v.sqrt();
            }
        }
        let xs: Vec<Vec<f64>> = x_mat
            .iter()
            .map(|r| (0..k_x).map(|j| (r[j] - x_mean[j]) / x_sd[j]).collect())
            .collect();
        let zs: Vec<Vec<f64>> = z_mat
            .iter()
            .map(|r| {
                let mut v = Vec::with_capacity(k_z);
                for j in 0..z_slopes {
                    v.push((r[j] - z_mean[j]) / z_sd[j]);
                }
                if !inf_nocons {
                    v.push(1.0);
                }
                v
            })
            .collect();

        let cdf = |u: f64| if is_probit { normal_cdf(u) } else { ee_logistic(u) };
        let pdf = |u: f64| {
            if is_probit {
                ee_normal_pdf(u)
            } else {
                let s = ee_logistic(u);
                s * (1.0 - s)
            }
        };

        // Unconstrained optimization over (beta, gamma, a_cuts) with c_0 = a_0, c_k = c_{k-1} + exp(a_k)
        let eval_u = |u: &[f64], need_grad: bool| -> (f64, Vec<f64>) {
            let mut cuts = vec![0.0; n_cuts];
            cuts[0] = u[k_x + k_z];
            for c in 1..n_cuts {
                cuts[c] = cuts[c - 1] + u[k_x + k_z + c].clamp(-12.0, 12.0).exp();
            }
            let mut ll = 0.0;
            let mut g_cut = vec![0.0; n_cuts];
            let mut g = if need_grad { vec![0.0; p] } else { Vec::new() };
            for i in 0..n_obs {
                let mut eta = off_vec[i];
                for j in 0..k_x {
                    eta += xs[i][j] * u[j];
                }
                let mut zeta = 0.0;
                for j in 0..k_z {
                    zeta += zs[i][j] * u[k_x + j];
                }
                let ps = cdf(zeta); // Pr(susceptible / participating)
                let k = y_idx[i];
                if k == 0 {
                    let arg = cuts[0] - eta;
                    let fc = cdf(arg);
                    let prob = ((1.0 - ps) + ps * fc).max(1e-300);
                    ll += w_vec[i] * prob.ln();
                    if need_grad {
                        let scale = w_vec[i] / prob;
                        let dfc = pdf(arg);
                        let dps = pdf(zeta);
                        let d_eta = -scale * ps * dfc;
                        let d_zeta = scale * dps * (fc - 1.0);
                        for j in 0..k_x {
                            g[j] += d_eta * xs[i][j];
                        }
                        for j in 0..k_z {
                            g[k_x + j] += d_zeta * zs[i][j];
                        }
                        g_cut[0] += scale * ps * dfc;
                    }
                } else {
                    let fu = if k + 1 < n_cat { cdf(cuts[k] - eta) } else { 1.0 };
                    let fl = cdf(cuts[k - 1] - eta);
                    let diff = (fu - fl).max(1e-300);
                    let prob = (ps * diff).max(1e-300);
                    ll += w_vec[i] * prob.ln();
                    if need_grad {
                        let wi = w_vec[i];
                        let dfu = if k + 1 < n_cat { pdf(cuts[k] - eta) } else { 0.0 };
                        let dfl = pdf(cuts[k - 1] - eta);
                        let d_eta = wi * (-dfu + dfl) / diff;
                        let d_zeta = wi * pdf(zeta) / ps.max(1e-300);
                        for j in 0..k_x {
                            g[j] += d_eta * xs[i][j];
                        }
                        for j in 0..k_z {
                            g[k_x + j] += d_zeta * zs[i][j];
                        }
                        if k + 1 < n_cat {
                            g_cut[k] += wi * dfu / diff;
                        }
                        g_cut[k - 1] -= wi * dfl / diff;
                    }
                }
            }
            if need_grad {
                // Chain rule from cuts to unconstrained a_cuts
                let mut suffix = 0.0;
                for c in (1..n_cuts).rev() {
                    suffix += g_cut[c];
                    g[k_x + k_z + c] = suffix * u[k_x + k_z + c].clamp(-12.0, 12.0).exp();
                }
                g[k_x + k_z] = suffix + g_cut[0];
            }
            (ll, g)
        };

        // Initialize cuts from empirical cumulative probabilities
        let mut u0 = vec![0.0; p];
        let mut cum = 0.0;
        let mut prev_cut = 0.0;
        for c in 0..n_cuts {
            let cnt = y_idx.iter().filter(|&&y| y == c).count() as f64;
            cum += cnt / n_obs as f64;
            let pc = cum.clamp(0.02, 0.98);
            let cut_v = if is_probit {
                normal_inv_cdf(pc)
            } else {
                (pc / (1.0 - pc)).ln()
            };
            if c == 0 {
                u0[k_x + k_z] = cut_v;
            } else {
                u0[k_x + k_z + c] = (cut_v - prev_cut).max(0.1).ln();
            }
            prev_cut = cut_v;
        }
        let ll_u = |u: &[f64]| eval_u(u, false).0;
        let g_u = |u: &[f64]| eval_u(u, true).1;
        let (u_b, _, _) = ee_bfgs_maximize(&ll_u, &g_u, &u0, 200, 1e-6);
        let h_u = |u: &[f64]| ee_num_hess_from_grad(&g_u, u);
        let (u_opt, ll, _, _) = ee_nr_maximize(&ll_u, &g_u, &h_u, &u_b, 35, 1e-8);

        // Convert to natural (unstandardized beta, gamma, cuts) parameter vector
        let mut coefs = vec![0.0; p];
        let mut x_shift = 0.0;
        for j in 0..k_x {
            coefs[j] = u_opt[j] / x_sd[j];
            x_shift += coefs[j] * x_mean[j];
        }
        let mut z_shift = 0.0;
        for j in 0..z_slopes {
            coefs[k_x + j] = u_opt[k_x + j] / z_sd[j];
            z_shift += coefs[k_x + j] * z_mean[j];
        }
        if !inf_nocons {
            coefs[k_x + z_slopes] = u_opt[k_x + z_slopes] - z_shift;
        }
        coefs[k_x + k_z] = u_opt[k_x + k_z] + x_shift;
        for c in 1..n_cuts {
            coefs[k_x + k_z + c] =
                coefs[k_x + k_z + c - 1] + u_opt[k_x + k_z + c].clamp(-12.0, 12.0).exp();
        }

        // Compute exact OIM Hessian directly in original (beta, gamma, cuts) space
        let orig_grad = |th: &[f64]| -> Vec<f64> {
            let mut g = vec![0.0; p];
            let cuts = &th[k_x + k_z..];
            for i in 0..n_obs {
                let mut eta = off_vec[i];
                for j in 0..k_x {
                    eta += x_mat[i][j] * th[j];
                }
                let mut zeta = 0.0;
                for j in 0..k_z {
                    zeta += z_mat[i][j] * th[k_x + j];
                }
                let ps = cdf(zeta);
                let k = y_idx[i];
                if k == 0 {
                    let arg = cuts[0] - eta;
                    let fc = cdf(arg);
                    let prob = ((1.0 - ps) + ps * fc).max(1e-300);
                    let scale = w_vec[i] / prob;
                    let dfc = pdf(arg);
                    let dps = pdf(zeta);
                    let d_eta = -scale * ps * dfc;
                    let d_zeta = scale * dps * (fc - 1.0);
                    for j in 0..k_x {
                        g[j] += d_eta * x_mat[i][j];
                    }
                    for j in 0..k_z {
                        g[k_x + j] += d_zeta * z_mat[i][j];
                    }
                    g[k_x + k_z] += scale * ps * dfc;
                } else {
                    let fu = if k + 1 < n_cat { cdf(cuts[k] - eta) } else { 1.0 };
                    let fl = cdf(cuts[k - 1] - eta);
                    let diff = (fu - fl).max(1e-300);
                    let wi = w_vec[i];
                    let dfu = if k + 1 < n_cat { pdf(cuts[k] - eta) } else { 0.0 };
                    let dfl = pdf(cuts[k - 1] - eta);
                    let d_eta = wi * (-dfu + dfl) / diff;
                    let d_zeta = wi * pdf(zeta) / ps.max(1e-300);
                    for j in 0..k_x {
                        g[j] += d_eta * x_mat[i][j];
                    }
                    for j in 0..k_z {
                        g[k_x + j] += d_zeta * z_mat[i][j];
                    }
                    if k + 1 < n_cat {
                        g[k_x + k_z + k] += wi * dfu / diff;
                    }
                    g[k_x + k_z + k - 1] -= wi * dfl / diff;
                }
            }
            g
        };
        let h_orig = ee_num_hess_from_grad(&orig_grad, &coefs);
        let mut neg_h = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                neg_h[i][j] = -h_orig[i][j];
            }
        }
        let bread = ee_safe_invert_pos(&neg_h);
        let (vcov, n_clust) = match &vce {
            VceMode::Oim => (bread, None),
            _ => {
                let mut scores = vec![vec![0.0; p]; n_obs];
                let cuts = &coefs[k_x + k_z..];
                for i in 0..n_obs {
                    let mut eta = off_vec[i];
                    for j in 0..k_x {
                        eta += x_mat[i][j] * coefs[j];
                    }
                    let mut zeta = 0.0;
                    for j in 0..k_z {
                        zeta += z_mat[i][j] * coefs[k_x + j];
                    }
                    let ps = cdf(zeta);
                    let k = y_idx[i];
                    if k == 0 {
                        let arg = cuts[0] - eta;
                        let fc = cdf(arg);
                        let prob = ((1.0 - ps) + ps * fc).max(1e-300);
                        let scale = w_vec[i] / prob;
                        let dfc = pdf(arg);
                        let dps = pdf(zeta);
                        for j in 0..k_x {
                            scores[i][j] = -scale * ps * dfc * x_mat[i][j];
                        }
                        for j in 0..k_z {
                            scores[i][k_x + j] = scale * dps * (fc - 1.0) * z_mat[i][j];
                        }
                        scores[i][k_x + k_z] = scale * ps * dfc;
                    } else {
                        let fu = if k + 1 < n_cat { cdf(cuts[k] - eta) } else { 1.0 };
                        let fl = cdf(cuts[k - 1] - eta);
                        let diff = (fu - fl).max(1e-300);
                        let wi = w_vec[i];
                        let dfu = if k + 1 < n_cat { pdf(cuts[k] - eta) } else { 0.0 };
                        let dfl = pdf(cuts[k - 1] - eta);
                        for j in 0..k_x {
                            scores[i][j] = wi * (-dfu + dfl) / diff * x_mat[i][j];
                        }
                        for j in 0..k_z {
                            scores[i][k_x + j] = wi * pdf(zeta) / ps.max(1e-300) * z_mat[i][j];
                        }
                        if k + 1 < n_cat {
                            scores[i][k_x + k_z + k] = wi * dfu / diff;
                        }
                        scores[i][k_x + k_z + k - 1] = -wi * dfl / diff;
                    }
                }
                let cl_slice = if cl_col.is_some() {
                    Some(cl_vec.as_slice())
                } else {
                    None
                };
                ee_sandwich_from_scores(&bread, &scores, cl_slice, true)
            }
        };
        let ses = ee_diag_sqrt(&vcov);

        let mut full_names = Vec::with_capacity(p);
        for tn in &x_names {
            full_names.push(format!("{depvar_name}:{tn}"));
        }
        for tn in &z_names {
            full_names.push(format!("inflate:{tn}"));
        }
        if !inf_nocons {
            full_names.push("inflate:_cons".to_string());
        }
        for c in 0..n_cuts {
            full_names.push(format!("cut{}:_cons", c + 1));
        }
        let intensity_idxs: Vec<usize> = (0..k_x).collect();
        let (chi2_m, df_m) = ee_wald_chi2(&coefs, &vcov, &intensity_idxs).unwrap_or((0.0, k_x));

        let fitted = FittedRegression {
            kind: if is_probit {
                ModelKind::Oprobit
            } else {
                ModelKind::Ologit
            },
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: full_names,
            terms: x_terms,
            coefs,
            ses,
            vcov,
            noconstant: true,
            sample_mask,
            n_obs,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(ll),
            ll_0: None,
            chi2: Some(chi2_m),
            r2_p: None,
            rank: p,
            vce: vce.clone(),
            n_clust,
            offset_col,
            offset_is_log: false,
            categories,
            base_outcome: None,
            extra_e: HashMap::new(),
        };

        if !quiet {
            let title = if is_probit {
                "Zero-inflated ordered probit regression"
            } else {
                "Zero-inflated ordered logit regression"
            };
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!("{title:<48}Number of obs = {:>6}", obs_s);
            println!("{:<48}Wald chi2({df_m}) = {:>6.2}", "", chi2_m);
            println!(
                "Log likelihood = {:<31}Prob > chi2   = {:>6.4}",
                coef_table::fmt_g(ll, 10),
                chi2_sf(chi2_m, df_m.max(1) as f64)
            );
            coef_table::print_stata_coef_table_opts(
                &fitted,
                Some(ds),
                &depvar_name,
                None,
                if or_mode { Some("Odds ratio") } else { None },
                false,
                self.level,
                &[],
            );
        }

        let extra = vec![
            ("inflate".to_string(), Cell::String(inf_tokens.join(" "))),
            ("k_x".to_string(), Cell::Number(k_x as f64)),
            ("k_z".to_string(), Cell::Number(k_z as f64)),
            ("k_cat".to_string(), Cell::Number(n_cat as f64)),
            ("k_aux".to_string(), Cell::Number(n_cuts as f64)),
            ("inf_nocons".to_string(), Cell::Number(if inf_nocons { 1.0 } else { 0.0 })),
            (
                "link".to_string(),
                Cell::String(if is_probit { "probit" } else { "logit" }.to_string()),
            ),
        ];
        ee_commit_model(self, fitted, format!("{cmd} {rest}"), Some(cmd), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 11. rocfit (Binormal parametric ROC model)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_rocfit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("rocfit", options);
        let continuous_opt = opts.value(&["continuous"]);
        let generate_opt = opts.value(&["generate", "gen"]);
        let level_opt = opts.value(&["level", "l"]);
        opts.accept_flag(&["nolog", "coeflegend"]);
        opts.finish()?;
        let level = level_opt
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|&v| v > 0.0 && v < 100.0)
            .unwrap_or(self.level);

        if generate_opt.is_some() && continuous_opt.is_none() {
            return Err(rc_err(
                198,
                "generate() may be specified only with continuous()",
            ));
        }

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err(rc_err(102, "rocfit requires refvar and classvar"));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let gen_name_opt = if let Some(ref gn_raw) = generate_opt {
            let gn = gn_raw.trim().to_string();
            if gn.is_empty() {
                return Err(rc_err(198, "invalid generate() variable name"));
            }
            if ds.variables.iter().any(|v| v.name == gn) {
                return Err(rc_err(110, format!("variable {gn} already defined")));
            }
            Some(gn)
        } else {
            None
        };
        let ref_col = ds.column_index(&tokens[0])?;
        let cls_col = ds.column_index(&tokens[1])?;
        let ref_name = ds.variables[ref_col].name.clone();
        let cls_name = ds.variables[cls_col].name.clone();
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let ds_nrows = ds.row_count();
        let mut sample_mask = vec![false; ds_nrows];
        let mut pair_rows = Vec::new();
        let mut ratings = Vec::new();
        let mut pairs = Vec::new();
        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            let (Some(rv), Some(cv)) = (
                ds.rows[r][ref_col].as_number(),
                ds.rows[r][cls_col].as_number(),
            ) else {
                continue;
            };
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            sample_mask[r] = true;
            pair_rows.push(r);
            ratings.push(cv);
            pairs.push((rv != 0.0, cv, wi));
        }
        let n_obs = pairs.len();
        if n_obs < 4 {
            return Err(rc_err(2000, "no observations"));
        }

        let mut gen_col_vals: Option<Vec<Option<f64>>> = None;
        if let Some(ref c_raw) = continuous_opt {
            let ct = c_raw.trim();
            if ct != "." {
                let n_groups: usize = ct
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid continuous() value: {c_raw}")))?;
                if n_groups < 3 {
                    return Err(rc_err(198, "continuous() requires at least 3 groups"));
                }
                let mut min_r = f64::INFINITY;
                let mut max_r = f64::NEG_INFINITY;
                for &(_, cv, _) in &pairs {
                    if cv < min_r {
                        min_r = cv;
                    }
                    if cv > max_r {
                        max_r = cv;
                    }
                }
                let mut gvals = vec![None; ds_nrows];
                if max_r > min_r {
                    let width = (max_r - min_r) / (n_groups as f64);
                    ratings.clear();
                    for (idx, (_, cv, _)) in pairs.iter_mut().enumerate() {
                        let bin = ((*cv - min_r) / width)
                            .floor()
                            .clamp(0.0, (n_groups - 1) as f64) as usize
                            + 1;
                        let bf = bin as f64;
                        *cv = bf;
                        ratings.push(bf);
                        gvals[pair_rows[idx]] = Some(bf);
                    }
                } else {
                    for &r in &pair_rows {
                        gvals[r] = Some(1.0);
                    }
                }
                if gen_name_opt.is_some() {
                    gen_col_vals = Some(gvals);
                }
            }
        }

        ratings.sort_by(f64::total_cmp);
        ratings.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let k_cat = ratings.len();
        if k_cat < 3 {
            return Err(rc_err(2000, "rocfit requires at least 3 rating categories"));
        }
        if continuous_opt.is_none() && k_cat > 20 {
            return Err(rc_err(
                198,
                "rocfit requires continuous(#) when classvar has more than 20 distinct values",
            ));
        }
        let mut n0 = vec![0.0; k_cat];
        let mut n1 = vec![0.0; k_cat];
        for &(is_abn, cv, wi) in &pairs {
            let j = ratings
                .iter()
                .position(|&v| (v - cv).abs() < 1e-12)
                .unwrap_or(k_cat - 1);
            if is_abn {
                n1[j] += wi;
            } else {
                n0[j] += wi;
            }
        }
        let tot0: f64 = n0.iter().sum();
        let tot1: f64 = n1.iter().sum();
        if tot0 <= 0.0 || tot1 <= 0.0 {
            return Err(rc_err(2000, "insufficient case or control observations"));
        }
        let n_cuts = k_cat - 1;
        let p = 2 + n_cuts; // [a (intercept), b (slope), Z_1..Z_{k-1}]

        // Optimize with unconstrained cutpoints: Z_1 = u_2, Z_j = Z_{j-1} + exp(u_{j+1})
        let ll_u = |u: &[f64]| -> f64 {
            let a = u[0];
            let b = u[1];
            if b <= 1e-4 {
                return f64::NEG_INFINITY;
            }
            let mut z = vec![0.0; n_cuts];
            z[0] = u[2];
            for j in 1..n_cuts {
                z[j] = z[j - 1] + u[2 + j].clamp(-12.0, 12.0).exp();
            }
            let mut ll = 0.0;
            for j in 0..k_cat {
                let p0 = (if j + 1 < k_cat { normal_cdf(z[j]) } else { 1.0 }
                    - if j > 0 { normal_cdf(z[j - 1]) } else { 0.0 })
                .max(1e-300);
                let p1 = (if j + 1 < k_cat {
                    normal_cdf(b * z[j] - a)
                } else {
                    1.0
                } - if j > 0 {
                    normal_cdf(b * z[j - 1] - a)
                } else {
                    0.0
                })
                .max(1e-300);
                if n0[j] > 0.0 {
                    ll += n0[j] * p0.ln();
                }
                if n1[j] > 0.0 {
                    ll += n1[j] * p1.ln();
                }
            }
            ll
        };
        let g_u = |u: &[f64]| ee_num_grad(&ll_u, u);
        let h_u = |u: &[f64]| ee_num_hess_from_grad(&g_u, u);

        // Initial values from empirical probits
        let mut u0 = vec![0.0; p];
        let mut cum0 = 0.0;
        let mut prev_z = 0.0;
        for j in 0..n_cuts {
            cum0 += n0[j] / tot0.max(1.0);
            let zj = normal_inv_cdf(cum0.clamp(0.01, 0.99));
            if j == 0 {
                u0[2] = zj;
            } else {
                u0[2 + j] = (zj - prev_z).max(0.1).ln();
            }
            prev_z = zj;
        }
        u0[0] = 1.0; // intercept
        u0[1] = 1.0; // slope

        let (ub, _, _) = ee_bfgs_maximize(&ll_u, &g_u, &u0, 200, 1e-7);
        let (u_opt, ll, _, _) = ee_nr_maximize(&ll_u, &g_u, &h_u, &ub, 50, 1e-9);

        let mut coefs = vec![0.0; p];
        coefs[0] = u_opt[0];
        coefs[1] = u_opt[1];
        coefs[2] = u_opt[2];
        for j in 1..n_cuts {
            coefs[2 + j] = coefs[2 + j - 1] + u_opt[2 + j].clamp(-12.0, 12.0).exp();
        }

        // Exact OIM covariance directly in (a, b, Z) space
        let ll_orig = |th: &[f64]| -> f64 {
            let a = th[0];
            let b = th[1];
            let z = &th[2..];
            let mut l = 0.0;
            for j in 0..k_cat {
                let p0 = (if j + 1 < k_cat { normal_cdf(z[j]) } else { 1.0 }
                    - if j > 0 { normal_cdf(z[j - 1]) } else { 0.0 })
                .max(1e-300);
                let p1 = (if j + 1 < k_cat {
                    normal_cdf(b * z[j] - a)
                } else {
                    1.0
                } - if j > 0 {
                    normal_cdf(b * z[j - 1] - a)
                } else {
                    0.0
                })
                .max(1e-300);
                if n0[j] > 0.0 {
                    l += n0[j] * p0.ln();
                }
                if n1[j] > 0.0 {
                    l += n1[j] * p1.ln();
                }
            }
            l
        };
        let h_orig = ee_num_hess(&ll_orig, &coefs);
        let mut neg_h = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                neg_h[i][j] = -h_orig[i][j];
            }
        }
        let vcov = ee_safe_invert_pos(&neg_h);
        let ses = ee_diag_sqrt(&vcov);

        let a = coefs[0];
        let b = coefs[1];
        let d2 = 1.0 + b * b;
        let sq = d2.sqrt();
        let area = normal_cdf(a / sq);
        let da_d = ee_normal_pdf(a / sq) / sq;
        let db_d = -ee_normal_pdf(a / sq) * a * b / (d2 * sq);
        let var_area = da_d * da_d * vcov[0][0]
            + 2.0 * da_d * db_d * vcov[0][1]
            + db_d * db_d * vcov[1][1];
        let se_area = var_area.max(0.0).sqrt();

        // Additional indices from binormal fit
        let deltam = a / b;
        let se_delm = ((vcov[0][0] / (b * b))
            - 2.0 * a * vcov[0][1] / (b * b * b)
            + a * a * vcov[1][1] / (b * b * b * b))
        .max(0.0)
        .sqrt();
        let de = 2.0 * a / (1.0 + b);
        let g_de_a = 2.0 / (1.0 + b);
        let g_de_b = -2.0 * a / ((1.0 + b) * (1.0 + b));
        let se_de = (g_de_a * g_de_a * vcov[0][0]
            + 2.0 * g_de_a * g_de_b * vcov[0][1]
            + g_de_b * g_de_b * vcov[1][1])
        .max(0.0)
        .sqrt();
        let da = EE_SQRT_2 * a / sq;
        let g_da_a = EE_SQRT_2 / sq;
        let g_da_b = -EE_SQRT_2 * a * b / (d2 * sq);
        let se_da = (g_da_a * g_da_a * vcov[0][0]
            + 2.0 * g_da_a * g_da_b * vcov[0][1]
            + g_da_b * g_da_b * vcov[1][1])
        .max(0.0)
        .sqrt();

        // Goodness-of-fit chi2
        let zc = &coefs[2..];
        let mut chi2_gf = 0.0;
        for j in 0..k_cat {
            let p0 = (if j + 1 < k_cat { normal_cdf(zc[j]) } else { 1.0 }
                - if j > 0 { normal_cdf(zc[j - 1]) } else { 0.0 })
            .max(1e-12);
            let p1 = (if j + 1 < k_cat {
                normal_cdf(b * zc[j] - a)
            } else {
                1.0
            } - if j > 0 {
                normal_cdf(b * zc[j - 1] - a)
            } else {
                0.0
            })
            .max(1e-12);
            let e0 = tot0 * p0;
            let e1 = tot1 * p1;
            chi2_gf += (n0[j] - e0) * (n0[j] - e0) / e0 + (n1[j] - e1) * (n1[j] - e1) / e1;
        }
        let df_gf = k_cat.saturating_sub(3);
        let p_gf = if df_gf > 0 {
            chi2_sf(chi2_gf, df_gf as f64)
        } else {
            f64::NAN
        };

        let mut names = vec!["intercept".to_string(), "slope".to_string()];
        for j in 0..n_cuts {
            names.push(format!("cut{}:_cons", j + 1));
        }

        if !quiet {
            let title = format!("Binormal model of {ref_name} on {cls_name}");
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!("{title:<48}Number of obs = {obs_s}");
            println!(
                "{:<48}Goodness-of-fit chi2({df_gf}) = {:>5.2}",
                "", chi2_gf
            );
            println!("{:<48}Prob > chi2              = {:>6.4}", "", p_gf);
            println!("Log likelihood = {}", coef_table::fmt_g(ll, 10));
            let zcrit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
            let lvl_txt = ee_fmt_level(level);
            println!("{}", "-".repeat(78));
            println!(
                "{:>14}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                "", "Coefficient", "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            for i in 0..p {
                let lbl = if i == 0 {
                    "intercept".to_string()
                } else if i == 1 {
                    "slope (*)".to_string()
                } else {
                    format!("/cut{}", i - 1)
                };
                let b_i = coefs[i];
                let se_i = ses[i];
                let z_i = if i == 1 {
                    (b_i - 1.0) / se_i
                } else {
                    b_i / se_i
                };
                let p_i = 2.0 * (1.0 - normal_cdf(z_i.abs()));
                println!(
                    "{lbl:>14}   {:>11.6} {:>10.6} {:>7.2} {:>8.3}   {:>10.6} {:>10.6}",
                    b_i,
                    se_i,
                    z_i,
                    p_i,
                    b_i - zcrit * se_i,
                    b_i + zcrit * se_i
                );
            }
            println!("{}", "-".repeat(78));
            println!("{:>43}Indices from binormal fit", "");
            println!(
                "{:>14}   {:>11} {:>10}                     [{lvl_txt}% conf. interval]",
                "Index", "Estimate", "Std. err."
            );
            println!("{}", "-".repeat(78));
            for (nm, val, se) in [
                ("ROC area", area, se_area),
                ("delta(m)", deltam, se_delm),
                ("d(e)", de, se_de),
                ("d(a)", da, se_da),
            ] {
                println!(
                    "{nm:>14}   {:>11.6} {:>10.6}                   {:>10.6} {:>10.6}",
                    val,
                    se,
                    val - zcrit * se,
                    val + zcrit * se
                );
            }
            println!("{}", "-".repeat(78));
            println!(" (*) z test for slope==1");
        }

        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("rocfit".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("rocfit {rest}")));
        eres.insert("depvar".to_string(), Cell::String(format!("{ref_name} {cls_name}")));
        eres.insert("refvar".to_string(), Cell::String(ref_name.clone()));
        eres.insert("classvar".to_string(), Cell::String(cls_name.clone()));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("ll".to_string(), Cell::Number(ll));
        eres.insert("area".to_string(), Cell::Number(area));
        eres.insert("se_area".to_string(), Cell::Number(se_area));
        eres.insert("deltam".to_string(), Cell::Number(deltam));
        eres.insert("se_delm".to_string(), Cell::Number(se_delm));
        eres.insert("de".to_string(), Cell::Number(de));
        eres.insert("se_de".to_string(), Cell::Number(se_de));
        eres.insert("da".to_string(), Cell::Number(da));
        eres.insert("se_da".to_string(), Cell::Number(se_da));
        eres.insert("chi2_gf".to_string(), Cell::Number(chi2_gf));
        eres.insert("df_gf".to_string(), Cell::Number(df_gf as f64));
        eres.insert("p_gf".to_string(), Cell::Number(p_gf));
        eres.insert("vce".to_string(), Cell::String("oim".to_string()));
        if let (Some(gen_name), Some(gvals)) = (gen_name_opt, gen_col_vals) {
            if let Some(ds_mut) = self.dataset.as_mut() {
                ds_mut.variables.push(VariableMeta {
                    name: gen_name,
                    storage_type: VariableType::Float,
                    format: "%9.0g".to_string(),
                    value_label: String::new(),
                    label: format!("{cls_name} classification group"),
                });
                for (r, v) in gvals.into_iter().enumerate() {
                    ds_mut.rows[r].push(v.map_or(Cell::Missing, Cell::Number));
                }
            }
        }
        ee_commit_eclass_only(self, &names, &coefs, &vcov, sample_mask.clone(), None, eres, Vec::new());
        self.last_regression = Some(FittedRegression {
            kind: ModelKind::Probit,
            depvar_col: ref_col,
            depvar_name: ref_name,
            term_names: vec![cls_name],
            terms: vec![DesignTerm::Continuous(cls_col)],
            coefs: vec![1.0],
            ses: vec![0.0],
            vcov: vec![vec![0.0]],
            noconstant: true,
            sample_mask,
            n_obs,
            df_m: 1,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(ll),
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank: 1,
            vce: VceMode::Oim,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        });
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 12. rocreg (Nonparametric bootstrap & parametric probit ROC regression)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_rocreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("rocreg", options);
        let probit_mode = opts.flag(&["probit"]);
        let ml_mode = opts.flag(&["ml"]);
        let tiecorrected = opts.flag(&["tiecorrected", "tiecorr"]);
        let nobootstrap = opts.flag(&["nobootstrap", "noboot"]);
        let bootcc = opts.flag(&["bootcc"]);
        let nobstrata = opts.flag(&["nobstrata"]);
        let ctrlfprall = opts.flag(&["ctrlfprall"]);
        let ctrlcov_opt = opts.value(&["ctrlcov"]);
        let ctrlmodel_raw = opts.value(&["ctrlmodel"]);
        let roccov_opt = opts.value(&["roccov"]);
        let cluster_opt = opts.value(&["cluster", "cl"]);
        let bseed_opt = opts.value(&["bseed"]);
        let breps_opt = opts.value(&["breps"]);
        let bsave_opt = opts.value(&["bsave"]);
        let fprpts_opt = opts.value(&["fprpts"]);
        let pvc_opt = opts
            .value(&["pvc"])
            .unwrap_or_else(|| if ml_mode { "normal".into() } else { "empirical".into() });
        let roc_opt = opts.value(&["roc"]);
        let invroc_opt = opts.value(&["invroc"]);
        let pauc_opt = opts.value(&["pauc"]);
        let auc_flag = opts.flag(&["auc"]);
        let level_opt = opts.value(&["level", "l"]);
        opts.accept_flag(&["nodots", "nolog"]);
        opts.accept_value(&["bfile"]);
        opts.finish()?;

        let level = level_opt
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|&v| v > 0.0 && v < 100.0)
            .unwrap_or(self.level);
        let ctrlmodel_opt = ctrlmodel_raw
            .unwrap_or_else(|| if ml_mode { "linear".into() } else { "strata".into() });
        let breps: usize = breps_opt
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(1000)
            .max(2);
        let fprpts: usize = fprpts_opt
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(10)
            .max(2);
        let bseed: u64 = bseed_opt
            .and_then(|s| s.trim().parse::<u64>().ok())
            .unwrap_or(123_456_789);
        let ctrl_linear = ctrlmodel_opt.to_ascii_lowercase().starts_with("lin");
        let pvc_normal = ml_mode || pvc_opt.to_ascii_lowercase().starts_with("nor");

        let parse_numlist = |opt: &Option<String>| -> Vec<f64> {
            let Some(ref s) = opt else {
                return Vec::new();
            };
            s.split(|c: char| c.is_whitespace() || c == ',')
                .filter_map(|tok| tok.trim().parse::<f64>().ok())
                .filter(|v| v.is_finite())
                .collect()
        };
        let roc_vals = parse_numlist(&roc_opt);
        let invroc_vals = parse_numlist(&invroc_opt);
        let pauc_vals = parse_numlist(&pauc_opt);

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err(rc_err(102, "rocreg requires refvar and classvar"));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let ref_col = ds.column_index(&tokens[0])?;
        let ref_name = ds.variables[ref_col].name.clone();
        let mut cls_cols = Vec::with_capacity(tokens.len() - 1);
        let mut cls_names = Vec::with_capacity(tokens.len() - 1);
        for tok in &tokens[1..] {
            let cc = ds.column_index(tok)?;
            cls_names.push(ds.variables[cc].name.clone());
            cls_cols.push(cc);
        }
        let n_cls = cls_cols.len();

        let ctrl_names: Vec<String> = ctrlcov_opt
            .map(|s| split_names(&s))
            .unwrap_or_default();
        let mut ctrl_cols = Vec::new();
        for cn in &ctrl_names {
            ctrl_cols.push(ds.column_index(cn)?);
        }
        let roc_names: Vec<String> = roccov_opt
            .map(|s| split_names(&s))
            .unwrap_or_default();
        let mut roc_cols = Vec::new();
        for rn in &roc_names {
            roc_cols.push(ds.column_index(rn)?);
        }
        let cl_col = match &cluster_opt {
            Some(cv) => Some(ds.column_index(cv)?),
            None => None,
        };
        let cl_name = cl_col.map(|c| ds.variables[c].name.clone());

        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut sample_mask = vec![false; ds.row_count()];
        let mut sample_rows: Vec<usize> = Vec::new();
        let mut d_vec: Vec<bool> = Vec::new();
        let mut y_mats: Vec<Vec<f64>> = vec![Vec::new(); n_cls];
        let mut ctrl_mat: Vec<Vec<f64>> = Vec::new();
        let mut roc_mat: Vec<Vec<f64>> = Vec::new();
        let mut cl_keys: Vec<String> = Vec::new();

        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            let Some(rv) = ds.rows[r][ref_col].as_number() else {
                continue;
            };
            let is_case = rv != 0.0;
            let mut yvals = Vec::with_capacity(n_cls);
            let mut ok = true;
            for &cc in &cls_cols {
                match ds.rows[r][cc].as_number() {
                    Some(v) => yvals.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            let mut cvals = Vec::with_capacity(ctrl_cols.len());
            for &cc in &ctrl_cols {
                match ds.rows[r][cc].as_number() {
                    Some(v) => cvals.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            // ROC covariates are only defined/required for cases (d == 1);
            // controls (d == 0) may legitimately have missing roccov values (e.g. `xd` in dp.dta).
            let mut rvals = Vec::with_capacity(roc_cols.len());
            if is_case {
                for &rc in &roc_cols {
                    match ds.rows[r][rc].as_number() {
                        Some(v) => rvals.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
            } else {
                for &rc in &roc_cols {
                    rvals.push(ds.rows[r][rc].as_number().unwrap_or(f64::NAN));
                }
            }
            if let Some(cc) = cl_col {
                if ds.rows[r][cc].is_missing() {
                    continue;
                }
            }
            sample_mask[r] = true;
            sample_rows.push(r);
            d_vec.push(is_case);
            for (ci, v) in yvals.into_iter().enumerate() {
                y_mats[ci].push(v);
            }
            ctrl_mat.push(cvals);
            roc_mat.push(rvals);
            if let Some(cc) = cl_col {
                cl_keys.push(format_cell_for_display(&ds.rows[r][cc]));
            }
        }
        let n_obs = d_vec.len();
        if n_obs < 4 {
            return Err(rc_err(2000, "no observations"));
        }
        let n_cases_total = d_vec.iter().filter(|&&d| d).count();
        let n_ctrls_total = n_obs - n_cases_total;
        if n_cases_total < 1 || n_ctrls_total < 2 {
            return Err(rc_err(2000, "insufficient case or control observations"));
        }

        let zcrit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
        let lvl_txt = ee_fmt_level(level);
        let stata_pct = |sorted: &[f64], prob: f64| -> f64 {
            let m = sorted.len();
            if m == 0 {
                return f64::NAN;
            }
            if m == 1 {
                return sorted[0];
            }
            let h = prob.clamp(0.0, 1.0) * m as f64;
            let idx = h.floor() as usize;
            if (h - idx as f64).abs() < 1e-12 && idx >= 1 && idx < m {
                0.5 * (sorted[idx - 1] + sorted[idx])
            } else {
                let k = (h.ceil() as usize).clamp(1, m);
                sorted[k - 1]
            }
        };
        let fmt_rocreg_num = |x: f64, width: usize| -> String {
            if !x.is_finite() {
                return format!("{:>width$}", ".");
            }
            if x == 0.0 {
                return format!("{:>width$}", "0");
            }
            ee_fmt_num_col(x, width)
        };
        let fmt_rocreg_arg = |x: f64| -> String {
            if x > 0.0 && x < 1.0 {
                let s = format!("{x:.6}");
                let trimmed = s.trim_end_matches('0').trim_end_matches('.');
                trimmed.strip_prefix('0').unwrap_or(trimmed).to_string()
            } else {
                let s = format!("{x:.6}");
                s.trim_end_matches('0').trim_end_matches('.').to_string()
            }
        };
        let boot_summary = |obs: f64, draws: &[f64]| -> (f64, f64, f64, f64, f64, f64, f64, f64, f64) {
            let m = draws.len();
            if m < 2 {
                return (
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                    f64::NAN,
                );
            }
            let mf = m as f64;
            let mean = draws.iter().sum::<f64>() / mf;
            let var = draws.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (mf - 1.0);
            let se = var.max(0.0).sqrt();
            let bias = mean - obs;
            let mut sorted = draws.to_vec();
            sorted.sort_by(f64::total_cmp);
            let alpha = 1.0 - level / 100.0;
            let p_lo = stata_pct(&sorted, alpha / 2.0);
            let p_hi = stata_pct(&sorted, 1.0 - alpha / 2.0);
            let n_lt = draws.iter().filter(|&&v| v < obs).count() as f64;
            let n_le = draws.iter().filter(|&&v| v <= obs).count() as f64;
            let p0 = if n_lt == 0.0 && n_le > 0.0 {
                (0.5 * n_le / mf).clamp(1e-6, 1.0 - 1e-6)
            } else {
                (n_lt / mf).clamp(1e-6, 1.0 - 1e-6)
            };
            let z0 = normal_inv_cdf(p0);
            let a_lo = normal_cdf(2.0 * z0 - zcrit);
            let a_hi = normal_cdf(2.0 * z0 + zcrit);
            let bc_lo = stata_pct(&sorted, a_lo);
            let bc_hi = stata_pct(&sorted, a_hi);
            (bias, se, z0, obs - zcrit * se, obs + zcrit * se, p_lo, p_hi, bc_lo, bc_hi)
        };
        let make_ci_mat = |names: &[String], los: &[f64], his: &[f64]| -> StataMatrix {
            let k = names.len();
            let mut data = Vec::with_capacity(2 * k);
            data.extend_from_slice(los);
            data.extend_from_slice(his);
            let (mut col_eqs, mut col_names) = (Vec::with_capacity(k), Vec::with_capacity(k));
            for nm in names {
                let (eq, cn) = ee_split_eq_name(nm);
                col_eqs.push(eq);
                col_names.push(cn);
            }
            StataMatrix {
                rows: 2,
                cols: k,
                data,
                row_names: vec!["ll".to_string(), "ul".to_string()],
                row_eqs: vec!["_".to_string(), "_".to_string()],
                col_names,
                col_eqs,
            }
        };

        // Group indices for cluster bootstrap (and optional case-control stratification)
        let cluster_groups: Vec<Vec<usize>> = if cl_col.is_some() {
            let mut map: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
            for (i, k) in cl_keys.iter().enumerate() {
                map.entry(k.as_str()).or_default().push(i);
            }
            map.into_values().collect()
        } else {
            (0..n_obs).map(|i| vec![i]).collect()
        };
        let n_clusters = if cl_col.is_some() {
            Some(cluster_groups.len())
        } else {
            None
        };
        let use_bootcc = bootcc && !nobstrata && cl_col.is_none();
        let ctrl_pool: Vec<usize> = (0..n_obs).filter(|&i| !d_vec[i]).collect();
        let case_pool: Vec<usize> = (0..n_obs).filter(|&i| d_vec[i]).collect();

        // Build control stratum keys for ctrlmodel(strata)
        let stratum_keys: Vec<String> = if !ctrl_linear && !ctrl_cols.is_empty() {
            (0..n_obs)
                .map(|i| {
                    ctrl_mat[i]
                        .iter()
                        .map(|v| coef_table::fmt_g(*v, 12))
                        .collect::<Vec<_>>()
                        .join("|")
                })
                .collect()
        } else {
            vec![String::new(); n_obs]
        };

        // Helper: compute placement values PV_i = 1 - F_0(y_i) for cases in `idxs`
        // Returns (case_indices, case_pvs, per_case_stratum_grid_idx, grids)
        let compute_pv_and_grids = |cls_i: usize, idxs: &[usize], need_ctrl_grid: bool| -> PlacementValues {
            let y_col = &y_mats[cls_i];
            if ctrl_linear && !ctrl_cols.is_empty() {
                let kc = ctrl_cols.len() + 1;
                let mut ctrl_r = Vec::new();
                let mut ctrl_x = Vec::new();
                for &i in idxs {
                    if !d_vec[i] {
                        ctrl_r.push(y_col[i]);
                        let mut x = ctrl_mat[i].clone();
                        x.push(1.0);
                        ctrl_x.push(x);
                    }
                }
                if ctrl_r.len() < kc + 1 {
                    return None;
                }
                let mut xtx = vec![vec![0.0; kc]; kc];
                let mut xty = vec![0.0; kc];
                for (ri, x) in ctrl_x.iter().enumerate() {
                    for a in 0..kc {
                        xty[a] += x[a] * ctrl_r[ri];
                        for b in 0..kc {
                            xtx[a][b] += x[a] * x[b];
                        }
                    }
                }
                let g = solve_linear_system(&xtx, &xty).ok()?;
                let mut ctrl_res = Vec::with_capacity(ctrl_r.len());
                let mut rss = 0.0;
                for (ri, x) in ctrl_x.iter().enumerate() {
                    let pred: f64 = x.iter().zip(&g).map(|(a, b)| a * b).sum();
                    let e = ctrl_r[ri] - pred;
                    rss += e * e;
                    ctrl_res.push(e);
                }
                let sd = (rss / (ctrl_r.len().saturating_sub(kc)).max(1) as f64)
                    .sqrt()
                    .max(1e-12);
                ctrl_res.sort_by(f64::total_cmp);
                let n0 = ctrl_res.len() as f64;
                let mut case_idxs = Vec::new();
                let mut case_pvs = Vec::new();
                for &i in idxs {
                    if !d_vec[i] {
                        continue;
                    }
                    let mut pred = g[ctrl_cols.len()];
                    for j in 0..ctrl_cols.len() {
                        pred += g[j] * ctrl_mat[i][j];
                    }
                    let res_i = y_col[i] - pred;
                    let pv = if pvc_normal {
                        1.0 - normal_cdf(res_i / sd)
                    } else if tiecorrected {
                        let lo = ctrl_res.partition_point(|&v| v < res_i);
                        let hi = ctrl_res.partition_point(|&v| v <= res_i);
                        (ctrl_res.len() as f64 - lo as f64 - 0.5 * (hi - lo) as f64) / n0
                    } else {
                        let lo = ctrl_res.partition_point(|&v| v < res_i);
                        (ctrl_res.len() - lo) as f64 / n0
                    };
                    case_idxs.push(i);
                    case_pvs.push(pv.clamp(0.0, 1.0));
                }
                if case_pvs.is_empty() {
                    return None;
                }
                let grid = if need_ctrl_grid {
                    let mut vals = Vec::with_capacity(ctrl_res.len());
                    for &v in &ctrl_res {
                        let f = if pvc_normal {
                            1.0 - normal_cdf(v / sd)
                        } else if tiecorrected {
                            let lo = ctrl_res.partition_point(|&u| u < v);
                            let hi = ctrl_res.partition_point(|&u| u <= v);
                            (ctrl_res.len() as f64 - lo as f64 - 0.5 * (hi - lo) as f64) / n0
                        } else {
                            let lo = ctrl_res.partition_point(|&u| u < v);
                            (ctrl_res.len() - lo) as f64 / n0
                        };
                        if f > 0.0 && f < 1.0 {
                            vals.push(f);
                        }
                    }
                    vals.sort_by(f64::total_cmp);
                    vals.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                    vals
                } else {
                    (1..=fprpts).map(|m| m as f64 / (fprpts + 1) as f64).collect()
                };
                let gidx = vec![0usize; case_idxs.len()];
                Some((case_idxs, case_pvs, gidx, vec![grid]))
            } else {
                // Stratified (or unadjusted single-stratum) control distribution
                let mut strata_ctrls: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
                let mut global_ctrls = Vec::new();
                for &i in idxs {
                    if !d_vec[i] {
                        let yv = y_col[i];
                        global_ctrls.push(yv);
                        strata_ctrls
                            .entry(stratum_keys[i].as_str())
                            .or_default()
                            .push(yv);
                    }
                }
                if global_ctrls.is_empty() {
                    return None;
                }
                global_ctrls.sort_by(f64::total_cmp);
                let mut stratum_stats: BTreeMap<&str, (Vec<f64>, f64, f64, usize)> =
                    BTreeMap::new();
                let mut grids: Vec<Vec<f64>> = Vec::new();
                let default_grid: Vec<f64> =
                    (1..=fprpts).map(|m| m as f64 / (fprpts + 1) as f64).collect();
                if !need_ctrl_grid {
                    grids.push(default_grid.clone());
                }
                for (k, mut v) in strata_ctrls {
                    v.sort_by(f64::total_cmp);
                    let n0 = v.len() as f64;
                    let mean = v.iter().sum::<f64>() / n0;
                    let var = if v.len() > 1 {
                        v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (n0 - 1.0)
                    } else {
                        1.0
                    };
                    let sd = var.sqrt().max(1e-12);
                    let gid = if need_ctrl_grid {
                        let mut g = Vec::with_capacity(v.len());
                        for &yv in &v {
                            let f = if pvc_normal {
                                1.0 - normal_cdf((yv - mean) / sd)
                            } else if tiecorrected {
                                let lo = v.partition_point(|&u| u < yv);
                                let hi = v.partition_point(|&u| u <= yv);
                                (v.len() as f64 - lo as f64 - 0.5 * (hi - lo) as f64) / n0
                            } else {
                                let lo = v.partition_point(|&u| u < yv);
                                (v.len() - lo) as f64 / n0
                            };
                            if f > 0.0 && f < 1.0 {
                                g.push(f);
                            }
                        }
                        g.sort_by(f64::total_cmp);
                        g.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                        let id = grids.len();
                        grids.push(g);
                        id
                    } else {
                        0
                    };
                    stratum_stats.insert(k, (v, mean, sd, gid));
                }
                let mut case_idxs = Vec::new();
                let mut case_pvs = Vec::new();
                let mut gidx = Vec::new();
                for &i in idxs {
                    if !d_vec[i] {
                        continue;
                    }
                    let key = stratum_keys[i].as_str();
                    let Some((ctrls, mean, sd, gid)) = stratum_stats.get(key) else {
                        continue;
                    };
                    let yc = y_col[i];
                    let n0 = ctrls.len() as f64;
                    let pv = if pvc_normal {
                        1.0 - normal_cdf((yc - *mean) / *sd)
                    } else if tiecorrected {
                        let lo = ctrls.partition_point(|&u| u < yc);
                        let hi = ctrls.partition_point(|&u| u <= yc);
                        (ctrls.len() as f64 - lo as f64 - 0.5 * (hi - lo) as f64) / n0
                    } else {
                        let lo = ctrls.partition_point(|&u| u < yc);
                        (ctrls.len() - lo) as f64 / n0
                    };
                    case_idxs.push(i);
                    case_pvs.push(pv.clamp(0.0, 1.0));
                    gidx.push(*gid);
                }
                if case_pvs.is_empty() {
                    return None;
                }
                Some((case_idxs, case_pvs, gidx, grids))
            }
        };

        if !probit_mode {
            // --- Nonparametric ROC estimation ---
            let want_roc = !roc_vals.is_empty();
            let want_invroc = !invroc_vals.is_empty();
            let want_pauc = !pauc_vals.is_empty();
            let want_auc = auc_flag || (!want_roc && !want_invroc && !want_pauc);

            #[derive(Clone, Copy)]
            enum NpStatKind {
                Auc,
                Roc(f64),
                InvRoc(f64),
                PAuc(f64),
            }
            struct NpStatSpec {
                cls_i: usize,
                kind: NpStatKind,
                name: String,
            }
            let mut specs: Vec<NpStatSpec> = Vec::new();
            for (ci, cn) in cls_names.iter().enumerate() {
                if want_auc {
                    let nm = if n_cls == 1 {
                        "AUC".to_string()
                    } else {
                        format!("{cn}:AUC")
                    };
                    specs.push(NpStatSpec {
                        cls_i: ci,
                        kind: NpStatKind::Auc,
                        name: nm,
                    });
                }
                for (k, &u) in roc_vals.iter().enumerate() {
                    specs.push(NpStatSpec {
                        cls_i: ci,
                        kind: NpStatKind::Roc(u),
                        name: format!("{cn}:roc_{}", k + 1),
                    });
                }
                for (k, &r) in invroc_vals.iter().enumerate() {
                    specs.push(NpStatSpec {
                        cls_i: ci,
                        kind: NpStatKind::InvRoc(r),
                        name: format!("{cn}:invroc_{}", k + 1),
                    });
                }
                for (k, &a) in pauc_vals.iter().enumerate() {
                    specs.push(NpStatSpec {
                        cls_i: ci,
                        kind: NpStatKind::PAuc(a),
                        name: format!("{cn}:pauc_{}", k + 1),
                    });
                }
            }
            let k_stat = specs.len();

            let compute_np_vec = |idxs: &[usize]| -> Option<Vec<f64>> {
                let mut out = Vec::with_capacity(k_stat);
                let mut pvs_cache: Vec<Option<Vec<f64>>> = vec![None; n_cls];
                for (ci, slot) in pvs_cache.iter_mut().enumerate().take(n_cls) {
                    let (_, pvs, _, _) = compute_pv_and_grids(ci, idxs, false)?;
                    *slot = Some(pvs);
                }
                for sp in &specs {
                    let pvs = pvs_cache[sp.cls_i].as_ref()?;
                    let n1 = pvs.len() as f64;
                    let val = match sp.kind {
                        NpStatKind::Auc => {
                            if tiecorrected {
                                pvs.iter().map(|&pv| 1.0 - pv).sum::<f64>() / n1
                            } else {
                                // Match exact Stata empirical AUC: mean(1 - pv) where F0(y) = #{y0 < y}/n0
                                pvs.iter().map(|&pv| 1.0 - pv).sum::<f64>() / n1
                            }
                        }
                        NpStatKind::Roc(u) => {
                            pvs.iter().filter(|&&pv| pv <= u + 1e-12).count() as f64 / n1
                        }
                        NpStatKind::InvRoc(r) => {
                            let mut s = pvs.clone();
                            s.sort_by(f64::total_cmp);
                            let idx = ((r * n1).ceil() as usize).clamp(1, s.len()) - 1;
                            s[idx]
                        }
                        NpStatKind::PAuc(a) => {
                            pvs.iter().map(|&pv| (a - pv).max(0.0)).sum::<f64>() / n1
                        }
                    };
                    out.push(val);
                }
                Some(out)
            };

            let all_idxs: Vec<usize> = (0..n_obs).collect();
            let obs_vals = compute_np_vec(&all_idxs)
                .ok_or_else(|| rc_err(2000, "insufficient observations for rocreg"))?;

            let mut boot_draws: Vec<Vec<f64>> = Vec::new();
            if !nobootstrap {
                let mut rng = crate::rng::Mt64::new(bseed);
                let mut b_idxs = Vec::with_capacity(n_obs);
                for _ in 0..breps {
                    b_idxs.clear();
                    if use_bootcc {
                        let n0 = ctrl_pool.len();
                        let n1 = case_pool.len();
                        for _ in 0..n0 {
                            let gi = ((ee_uniform(&mut rng) * n0 as f64) as usize).min(n0 - 1);
                            b_idxs.push(ctrl_pool[gi]);
                        }
                        for _ in 0..n1 {
                            let gi = ((ee_uniform(&mut rng) * n1 as f64) as usize).min(n1 - 1);
                            b_idxs.push(case_pool[gi]);
                        }
                    } else {
                        let n_cl = cluster_groups.len();
                        for _ in 0..n_cl {
                            let gi = ((ee_uniform(&mut rng) * n_cl as f64) as usize).min(n_cl - 1);
                            b_idxs.extend_from_slice(&cluster_groups[gi]);
                        }
                    }
                    if let Some(v) = compute_np_vec(&b_idxs) {
                        if v.iter().all(|x| x.is_finite()) {
                            boot_draws.push(v);
                        }
                    }
                }
            }
            let r_cnt = boot_draws.len();
            let mut vcov = vec![vec![0.0; k_stat]; k_stat];
            if r_cnt >= 2 {
                let rf = r_cnt as f64;
                let mut mean = vec![0.0; k_stat];
                for d in &boot_draws {
                    for j in 0..k_stat {
                        mean[j] += d[j] / rf;
                    }
                }
                for d in &boot_draws {
                    for a in 0..k_stat {
                        for b in 0..k_stat {
                            vcov[a][b] += (d[a] - mean[a]) * (d[b] - mean[b]) / (rf - 1.0);
                        }
                    }
                }
            }

            let mut biases = Vec::with_capacity(k_stat);
            let mut ses = Vec::with_capacity(k_stat);
            let mut z0s = Vec::with_capacity(k_stat);
            let mut n_los = Vec::with_capacity(k_stat);
            let mut n_his = Vec::with_capacity(k_stat);
            let mut p_los = Vec::with_capacity(k_stat);
            let mut p_his = Vec::with_capacity(k_stat);
            let mut bc_los = Vec::with_capacity(k_stat);
            let mut bc_his = Vec::with_capacity(k_stat);
            for j in 0..k_stat {
                let col_draws: Vec<f64> = boot_draws.iter().map(|d| d[j]).collect();
                let (bias, se, z0, nl, nh, pl, ph, bcl, bch) =
                    boot_summary(obs_vals[j], &col_draws);
                biases.push(bias);
                ses.push(se);
                z0s.push(z0);
                n_los.push(nl);
                n_his.push(nh);
                p_los.push(pl);
                p_his.push(ph);
                bc_los.push(bcl);
                bc_his.push(bch);
            }

            if !quiet {
                let obs_s = coef_table::fmt_int_commas(n_obs);
                if !nobootstrap {
                    let rep_s = coef_table::fmt_int_commas(r_cnt);
                    println!("{:<48}Number of obs = {obs_s}", "Bootstrap results");
                    if use_bootcc {
                        println!("{:<48}Replications  = {rep_s}", "Number of strata = 2");
                    } else {
                        println!("{:<48}Replications  = {rep_s}", "");
                    }
                    println!();
                    println!("Nonparametric ROC estimation");
                } else {
                    println!("{:<48}Number of obs = {obs_s}", "Nonparametric ROC estimation");
                }
                if !ctrl_cols.is_empty() {
                    println!(
                        "Covariate control      : {}",
                        if ctrl_linear {
                            "linear regression"
                        } else {
                            "stratification"
                        }
                    );
                    println!("Control variables      : {}", ctrl_names.join(" "));
                }
                println!(
                    "Control standardization: {}{}",
                    if pvc_normal { "normal" } else { "empirical" },
                    if tiecorrected { ", corrected for ties" } else { "" }
                );
                println!("ROC method             : empirical");

                let print_np_block = |title: &str, col_hdr: &str, pred: &dyn Fn(&NpStatKind) -> Option<String>| {
                    let indices: Vec<(usize, String)> = specs
                        .iter()
                        .enumerate()
                        .filter_map(|(j, sp)| pred(&sp.kind).map(|lbl| (j, lbl)))
                        .collect();
                    if indices.is_empty() {
                        return;
                    }
                    println!("{title}");
                    println!("   Status    : {ref_name}");
                    if n_cls == 1 {
                        println!("   Classifier: {}", cls_names[0]);
                    } else {
                        println!("   Classifiers: {}", cls_names.join(" "));
                    }
                    if let Some(nc) = n_clusters {
                        if !nobootstrap {
                            println!(
                                "   (Replications based on {} clusters in {})",
                                coef_table::fmt_int_commas(nc),
                                cl_name.as_deref().unwrap_or("")
                            );
                        }
                    }
                    let show_z = !nobootstrap && col_hdr == "AUC";
                    println!("{}", "-".repeat(78));
                    if show_z {
                        println!(
                            "{:>14}   {:>11} {:>10} {:>10} {:>7} {:>7}   [{lvl_txt}% conf. interval]",
                            "", "Observed", "Bias", "Bootstrap", "z", "P>|z|"
                        );
                        println!("{:>14}   {:>11} {:>10} {:>10}", col_hdr, "coeff.", "", "std. err.");
                    } else {
                        println!(
                            "{:>14}   {:>11} {:>12} {:>12}     [{lvl_txt}% conf. interval]",
                            "", "Observed", "", "Bootstrap"
                        );
                        println!(
                            "{:>14}   {:>11} {:>12} {:>12}",
                            col_hdr, "coefficient", "Bias", "std. err."
                        );
                    }
                    println!("{}", "-".repeat(78));
                    for (j, lbl) in indices {
                        let obs = obs_vals[j];
                        if nobootstrap {
                            println!(
                                "{:>14}   {} {:>12} {:>12}  {:>10} {:>10} (N)",
                                lbl,
                                fmt_rocreg_num(obs, 11),
                                ".",
                                ".",
                                ".",
                                "."
                            );
                            println!("{:>56}  {:>10} {:>10} (P)", "", ".", ".");
                            println!("{:>56}  {:>10} {:>10} (BC)", "", ".", ".");
                        } else if show_z {
                            let se = ses[j];
                            let bias = biases[j];
                            let z = if se.is_finite() && se > 0.0 {
                                obs / se
                            } else {
                                f64::NAN
                            };
                            let pv = if z.is_finite() {
                                2.0 * (1.0 - normal_cdf(z.abs()))
                            } else {
                                f64::NAN
                            };
                            println!(
                                "{:>14}   {} {} {} {:>7} {:>7}  {} {} (N)",
                                lbl,
                                fmt_rocreg_num(obs, 11),
                                fmt_rocreg_num(bias, 10),
                                fmt_rocreg_num(se, 10),
                                if z.is_finite() {
                                    format!("{z:.2}")
                                } else {
                                    ".".to_string()
                                },
                                if pv.is_finite() {
                                    format!("{pv:.3}")
                                } else {
                                    ".".to_string()
                                },
                                fmt_rocreg_num(n_los[j], 10),
                                fmt_rocreg_num(n_his[j], 10)
                            );
                            println!(
                                "{:>59}  {} {} (P)",
                                "",
                                fmt_rocreg_num(p_los[j], 10),
                                fmt_rocreg_num(p_his[j], 10)
                            );
                            println!(
                                "{:>59}  {} {} (BC)",
                                "",
                                fmt_rocreg_num(bc_los[j], 10),
                                fmt_rocreg_num(bc_his[j], 10)
                            );
                        } else {
                            let se = ses[j];
                            let bias = biases[j];
                            println!(
                                "{:>14}   {} {} {}  {} {} (N)",
                                lbl,
                                fmt_rocreg_num(obs, 11),
                                fmt_rocreg_num(bias, 12),
                                fmt_rocreg_num(se, 12),
                                fmt_rocreg_num(n_los[j], 10),
                                fmt_rocreg_num(n_his[j], 10)
                            );
                            println!(
                                "{:>56}  {} {} (P)",
                                "",
                                fmt_rocreg_num(p_los[j], 10),
                                fmt_rocreg_num(p_his[j], 10)
                            );
                            println!(
                                "{:>56}  {} {} (BC)",
                                "",
                                fmt_rocreg_num(bc_los[j], 10),
                                fmt_rocreg_num(bc_his[j], 10)
                            );
                        }
                    }
                    println!("{}", "-".repeat(78));
                };

                let wald_eq_pval = |idxs: &[usize]| -> Option<f64> {
                    if idxs.len() < 2 {
                        return None;
                    }
                    let df = idxs.len() - 1;
                    let mut diff = vec![0.0; df];
                    let mut cmat = vec![vec![0.0; df]; df];
                    for i in 0..df {
                        diff[i] = obs_vals[idxs[i]] - obs_vals[idxs[df]];
                        for j in 0..df {
                            let a = idxs[i];
                            let b = idxs[j];
                            let l = idxs[df];
                            cmat[i][j] = vcov[a][b] - vcov[a][l] - vcov[l][b] + vcov[l][l];
                        }
                    }
                    let inv_d = solve_linear_system(&cmat, &diff).ok()?;
                    let chi2: f64 = diff.iter().zip(&inv_d).map(|(a, b)| a * b).sum();
                    if chi2.is_finite() && chi2 >= 0.0 {
                        Some(chi2_sf(chi2, df as f64))
                    } else {
                        None
                    }
                };
                let print_eq_rate_table = |label: &str, plural: &str, singular: &str, prefix: &str, vals: &[f64]| {
                    if vals.is_empty() || n_cls <= 1 || r_cnt < 2 {
                        return;
                    }
                    let mut rows_out = Vec::new();
                    for (k, &u) in vals.iter().enumerate() {
                        let idxs: Vec<usize> = specs
                            .iter()
                            .enumerate()
                            .filter_map(|(j, sp)| {
                                (sp.name == format!("{}:{prefix}_{}", cls_names[sp.cls_i], k + 1))
                                    .then_some(j)
                            })
                            .collect();
                        if let Some(pval) = wald_eq_pval(&idxs) {
                            rows_out.push((fmt_rocreg_arg(u), pval));
                        }
                    }
                    if !rows_out.is_empty() {
                        println!("H0: All classifiers have equal {plural}");
                        println!("Ha: At least one classifier has a different {singular}");
                        println!("Test based on bootstrap (N) assumptions");
                        println!("{label:>14}   {:>10}", "P-value");
                        println!();
                        for (rate_lbl, pval) in rows_out {
                            println!("{rate_lbl:>14}   {:>10.7}", pval);
                        }
                    }
                };

                print_np_block("Area under the ROC curve", "AUC", &|k| match k {
                    NpStatKind::Auc => Some("AUC".to_string()),
                    _ => None,
                });
                // Equality test for multiple classifiers with AUC and bootstrap V
                if want_auc && n_cls > 1 && r_cnt >= 2 {
                    let auc_idxs: Vec<usize> = specs
                        .iter()
                        .enumerate()
                        .filter_map(|(j, sp)| matches!(sp.kind, NpStatKind::Auc).then_some(j))
                        .collect();
                    if let Some(pval) = wald_eq_pval(&auc_idxs) {
                        println!("H0: All classifiers have equal AUC values");
                        println!("Ha: At least one classifier has a different AUC value");
                        println!("P-value:   {:>10.7}", pval);
                    }
                }
                print_np_block("ROC curve", "ROC", &|k| match k {
                    NpStatKind::Roc(u) => Some(fmt_rocreg_arg(*u)),
                    _ => None,
                });
                print_eq_rate_table("ROC", "ROC values", "ROC value", "roc", &roc_vals);
                print_np_block("False-positive rate", "invROC", &|k| match k {
                    NpStatKind::InvRoc(r) => Some(fmt_rocreg_arg(*r)),
                    _ => None,
                });
                print_eq_rate_table("invROC", "invROC values", "invROC value", "invroc", &invroc_vals);
                print_np_block("Partial area under the ROC curve", "pAUC", &|k| match k {
                    NpStatKind::PAuc(a) => Some(fmt_rocreg_arg(*a)),
                    _ => None,
                });
                print_eq_rate_table("pAUC", "pAUC values", "pAUC value", "pauc", &pauc_vals);
            }

            // Create utility variables _fpr_<cls> and _roc_<cls> for nonparametric rocreg
            let mut util_cols: Vec<(String, String, Vec<Cell>)> = Vec::with_capacity(2 * n_cls);
            let nrows_ds = sample_mask.len();
            for (ci, cn) in cls_names.iter().enumerate() {
                if let Some((case_idxs, case_pvs, _, _)) = compute_pv_and_grids(ci, &all_idxs, false)
                {
                    let mut sorted_pvs = case_pvs.clone();
                    sorted_pvs.sort_by(f64::total_cmp);
                    let n1 = case_pvs.len() as f64;
                    let mut fpr_col = vec![Cell::Missing; nrows_ds];
                    let mut roc_col = vec![Cell::Missing; nrows_ds];
                    for (&sample_i, &pv) in case_idxs.iter().zip(&case_pvs) {
                        let r = sample_rows[sample_i];
                        let tpr = sorted_pvs.partition_point(|&v| v <= pv + 1e-12) as f64 / n1;
                        fpr_col[r] = Cell::Number(pv);
                        roc_col[r] = Cell::Number(tpr);
                    }
                    let mut fpr_name = format!("_fpr_{cn}");
                    fpr_name.truncate(32);
                    let mut roc_name = format!("_roc_{cn}");
                    roc_name.truncate(32);
                    util_cols.push((
                        fpr_name,
                        format!("False-positive rate for {cn}"),
                        fpr_col,
                    ));
                    util_cols.push((roc_name, format!("ROC curve for {cn}"), roc_col));
                }
            }
            if !util_cols.is_empty() {
                if let Some(ds_mut) = self.dataset.as_mut() {
                    for (vname, vlabel, col_data) in util_cols {
                        if let Some(existing) =
                            ds_mut.variables.iter().position(|v| v.name == vname)
                        {
                            ds_mut.variables[existing].label = vlabel;
                            for (r, val) in col_data.into_iter().enumerate() {
                                ds_mut.rows[r][existing] = val;
                            }
                        } else {
                            ds_mut.variables.push(VariableMeta {
                                name: vname,
                                storage_type: VariableType::Double,
                                format: "%9.0g".to_string(),
                                value_label: String::new(),
                                label: vlabel,
                            });
                            for (r, val) in col_data.into_iter().enumerate() {
                                ds_mut.rows[r].push(val);
                            }
                        }
                    }
                }
            }

            let names: Vec<String> = specs.iter().map(|s| s.name.clone()).collect();
            let mut eres = HashMap::new();
            eres.insert("cmd".to_string(), Cell::String("rocreg".to_string()));
            eres.insert("cmdline".to_string(), Cell::String(format!("rocreg {rest}")));
            eres.insert("refvar".to_string(), Cell::String(ref_name.clone()));
            eres.insert("classvar".to_string(), Cell::String(cls_names[0].clone()));
            eres.insert("classvars".to_string(), Cell::String(cls_names.join(" ")));
            eres.insert("ctrlcov".to_string(), Cell::String(ctrl_names.join(" ")));
            eres.insert("ctrlmodel".to_string(), Cell::String(ctrlmodel_opt));
            eres.insert(
                "pvc".to_string(),
                Cell::String(if pvc_normal { "normal" } else { "empirical" }.to_string()),
            );
            eres.insert("title".to_string(), Cell::String("Nonparametric ROC estimation".to_string()));
            if tiecorrected {
                eres.insert("tiecorrected".to_string(), Cell::String("tiecorrected".to_string()));
            }
            if nobootstrap {
                eres.insert("nobootstrap".to_string(), Cell::String("nobootstrap".to_string()));
            }
            if bootcc {
                eres.insert("bootcc".to_string(), Cell::String("bootcc".to_string()));
            }
            if nobstrata {
                eres.insert("nobstrata".to_string(), Cell::String("nobstrata".to_string()));
            }
            if let Some(ref cn) = cl_name {
                eres.insert("clustvar".to_string(), Cell::String(cn.clone()));
            }
            if let Some(nc) = n_clusters {
                eres.insert("N_clust".to_string(), Cell::Number(nc as f64));
            }
            if use_bootcc {
                eres.insert("N_strata".to_string(), Cell::Number(2.0));
            }
            eres.insert("N".to_string(), Cell::Number(n_obs as f64));
            eres.insert("level".to_string(), Cell::Number(level));
            eres.insert("N_reps".to_string(), Cell::Number(r_cnt as f64));
            eres.insert("breps".to_string(), Cell::Number(r_cnt as f64));
            eres.insert("bseed".to_string(), Cell::Number(bseed as f64));
            if want_auc {
                eres.insert("auc".to_string(), Cell::Number(obs_vals[0]));
            }
            if !roc_vals.is_empty() {
                eres.insert(
                    "roc".to_string(),
                    Cell::String(roc_vals.iter().map(|v| format!("{v}")).collect::<Vec<_>>().join(" ")),
                );
            }
            if !invroc_vals.is_empty() {
                eres.insert(
                    "invroc".to_string(),
                    Cell::String(invroc_vals.iter().map(|v| format!("{v}")).collect::<Vec<_>>().join(" ")),
                );
            }
            if !pauc_vals.is_empty() {
                eres.insert(
                    "pauc".to_string(),
                    Cell::String(pauc_vals.iter().map(|v| format!("{v}")).collect::<Vec<_>>().join(" ")),
                );
            }
            eres.insert("bias".to_string(), Cell::Number(biases[0]));
            eres.insert("probit".to_string(), Cell::Number(0.0));
            eres.insert("vce".to_string(), Cell::String("bootstrap".to_string()));

            let ci_n = make_ci_mat(&names, &n_los, &n_his);
            let ci_p = make_ci_mat(&names, &p_los, &p_his);
            let ci_bc = make_ci_mat(&names, &bc_los, &bc_his);
            let se_mat = ee_make_b_matrix(&names, &ses);
            let bias_mat = ee_make_b_matrix(&names, &biases);
            let z0_mat = ee_make_b_matrix(&names, &z0s);
            let reps_mat = ee_make_b_matrix(&names, &vec![r_cnt as f64; k_stat]);
            let mut extra_mats = vec![
                ("ci_normal".to_string(), ci_n.clone()),
                ("ci_percentile".to_string(), ci_p.clone()),
                ("ci_bc".to_string(), ci_bc.clone()),
                ("se".to_string(), se_mat),
                ("bias".to_string(), bias_mat),
                ("z0".to_string(), z0_mat),
                ("reps".to_string(), reps_mat),
            ];
            if !boot_draws.is_empty() {
                let mut bdata = Vec::with_capacity(r_cnt * k_stat);
                for d in &boot_draws {
                    bdata.extend_from_slice(d);
                }
                let (mut ceqs, mut cnames) = (Vec::with_capacity(k_stat), Vec::with_capacity(k_stat));
                for nm in &names {
                    let (eq, cn) = ee_split_eq_name(nm);
                    ceqs.push(eq);
                    cnames.push(cn);
                }
                extra_mats.push((
                    "b_bs".to_string(),
                    StataMatrix {
                        rows: r_cnt,
                        cols: k_stat,
                        data: bdata,
                        row_names: (1..=r_cnt).map(|i| format!("r{i}")).collect(),
                        row_eqs: vec!["_".to_string(); r_cnt],
                        col_names: cnames,
                        col_eqs: ceqs,
                    },
                ));
            }
            ee_commit_eclass_only(self, &names, &obs_vals, &vcov, sample_mask, None, eres, extra_mats);
            if nobootstrap {
                self.e_results
                    .insert("properties".to_string(), Cell::String("b".to_string()));
            }
            // Populate r(b), r(V), r(ci_*) for nonparametric postestimation parity
            let b_mat = ee_make_b_matrix(&names, &obs_vals);
            let v_mat = ee_make_v_matrix(&names, &vcov);
            self.r_matrices.insert("b".to_string(), b_mat);
            self.r_matrices.insert("V".to_string(), v_mat);
            self.r_matrices.insert("ci_normal".to_string(), ci_n);
            self.r_matrices.insert("ci_percentile".to_string(), ci_p);
            self.r_matrices.insert("ci_bc".to_string(), ci_bc);
            return Ok(());
        }

        // --- Parametric Maximum Likelihood ROC (`probit ml`) ---
        if ml_mode {
            let kz = ctrl_cols.len() + 1; // [ctrlcov..., _cons]
            let kx = roc_cols.len() + 1;  // [roccov..., _cons]
            let k_rc = roc_cols.len();
            let q_cls = kz + kx + 2;      // [beta0..., beta1..., sigma0, sigma1]
            let is_marginal = k_rc == 0;
            let p_roc_cls = kx + 1 + if is_marginal { 1 } else { 0 }; // [roccov..., i_cons, s_cons, (auc)]

            struct MlClsFit {
                b0: Vec<f64>,
                b1: Vec<f64>,
                s0: f64,
                s1: f64,
                bread: Vec<Vec<f64>>,
                scores: Vec<Vec<f64>>,
                ll: f64,
            }
            let mut fits: Vec<MlClsFit> = Vec::with_capacity(n_cls);
            for y_col in y_mats.iter().take(n_cls) {
                let kw = kz + kx;
                let mut s0 = 1.0_f64;
                let mut s1 = 1.0_f64;
                let mut beta = vec![0.0; kw];
                let mut converged = false;
                for _ in 0..60 {
                    let w0 = 1.0 / (s0 * s0);
                    let w1 = 1.0 / (s1 * s1);
                    let mut xtx = vec![vec![0.0; kw]; kw];
                    let mut xty = vec![0.0; kw];
                    for i in 0..n_obs {
                        let is_c = d_vec[i];
                        let wi = if is_c { w1 } else { w0 };
                        let yi = y_col[i];
                        // W_i = [z_i, D_i * x_i]
                        for a in 0..kz {
                            let wa = if a < ctrl_cols.len() { ctrl_mat[i][a] } else { 1.0 };
                            xty[a] += wi * wa * yi;
                            for b in 0..kz {
                                let wb = if b < ctrl_cols.len() { ctrl_mat[i][b] } else { 1.0 };
                                xtx[a][b] += wi * wa * wb;
                            }
                            if is_c {
                                for b in 0..kx {
                                    let wb = if b < k_rc { roc_mat[i][b] } else { 1.0 };
                                    xtx[a][kz + b] += wi * wa * wb;
                                    xtx[kz + b][a] += wi * wa * wb;
                                }
                            }
                        }
                        if is_c {
                            for a in 0..kx {
                                let wa = if a < k_rc { roc_mat[i][a] } else { 1.0 };
                                xty[kz + a] += wi * wa * yi;
                                for b in 0..kx {
                                    let wb = if b < k_rc { roc_mat[i][b] } else { 1.0 };
                                    xtx[kz + a][kz + b] += wi * wa * wb;
                                }
                            }
                        }
                    }
                    beta = solve_linear_system(&xtx, &xty)
                        .map_err(|_| "rocreg probit ml failed to converge (singular design)".to_string())?;
                    let mut rss0 = 0.0;
                    let mut rss1 = 0.0;
                    for i in 0..n_obs {
                        let mut pred = beta[kz - 1];
                        for a in 0..ctrl_cols.len() {
                            pred += beta[a] * ctrl_mat[i][a];
                        }
                        if d_vec[i] {
                            pred += beta[kz + kx - 1];
                            for a in 0..k_rc {
                                pred += beta[kz + a] * roc_mat[i][a];
                            }
                            let e = y_col[i] - pred;
                            rss1 += e * e;
                        } else {
                            let e = y_col[i] - pred;
                            rss0 += e * e;
                        }
                    }
                    let s0n = (rss0 / n_ctrls_total as f64).sqrt().max(1e-10);
                    let s1n = (rss1 / n_cases_total as f64).sqrt().max(1e-10);
                    if (s0n - s0).abs().max((s1n - s1).abs()) < 1e-13 * s0n.max(s1n).max(1.0) {
                        s0 = s0n;
                        s1 = s1n;
                        converged = true;
                        break;
                    }
                    s0 = s0n;
                    s1 = s1n;
                }
                if !converged && (!s0.is_finite() || !s1.is_finite()) {
                    return Err("rocreg probit ml failed to converge".to_string());
                }
                // Build expected negative Hessian (exact Fisher information; matches OIM at MLE)
                let w0 = 1.0 / (s0 * s0);
                let w1 = 1.0 / (s1 * s1);
                let mut h = vec![vec![0.0; q_cls]; q_cls];
                let mut scores = vec![vec![0.0; q_cls]; n_obs];
                let mut ll = -0.5 * (n_obs as f64) * (2.0 * std::f64::consts::PI).ln();
                ll -= (n_ctrls_total as f64) * s0.ln() + (n_cases_total as f64) * s1.ln();
                for i in 0..n_obs {
                    let is_c = d_vec[i];
                    let wi = if is_c { w1 } else { w0 };
                    let mut pred = beta[kz - 1];
                    for a in 0..ctrl_cols.len() {
                        pred += beta[a] * ctrl_mat[i][a];
                    }
                    if is_c {
                        pred += beta[kz + kx - 1];
                        for a in 0..k_rc {
                            pred += beta[kz + a] * roc_mat[i][a];
                        }
                    }
                    let e = y_col[i] - pred;
                    ll -= 0.5 * e * e * wi;
                    let rw = e * wi;
                    for a in 0..kz {
                        let wa = if a < ctrl_cols.len() { ctrl_mat[i][a] } else { 1.0 };
                        scores[i][a] = wa * rw;
                        for b in 0..kz {
                            let wb = if b < ctrl_cols.len() { ctrl_mat[i][b] } else { 1.0 };
                            h[a][b] += wi * wa * wb;
                        }
                        if is_c {
                            for b in 0..kx {
                                let wb = if b < k_rc { roc_mat[i][b] } else { 1.0 };
                                h[a][kz + b] += wi * wa * wb;
                                h[kz + b][a] += wi * wa * wb;
                            }
                        }
                    }
                    if is_c {
                        for a in 0..kx {
                            let wa = if a < k_rc { roc_mat[i][a] } else { 1.0 };
                            scores[i][kz + a] = wa * rw;
                            for b in 0..kx {
                                let wb = if b < k_rc { roc_mat[i][b] } else { 1.0 };
                                h[kz + a][kz + b] += wi * wa * wb;
                            }
                        }
                        scores[i][kw + 1] = -1.0 / s1 + e * e / (s1 * s1 * s1);
                    } else {
                        scores[i][kw] = -1.0 / s0 + e * e / (s0 * s0 * s0);
                    }
                }
                h[kw][kw] = 2.0 * (n_ctrls_total as f64) / (s0 * s0);
                h[kw + 1][kw + 1] = 2.0 * (n_cases_total as f64) / (s1 * s1);
                let bread = ee_safe_invert_pos(&h);
                fits.push(MlClsFit {
                    b0: beta[..kz].to_vec(),
                    b1: beta[kz..].to_vec(),
                    s0,
                    s1,
                    bread,
                    scores,
                    ll,
                });
            }

            // Stack bread and scores across all classifiers for joint suest / cluster sandwich
            let q_tot = n_cls * q_cls;
            let mut full_bread = vec![vec![0.0; q_tot]; q_tot];
            for (ci, fit) in fits.iter().enumerate().take(n_cls) {
                let off = ci * q_cls;
                for a in 0..q_cls {
                    for b in 0..q_cls {
                        full_bread[off + a][off + b] = fit.bread[a][b];
                    }
                }
            }
            let use_sandwich = n_cls > 1 || cl_col.is_some();
            let v_psi = if use_sandwich {
                let mut stacked = vec![vec![0.0; q_tot]; n_obs];
                for (i, row) in stacked.iter_mut().enumerate().take(n_obs) {
                    for (ci, fit) in fits.iter().enumerate().take(n_cls) {
                        let off = ci * q_cls;
                        row[off..off + q_cls].copy_from_slice(&fit.scores[i]);
                    }
                }
                let cl_ref = if cl_col.is_some() {
                    Some(cl_keys.as_slice())
                } else {
                    None
                };
                let (vc, _) = ee_sandwich_from_scores(&full_bread, &stacked, cl_ref, true);
                vc
            } else {
                full_bread
            };

            // Delta-method transform from [beta0, beta1, sigma0, sigma1] to ROC params
            // Order per classifier: [roccov..., i_cons, s_cons, (auc if marginal)]
            let p_tot = n_cls * p_roc_cls;
            let mut jac = vec![vec![0.0; q_tot]; p_tot];
            let mut coefs = Vec::with_capacity(p_tot);
            let mut names = Vec::with_capacity(p_tot);
            for (ci, fit) in fits.iter().enumerate() {
                let qoff = ci * q_cls;
                let poff = ci * p_roc_cls;
                let kw = kz + kx;
                let s0 = fit.s0;
                let s1 = fit.s1;
                let cn = &cls_names[ci];
                let eq_pfx = if n_cls > 1 {
                    format!("{cn}:")
                } else {
                    String::new()
                };
                // roccov coeffs (0..k_rc) and i_cons (k_rc)
                for j in 0..kx {
                    let est = fit.b1[j] / s1;
                    coefs.push(est);
                    jac[poff + j][qoff + kz + j] = 1.0 / s1;
                    jac[poff + j][qoff + kw + 1] = -fit.b1[j] / (s1 * s1);
                    if j < k_rc {
                        names.push(format!("{eq_pfx}{}", roc_names[j]));
                    } else {
                        names.push(format!("{eq_pfx}i_cons"));
                    }
                }
                // s_cons = sigma0 / sigma1
                let sc = s0 / s1;
                coefs.push(sc);
                jac[poff + kx][qoff + kw] = 1.0 / s1;
                jac[poff + kx][qoff + kw + 1] = -s0 / (s1 * s1);
                names.push(format!("{eq_pfx}s_cons"));
                // auc = Phi(i_cons / sqrt(1 + s_cons^2)) for marginal models
                if is_marginal {
                    let ic = fit.b1[0] / s1;
                    let denom = (1.0 + sc * sc).sqrt();
                    let arg = ic / denom;
                    let phi = ee_normal_pdf(arg);
                    let da_dic = phi / denom;
                    let da_dsc = phi * (-ic * sc / (denom * denom * denom));
                    coefs.push(normal_cdf(arg));
                    jac[poff + kx + 1][qoff + kz] = da_dic / s1;
                    jac[poff + kx + 1][qoff + kw] = da_dsc / s1;
                    jac[poff + kx + 1][qoff + kw + 1] =
                        -da_dic * fit.b1[0] / (s1 * s1) - da_dsc * s0 / (s1 * s1);
                    names.push(format!("{eq_pfx}auc"));
                }
            }
            // V_roc = J * V_psi * J'
            let mut jv = vec![vec![0.0; q_tot]; p_tot];
            for i in 0..p_tot {
                for k in 0..q_tot {
                    let jik = jac[i][k];
                    if jik == 0.0 {
                        continue;
                    }
                    for l in 0..q_tot {
                        jv[i][l] += jik * v_psi[k][l];
                    }
                }
            }
            let mut vcov = vec![vec![0.0; p_tot]; p_tot];
            for i in 0..p_tot {
                for j in 0..p_tot {
                    let mut sum = 0.0;
                    for l in 0..q_tot {
                        sum += jv[i][l] * jac[j][l];
                    }
                    vcov[i][j] = sum;
                }
            }
            let ses = ee_diag_sqrt(&vcov);

            if !quiet {
                let obs_s = coef_table::fmt_int_commas(n_obs);
                if is_marginal && n_cls == 1 {
                    println!(
                        "{:<48}Number of obs = {obs_s}",
                        format!("Binormal model of {ref_name} on {}", cls_names[0])
                    );
                    println!("{:<48}GOF chi2(0)   =   .", "");
                    println!("{:<48}Prob > chi2   =   .", format!("Log likelihood = {:.5}", fits[0].ll));
                } else {
                    println!(
                        "{:<48}Number of obs = {obs_s}",
                        "Parametric ROC estimation"
                    );
                }
                if !ctrl_cols.is_empty() {
                    println!("Covariate control      : linear regression");
                    println!("Control variables      : {}", ctrl_names.join(" "));
                }
                println!("Control standardization: normal");
                println!("ROC method             : parametric                  Link: probit");
                println!("  Status     : {ref_name}");
                println!("  Classifiers: {}", cls_names.join(" "));
                for (ci, fit) in fits.iter().enumerate() {
                    let qoff = ci * q_cls;
                    let kw = kz + kx;
                    println!("  Classifier : {}", cls_names[ci]);
                    println!("  Covariate control adjustment model:");
                    if let Some(nc) = n_clusters {
                        println!(
                            "                                   (Std. err. adjusted for {} clusters in {})",
                            coef_table::fmt_int_commas(nc),
                            cl_name.as_deref().unwrap_or("")
                        );
                    }
                    println!("{}", "-".repeat(78));
                    if use_sandwich {
                        println!("{:>38}", "Robust");
                    }
                    println!(
                        "{:>14}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                        "",
                        "Coefficient",
                        if use_sandwich { "std. err." } else { "Std. err." },
                        "z",
                        "P>|z|"
                    );
                    println!("{}", "-".repeat(78));
                    let print_row = |lbl: &str, est: f64, var: f64| {
                        let se = var.max(0.0).sqrt();
                        let z = if se > 0.0 { est / se } else { 0.0 };
                        let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                        println!(
                            "{:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                            lbl,
                            ee_fmt_num_col(est, 11),
                            ee_fmt_num_col(se, 10),
                            z,
                            pv,
                            ee_fmt_num_col(est - zcrit * se, 10),
                            ee_fmt_num_col(est + zcrit * se, 10)
                        );
                    };
                    println!("casecov");
                    for j in 0..k_rc {
                        print_row(&roc_names[j], fit.b1[j], v_psi[qoff + kz + j][qoff + kz + j]);
                    }
                    print_row("_cons", fit.b1[k_rc], v_psi[qoff + kz + k_rc][qoff + kz + k_rc]);
                    println!("casesd");
                    print_row("_cons", fit.s1, v_psi[qoff + kw + 1][qoff + kw + 1]);
                    println!("ctrlcov");
                    for j in 0..ctrl_cols.len() {
                        print_row(&ctrl_names[j], fit.b0[j], v_psi[qoff + j][qoff + j]);
                    }
                    print_row("_cons", fit.b0[ctrl_cols.len()], v_psi[qoff + ctrl_cols.len()][qoff + ctrl_cols.len()]);
                    println!("ctrlsd");
                    print_row("_cons", fit.s0, v_psi[qoff + kw][qoff + kw]);
                    println!("{}", "-".repeat(78));
                }

                println!("  Status    : {ref_name}");
                println!("  ROC Model :");
                if let Some(nc) = n_clusters {
                    println!(
                        "                                   (Std. err. adjusted for {} clusters in {})",
                        coef_table::fmt_int_commas(nc),
                        cl_name.as_deref().unwrap_or("")
                    );
                }
                println!("{}", "-".repeat(78));
                if use_sandwich {
                    println!("{:>38}", "Robust");
                }
                println!(
                    "{:>14}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                    "",
                    "Coefficient",
                    if use_sandwich { "std. err." } else { "Std. err." },
                    "z",
                    "P>|z|"
                );
                println!("{}", "-".repeat(78));
                for (ci, cls_name) in cls_names.iter().enumerate().take(n_cls) {
                    let poff = ci * p_roc_cls;
                    println!("{}", cls_name);
                    for (j, roc_name) in roc_names.iter().enumerate().take(p_roc_cls) {
                        let idx = poff + j;
                        let bare = if j < k_rc {
                            roc_name.as_str()
                        } else if j == k_rc {
                            "i_cons"
                        } else if j == k_rc + 1 {
                            "s_cons"
                        } else {
                            "auc"
                        };
                        let z = if ses[idx] > 0.0 {
                            coefs[idx] / ses[idx]
                        } else {
                            0.0
                        };
                        let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                        println!(
                            "{:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                            bare,
                            ee_fmt_num_col(coefs[idx], 11),
                            ee_fmt_num_col(ses[idx], 10),
                            z,
                            pv,
                            ee_fmt_num_col(coefs[idx] - zcrit * ses[idx], 10),
                            ee_fmt_num_col(coefs[idx] + zcrit * ses[idx], 10)
                        );
                    }
                }
                println!("{}", "-".repeat(78));
                if is_marginal && n_cls > 1 {
                    let df = n_cls - 1;
                    let auc_idxs: Vec<usize> = (0..n_cls).map(|ci| ci * p_roc_cls + kx + 1).collect();
                    let mut diff = vec![0.0; df];
                    let mut cmat = vec![vec![0.0; df]; df];
                    for i in 0..df {
                        diff[i] = coefs[auc_idxs[i]] - coefs[auc_idxs[df]];
                        for j in 0..df {
                            let a = auc_idxs[i];
                            let b = auc_idxs[j];
                            let l = auc_idxs[df];
                            cmat[i][j] = vcov[a][b] - vcov[a][l] - vcov[l][b] + vcov[l][l];
                        }
                    }
                    if let Ok(inv_d) = solve_linear_system(&cmat, &diff) {
                        let chi2: f64 = diff.iter().zip(&inv_d).map(|(a, b)| a * b).sum();
                        if chi2.is_finite() && chi2 >= 0.0 {
                            let pval = chi2_sf(chi2, df as f64);
                            println!("H0: All classifiers have equal AUC values");
                            println!("Ha: At least one classifier has a different AUC value");
                            println!("P-value:   {:>10.7}", pval);
                        }
                    }
                }
            }

            let mut eres = HashMap::new();
            eres.insert("cmd".to_string(), Cell::String("rocreg".to_string()));
            eres.insert("cmdline".to_string(), Cell::String(format!("rocreg {rest}")));
            eres.insert("refvar".to_string(), Cell::String(ref_name));
            eres.insert("classvar".to_string(), Cell::String(cls_names[0].clone()));
            eres.insert("classvars".to_string(), Cell::String(cls_names.join(" ")));
            eres.insert("roccov".to_string(), Cell::String(roc_names.join(" ")));
            eres.insert("ctrlcov".to_string(), Cell::String(ctrl_names.join(" ")));
            eres.insert("ctrlmodel".to_string(), Cell::String("linear".to_string()));
            eres.insert("pvc".to_string(), Cell::String("normal".to_string()));
            eres.insert("probit".to_string(), Cell::String("probit".to_string()));
            eres.insert("ml".to_string(), Cell::String("ml".to_string()));
            eres.insert("title".to_string(), Cell::String("Parametric ROC estimation".to_string()));
            eres.insert("N".to_string(), Cell::Number(n_obs as f64));
            eres.insert("level".to_string(), Cell::Number(level));
            if n_cls == 1 {
                eres.insert("ll".to_string(), Cell::Number(fits[0].ll));
            }
            if let Some(ref cn) = cl_name {
                eres.insert("clustvar".to_string(), Cell::String(cn.clone()));
            }
            if let Some(nc) = n_clusters {
                eres.insert("N_clust".to_string(), Cell::Number(nc as f64));
            }
            let vce_str = if cl_col.is_some() {
                "cluster"
            } else if n_cls > 1 {
                "robust"
            } else {
                "oim"
            };
            eres.insert("vce".to_string(), Cell::String(vce_str.to_string()));
            if use_sandwich {
                eres.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            // Leave self.last_regression = None so `testnl` reads `e(b)` and `e(V)` directly!
            ee_commit_eclass_only(self, &names, &coefs, &vcov, sample_mask, None, eres, Vec::new());
            return Ok(());
        }

        // --- Parametric probit ROC-GLM (estimating equations) ---
        // Parameters per classifier: [beta_roccov..., i_cons, s_cons]
        let k_rc = roc_cols.len();
        let p_cls = k_rc + 2;
        let is_marginal = k_rc == 0;
        let p_tot = n_cls * p_cls;

        // Exact Mills ratio helper for probit log-likelihood, score, and Fisher weight
        let probit_mills = |eta: f64, u_is_one: bool| -> (f64, f64, f64) {
            let z = if u_is_one { eta } else { -eta };
            if z > -8.0 {
                let lp = ln_normal_cdf(z);
                let prob = lp.exp().max(1e-300);
                let lam = ee_normal_pdf(z) / prob;
                let signed_lam = if u_is_one { lam } else { -lam };
                let wt = (lam * (lam + z)).clamp(1e-12, 1.0);
                (lp, signed_lam, wt)
            } else {
                let t = -z;
                let inv_t = 1.0 / t;
                let inv_t2 = inv_t * inv_t;
                let lam = t + inv_t * (1.0 - inv_t2 * (2.0 - inv_t2 * 10.0));
                let lp = -0.5 * t * t - 0.5 * (2.0 * std::f64::consts::PI).ln() - lam.ln();
                let signed_lam = if u_is_one { lam } else { -lam };
                let wt = if t > 20.0 {
                    (1.0 - inv_t2).clamp(1e-12, 1.0)
                } else {
                    (lam * (lam + z)).clamp(1e-12, 1.0)
                };
                (lp, signed_lam, wt)
            }
        };

        let fit_roc_glm_cls = |ci: usize, idxs: &[usize], warm: Option<&[f64]>| -> Option<Vec<f64>> {
            let (case_idxs, case_pvs, gidx, grids) = compute_pv_and_grids(ci, idxs, ctrlfprall)?;
            let z_grids: Vec<Vec<f64>> = grids
                .iter()
                .map(|g| g.iter().map(|&t| normal_inv_cdf(t)).collect())
                .collect();
            let mut th = match warm {
                Some(w) => w.to_vec(),
                None => {
                    let mut v = vec![0.0; p_cls];
                    v[k_rc + 1] = 1.0; // slope = 1
                    v
                }
            };
            let n_cases = case_idxs.len();
            let mut g = vec![0.0; p_cls];
            let mut h = vec![vec![0.0; p_cls]; p_cls];
            let mut x_row = vec![0.0; p_cls];

            let eval_ll = |theta: &[f64]| -> f64 {
                let mut ll = 0.0;
                for ci_k in 0..n_cases {
                    let obs_i = case_idxs[ci_k];
                    let pv_i = case_pvs[ci_k];
                    let gi = gidx[ci_k];
                    let grid = &grids[gi];
                    let zg = &z_grids[gi];
                    let mut base_eta = theta[k_rc];
                    for j in 0..k_rc {
                        base_eta += roc_mat[obs_i][j] * theta[j];
                    }
                    let slope = theta[k_rc + 1];
                    for m in 0..grid.len() {
                        let eta = base_eta + slope * zg[m];
                        let u_one = pv_i <= grid[m];
                        let z = if u_one { eta } else { -eta };
                        if z > -8.0 {
                            ll += ln_normal_cdf(z);
                        } else {
                            let t = -z;
                            let inv_t = 1.0 / t;
                            let inv_t2 = inv_t * inv_t;
                            let lam = t + inv_t * (1.0 - inv_t2 * (2.0 - inv_t2 * 10.0));
                            ll += -0.5 * t * t - 0.5 * (2.0 * std::f64::consts::PI).ln() - lam.ln();
                        }
                    }
                }
                ll
            };

            let mut cur_ll = eval_ll(&th);
            for _ in 0..40 {
                g.fill(0.0);
                for row in &mut h {
                    row.fill(0.0);
                }
                for ci_k in 0..n_cases {
                    let obs_i = case_idxs[ci_k];
                    let pv_i = case_pvs[ci_k];
                    let gi = gidx[ci_k];
                    let grid = &grids[gi];
                    let zg = &z_grids[gi];
                    let mut base_eta = th[k_rc];
                    for j in 0..k_rc {
                        let xv = roc_mat[obs_i][j];
                        x_row[j] = xv;
                        base_eta += xv * th[j];
                    }
                    x_row[k_rc] = 1.0;
                    let slope = th[k_rc + 1];
                    for m in 0..grid.len() {
                        let zv = zg[m];
                        x_row[k_rc + 1] = zv;
                        let eta = base_eta + slope * zv;
                        let (_, lam, wt) = probit_mills(eta, pv_i <= grid[m]);
                        for a in 0..p_cls {
                            let xa = x_row[a];
                            g[a] += lam * xa;
                            for b in 0..p_cls {
                                h[a][b] += wt * xa * x_row[b];
                            }
                        }
                    }
                }
                // Solve H * step = g with ridge fallback if ill-conditioned
                let step = match solve_linear_system(&h, &g) {
                    Ok(s) => s,
                    Err(_) => {
                        let mut hr = h.clone();
                        for (a, row) in hr.iter_mut().enumerate() {
                            row[a] += 1e-6 * row[a].abs().max(1.0);
                        }
                        solve_linear_system(&hr, &g).ok()?
                    }
                };
                if step.iter().any(|s| !s.is_finite()) {
                    return None;
                }
                let mut max_s = 0.0_f64;
                for &s in &step {
                    max_s = max_s.max(s.abs());
                }
                // Backtracking step-halving to guarantee monotone log-likelihood ascent
                let mut alpha = 1.0;
                let mut accepted = false;
                let mut cand = vec![0.0; p_cls];
                for _ in 0..20 {
                    for j in 0..p_cls {
                        cand[j] = th[j] + alpha * step[j];
                    }
                    let c_ll = eval_ll(&cand);
                    if c_ll.is_finite() && c_ll >= cur_ll - 1e-10 {
                        th.copy_from_slice(&cand);
                        cur_ll = c_ll;
                        accepted = true;
                        break;
                    }
                    alpha *= 0.5;
                }
                if !accepted || max_s * alpha < 1e-7 {
                    break;
                }
            }
            if th.iter().all(|v| v.is_finite()) {
                Some(th)
            } else {
                None
            }
        };

        let all_idxs: Vec<usize> = (0..n_obs).collect();
        let mut coefs = Vec::with_capacity(p_tot);
        for ci in 0..n_cls {
            let c_th = fit_roc_glm_cls(ci, &all_idxs, None)
                .ok_or_else(|| "rocreg probit estimation failed to converge".to_string())?;
            coefs.extend_from_slice(&c_th);
        }

        // Bootstrap replicates (with optional bsave)
        let mut boot_draws: Vec<Vec<f64>> = Vec::new();
        if !nobootstrap {
            let mut rng = crate::rng::Mt64::new(bseed);
            let mut b_idxs = Vec::with_capacity(n_obs);
            for _ in 0..breps {
                b_idxs.clear();
                if use_bootcc {
                    let n0 = ctrl_pool.len();
                    let n1 = case_pool.len();
                    for _ in 0..n0 {
                        let gi = ((ee_uniform(&mut rng) * n0 as f64) as usize).min(n0 - 1);
                        b_idxs.push(ctrl_pool[gi]);
                    }
                    for _ in 0..n1 {
                        let gi = ((ee_uniform(&mut rng) * n1 as f64) as usize).min(n1 - 1);
                        b_idxs.push(case_pool[gi]);
                    }
                } else {
                    let n_cl = cluster_groups.len();
                    for _ in 0..n_cl {
                        let gi = ((ee_uniform(&mut rng) * n_cl as f64) as usize).min(n_cl - 1);
                        b_idxs.extend_from_slice(&cluster_groups[gi]);
                    }
                }
                let mut draw = Vec::with_capacity(p_tot);
                let mut ok = true;
                for ci in 0..n_cls {
                    let off = ci * p_cls;
                    if let Some(bt) = fit_roc_glm_cls(ci, &b_idxs, Some(&coefs[off..off + p_cls])) {
                        draw.extend_from_slice(&bt);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    boot_draws.push(draw);
                }
            }
        }
        let r_cnt = boot_draws.len();
        let mut vcov = vec![vec![0.0; p_tot]; p_tot];
        if r_cnt >= 2 {
            let rf = r_cnt as f64;
            let mut mean = vec![0.0; p_tot];
            for d in &boot_draws {
                for j in 0..p_tot {
                    mean[j] += d[j] / rf;
                }
            }
            for d in &boot_draws {
                for a in 0..p_tot {
                    for b in 0..p_tot {
                        vcov[a][b] += (d[a] - mean[a]) * (d[b] - mean[b]) / (rf - 1.0);
                    }
                }
            }
        }

        let mut names = Vec::with_capacity(p_tot);
        for cn in &cls_names {
            let eq_pfx = if n_cls > 1 {
                format!("{cn}:")
            } else {
                String::new()
            };
            for rn in &roc_names {
                names.push(format!("{eq_pfx}{rn}"));
            }
            names.push(format!("{eq_pfx}i_cons"));
            names.push(format!("{eq_pfx}s_cons"));
        }

        // Save bootstrap replicates dataset if bsave() specified
        let mut bfile_saved = String::new();
        if let Some(bs) = bsave_opt {
            let (bf_main, _) = split_comma(&bs);
            let mut fname = strip_quotes(bf_main.trim()).to_string();
            if !fname.to_ascii_lowercase().ends_with(".dta") {
                fname.push_str(".dta");
            }
            let out_path = if Path::new(&fname).is_absolute() {
                PathBuf::from(&fname)
            } else {
                self.cwd.join(&fname)
            };
            let mut vars = Vec::with_capacity(p_tot);
            for cn in cls_names.iter().take(n_cls) {
                for roc_name in roc_names.iter().take(k_rc) {
                    vars.push(VariableMeta {
                        name: format!("{cn}_b_{roc_name}"),
                        storage_type: VariableType::Double,
                        format: "%9.0g".to_string(),
                        value_label: String::new(),
                        label: format!("{cn}:{roc_name}"),
                    });
                }
                vars.push(VariableMeta {
                    name: format!("{cn}_b_i_cons"),
                    storage_type: VariableType::Double,
                    format: "%9.0g".to_string(),
                    value_label: String::new(),
                    label: format!("{cn}:i_cons"),
                });
                vars.push(VariableMeta {
                    name: format!("{cn}_b_s_cons"),
                    storage_type: VariableType::Double,
                    format: "%9.0g".to_string(),
                    value_label: String::new(),
                    label: format!("{cn}:s_cons"),
                });
            }
            let rows: Vec<Vec<Cell>> = boot_draws
                .iter()
                .map(|d| d.iter().map(|&v| Cell::Number(v)).collect())
                .collect();
            let bds = Dataset {
                release: Release::V118,
                byte_order: ByteOrder::LittleEndian,
                dataset_label: "bootstrap: rocregstat".to_string(),
                timestamp: None,
                variables: vars,
                rows,
                value_labels: Vec::new(),
                characteristics: Vec::new(),
                sort_order: Vec::new(),
                sort_preserve_tags: Vec::new(),
            };
            let _ = bds.to_dta(&out_path);
            bfile_saved = out_path.to_string_lossy().to_string();
        }

        let ses = ee_diag_sqrt(&vcov);
        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!(
                "{:<48}Number of obs = {obs_s}",
                "Bootstrap results"
            );
            println!("{:<48}Replications  = {}", "", coef_table::fmt_int_commas(r_cnt));
            println!();
            println!("Parametric ROC estimation");
            if !ctrl_cols.is_empty() {
                println!(
                    "Covariate control      : {}",
                    if ctrl_linear {
                        "linear regression"
                    } else {
                        "stratification"
                    }
                );
                println!("Control variables      : {}", ctrl_names.join(" "));
            }
            println!(
                "Control standardization: {}",
                if pvc_normal { "normal" } else { "empirical" }
            );
            println!("ROC method             : parametric                  Link: probit");
            println!("  Status    : {ref_name}");
            println!("  Classifier: {}", cls_names.join(" "));
            if let Some(nc) = n_clusters {
                println!(
                    "                               (Replications based on {} clusters in {})",
                    coef_table::fmt_int_commas(nc),
                    cl_name.as_deref().unwrap_or("")
                );
            }
            println!("{}", "-".repeat(78));
            println!(
                "{:>14}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                "", "Coefficient", "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            for i in 0..p_tot {
                let z = if ses[i] > 0.0 { coefs[i] / ses[i] } else { 0.0 };
                let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                println!(
                    "{:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                    names[i],
                    ee_fmt_num_col(coefs[i], 11),
                    ee_fmt_num_col(ses[i], 10),
                    z,
                    pv,
                    ee_fmt_num_col(coefs[i] - zcrit * ses[i], 10),
                    ee_fmt_num_col(coefs[i] + zcrit * ses[i], 10)
                );
            }
            if is_marginal {
                for ci in 0..n_cls {
                    let off = ci * p_cls;
                    let ic = coefs[off];
                    let sc = coefs[off + 1];
                    let auc_est = normal_cdf(ic / (1.0 + sc * sc).sqrt());
                    let auc_draws: Vec<f64> = boot_draws
                        .iter()
                        .map(|d| normal_cdf(d[off] / (1.0 + d[off + 1] * d[off + 1]).sqrt()))
                        .collect();
                    let (_, a_se, _, a_lo, a_hi, _, _, _, _) = boot_summary(auc_est, &auc_draws);
                    let z = if a_se.is_finite() && a_se > 0.0 {
                        auc_est / a_se
                    } else {
                        0.0
                    };
                    let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                    println!(
                        "{:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                        "AUC",
                        ee_fmt_num_col(auc_est, 11),
                        fmt_rocreg_num(a_se, 10),
                        z,
                        pv,
                        fmt_rocreg_num(a_lo, 10),
                        fmt_rocreg_num(a_hi, 10)
                    );
                }
            }
            println!("{}", "-".repeat(78));
            if is_marginal && n_cls > 1 && r_cnt >= 2 {
                let auc_ests: Vec<f64> = (0..n_cls)
                    .map(|ci| {
                        let off = ci * p_cls;
                        let ic = coefs[off];
                        let sc = coefs[off + 1];
                        normal_cdf(ic / (1.0 + sc * sc).sqrt())
                    })
                    .collect();
                let mut auc_draws: Vec<Vec<f64>> = Vec::with_capacity(r_cnt);
                for d in &boot_draws {
                    auc_draws.push(
                        (0..n_cls)
                            .map(|ci| {
                                let off = ci * p_cls;
                                normal_cdf(d[off] / (1.0 + d[off + 1] * d[off + 1]).sqrt())
                            })
                            .collect(),
                    );
                }
                let rf = r_cnt as f64;
                let mut auc_mean = vec![0.0; n_cls];
                for ad in &auc_draws {
                    for ci in 0..n_cls {
                        auc_mean[ci] += ad[ci] / rf;
                    }
                }
                let mut auc_vcov = vec![vec![0.0; n_cls]; n_cls];
                for ad in &auc_draws {
                    for a in 0..n_cls {
                        for b in 0..n_cls {
                            auc_vcov[a][b] +=
                                (ad[a] - auc_mean[a]) * (ad[b] - auc_mean[b]) / (rf - 1.0);
                        }
                    }
                }
                let df = n_cls - 1;
                let mut diff = vec![0.0; df];
                let mut cmat = vec![vec![0.0; df]; df];
                for i in 0..df {
                    diff[i] = auc_ests[i] - auc_ests[df];
                    for j in 0..df {
                        cmat[i][j] = auc_vcov[i][j] - auc_vcov[i][df] - auc_vcov[df][j]
                            + auc_vcov[df][df];
                    }
                }
                if let Ok(inv_d) = solve_linear_system(&cmat, &diff) {
                    let chi2: f64 = diff.iter().zip(&inv_d).map(|(a, b)| a * b).sum();
                    if chi2.is_finite() && chi2 >= 0.0 {
                        let pval = chi2_sf(chi2, df as f64);
                        println!("H0: All classifiers have equal AUC values");
                        println!("Ha: At least one classifier has a different AUC value");
                        println!(
                            "P-value:   {:>10.7}     Test based on bootstrap (N) assumptions.",
                            pval
                        );
                    }
                }
            }
        }

        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("rocreg".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("rocreg {rest}")));
        eres.insert("refvar".to_string(), Cell::String(ref_name));
        eres.insert("classvar".to_string(), Cell::String(cls_names[0].clone()));
        eres.insert("classvars".to_string(), Cell::String(cls_names.join(" ")));
        eres.insert("roccov".to_string(), Cell::String(roc_names.join(" ")));
        eres.insert("ctrlcov".to_string(), Cell::String(ctrl_names.join(" ")));
        eres.insert("ctrlmodel".to_string(), Cell::String(ctrlmodel_opt));
        eres.insert(
            "pvc".to_string(),
            Cell::String(if pvc_normal { "normal" } else { "empirical" }.to_string()),
        );
        eres.insert("probit".to_string(), Cell::String("probit".to_string()));
        if nobstrata {
            eres.insert("nobstrata".to_string(), Cell::String("nobstrata".to_string()));
        }
        if nobootstrap {
            eres.insert("nobootstrap".to_string(), Cell::String("nobootstrap".to_string()));
        }
        if bootcc {
            eres.insert("bootcc".to_string(), Cell::String("bootcc".to_string()));
        }
        if tiecorrected {
            eres.insert("tiecorrected".to_string(), Cell::String("tiecorrected".to_string()));
        }
        eres.insert("title".to_string(), Cell::String("Parametric ROC estimation".to_string()));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("N_reps".to_string(), Cell::Number(r_cnt as f64));
        eres.insert("breps".to_string(), Cell::Number(r_cnt as f64));
        eres.insert("level".to_string(), Cell::Number(level));
        eres.insert("vce".to_string(), Cell::String("bootstrap".to_string()));
        if ctrlfprall {
            eres.insert("ctrlfprall".to_string(), Cell::String("ctrlfprall".to_string()));
        } else {
            eres.insert("fprpts".to_string(), Cell::Number(fprpts as f64));
        }
        if let Some(ref cn) = cl_name {
            eres.insert("clustvar".to_string(), Cell::String(cn.clone()));
        }
        if let Some(nc) = n_clusters {
            eres.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        if !bfile_saved.is_empty() {
            eres.insert("bfile".to_string(), Cell::String(bfile_saved));
        }
        let mut extra_mats = Vec::new();
        if !boot_draws.is_empty() {
            let mut bdata = Vec::with_capacity(r_cnt * p_tot);
            for d in &boot_draws {
                bdata.extend_from_slice(d);
            }
            let (mut ceqs, mut cnames) = (Vec::with_capacity(p_tot), Vec::with_capacity(p_tot));
            for nm in &names {
                let (eq, cn) = ee_split_eq_name(nm);
                ceqs.push(eq);
                cnames.push(cn);
            }
            extra_mats.push((
                "b_boot".to_string(),
                StataMatrix {
                    rows: r_cnt,
                    cols: p_tot,
                    data: bdata.clone(),
                    row_names: (1..=r_cnt).map(|i| format!("r{i}")).collect(),
                    row_eqs: vec!["_".to_string(); r_cnt],
                    col_names: cnames.clone(),
                    col_eqs: ceqs.clone(),
                },
            ));
            extra_mats.push((
                "b_bs".to_string(),
                StataMatrix {
                    rows: r_cnt,
                    cols: p_tot,
                    data: bdata,
                    row_names: (1..=r_cnt).map(|i| format!("r{i}")).collect(),
                    row_eqs: vec!["_".to_string(); r_cnt],
                    col_names: cnames,
                    col_eqs: ceqs,
                },
            ));
        }
        // Leave self.last_regression = None so `testnl` reads `e(b)` and `e(V)` directly!
        ee_commit_eclass_only(self, &names, &coefs, &vcov, sample_mask, None, eres, extra_mats);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 13. xtgee (Generalized estimating equations)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_xtgee(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("xtgee", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let ivar_opt = opts.value(&["i"]);
        let tvar_opt = opts.value(&["t"]);
        let fam_opt = opts
            .value(&["family", "fam"])
            .unwrap_or_else(|| "gaussian".into())
            .to_ascii_lowercase();
        let link_opt = opts.value(&["link"]).map(|s| s.to_ascii_lowercase());
        let corr_opt = opts
            .value(&["corr", "correlation"])
            .unwrap_or_else(|| "exchangeable".into())
            .to_ascii_lowercase();
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "eform", "or", "irr", "coef", "nodisplay"]);
        opts.accept_value(&["level", "l", "iterate", "iter", "scale", "offset", "exposure"]);
        opts.finish()?;

        let link = link_opt.unwrap_or_else(|| match fam_opt.as_str() {
            "binomial" | "bin" | "bernoulli" => "logit".to_string(),
            "poisson" | "pois" | "gamma" | "gam" => "log".to_string(),
            _ => "identity".to_string(),
        });

        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtgee requires a dependent variable"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
        let ivar_name = ivar_opt.or_else(|| self.panel_var.clone());
        let ivar_col = match &ivar_name {
            Some(nm) => Some(ds.column_index(nm)?),
            None => None,
        };
        let tvar_name = tvar_opt.or_else(|| self.time_var.clone());
        let tvar_col = match &tvar_name {
            Some(nm) => ds.variable_index(nm),
            None => None,
        };

        let k_x = terms.len();
        let p = k_x + if noconstant { 0 } else { 1 };
        let mut y_vec = Vec::new();
        let mut x_mat = Vec::new();
        let mut panels: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        let mut t_vals = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];

        for &r in &row_indices {
            let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let mut x = Vec::with_capacity(p);
            let mut ok = true;
            for t in &terms {
                match t.eval(&ds.rows[r]) {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if !noconstant {
                x.push(1.0);
            }
            let pkey = match ivar_col {
                Some(ic) => format_cell_for_display(&ds.rows[r][ic]),
                None => format!("{r}"),
            };
            let tv = tvar_col
                .and_then(|tc| ds.rows[r][tc].as_number())
                .unwrap_or(y_vec.len() as f64);
            let idx = y_vec.len();
            sample_mask[r] = true;
            y_vec.push(yv);
            x_mat.push(x);
            t_vals.push(tv);
            panels.entry(pkey).or_default().push(idx);
        }
        let n_obs = y_vec.len();
        if n_obs < p {
            return Err(rc_err(2001, "insufficient observations for xtgee"));
        }
        let mut panel_list: Vec<Vec<usize>> = panels.into_values().collect();
        for grp in &mut panel_list {
            grp.sort_by(|&a, &b| t_vals[a].total_cmp(&t_vals[b]));
        }
        let n_groups = panel_list.len();

        let is_gauss_id = fam_opt.starts_with("gaus") && link.starts_with("id");
        let inv_link = |eta: f64| -> f64 {
            match link.as_str() {
                "logit" => ee_logistic(eta.clamp(-30.0, 30.0)),
                "probit" => normal_cdf(eta.clamp(-10.0, 10.0)),
                "log" => eta.clamp(-30.0, 30.0).exp(),
                _ => eta,
            }
        };
        let dmu_deta = |eta: f64, mu: f64| -> f64 {
            match link.as_str() {
                "logit" => (mu * (1.0 - mu)).max(1e-12),
                "probit" => ee_normal_pdf(eta.clamp(-10.0, 10.0)).max(1e-12),
                "log" => mu.max(1e-12),
                _ => 1.0,
            }
        };
        let var_fn = |mu: f64| -> f64 {
            match fam_opt.as_str() {
                "binomial" | "bin" | "bernoulli" => (mu * (1.0 - mu)).max(1e-12),
                "poisson" | "pois" => mu.max(1e-12),
                "gamma" | "gam" => (mu * mu).max(1e-12),
                _ => 1.0,
            }
        };

        // Initial OLS beta
        let mut xtx0 = vec![vec![0.0; p]; p];
        let mut xty0 = vec![0.0; p];
        for i in 0..n_obs {
            let y0 = if link == "log" {
                y_vec[i].max(0.1).ln()
            } else {
                y_vec[i]
            };
            for a in 0..p {
                xty0[a] += x_mat[i][a] * y0;
                for b in 0..p {
                    xtx0[a][b] += x_mat[i][a] * x_mat[i][b];
                }
            }
        }
        let mut beta = solve_linear_system(&xtx0, &xty0).unwrap_or_else(|_| vec![0.0; p]);
        let mut alpha_corr = 0.0_f64;
        let mut phi = 1.0_f64;
        let mut bread = vec![vec![0.0; p]; p];
        let mut meat = vec![vec![0.0; p]; p];
        let use_exch = corr_opt.starts_with("exc");
        let use_ar1 = corr_opt.starts_with("ar");

        for _ in 0..60 {
            let mut pearson = vec![0.0; n_obs];
            let mut sq_sum = 0.0;
            for i in 0..n_obs {
                let eta: f64 = x_mat[i].iter().zip(&beta).map(|(x, b)| x * b).sum();
                let mu = inv_link(eta);
                let v = var_fn(mu);
                let r = (y_vec[i] - mu) / v.sqrt();
                pearson[i] = r;
                sq_sum += r * r;
            }
            phi = if is_gauss_id {
                sq_sum / (n_obs as f64)
            } else if fam_opt.starts_with("bin") || fam_opt.starts_with("pois") {
                1.0
            } else {
                sq_sum / (n_obs.saturating_sub(p)).max(1) as f64
            };

            // Estimate working correlation parameter alpha
            if use_exch {
                let mut num = 0.0;
                let mut den = 0.0;
                for grp in &panel_list {
                    let ni = grp.len();
                    if ni < 2 {
                        continue;
                    }
                    let sum_r: f64 = grp.iter().map(|&i| pearson[i]).sum();
                    let sum_r2: f64 = grp.iter().map(|&i| pearson[i] * pearson[i]).sum();
                    num += sum_r * sum_r - sum_r2;
                    den += (ni * (ni - 1)) as f64;
                }
                let denom = phi * den;
                alpha_corr = if denom > 0.0 {
                    (num / denom).clamp(-0.95, 0.99)
                } else {
                    0.0
                };
            } else if use_ar1 {
                let mut num = 0.0;
                let mut den = 0.0;
                for grp in &panel_list {
                    for w in grp.windows(2) {
                        num += pearson[w[0]] * pearson[w[1]];
                        den += 1.0;
                    }
                }
                let denom = phi * den;
                alpha_corr = if denom > 0.0 {
                    (num / denom).clamp(-0.95, 0.99)
                } else {
                    0.0
                };
            } else {
                alpha_corr = 0.0;
            }

            // Accumulate GEE Fisher information H = sum D_i' V_i^{-1} D_i and score g = sum D_i' V_i^{-1} (y_i - mu_i)
            let mut h = vec![vec![0.0; p]; p];
            let mut g = vec![0.0; p];
            meat.iter_mut().for_each(|r| r.fill(0.0));

            for grp in &panel_list {
                let ni = grp.len();
                let mut ri = vec![0.0; ni];
                let mut di = vec![vec![0.0; p]; ni];
                for (local, &obs) in grp.iter().enumerate() {
                    let eta: f64 = x_mat[obs].iter().zip(&beta).map(|(x, b)| x * b).sum();
                    let mu = inv_link(eta);
                    let dm = dmu_deta(eta, mu);
                    let sv = var_fn(mu).sqrt();
                    ri[local] = (y_vec[obs] - mu) / sv;
                    for j in 0..p {
                        di[local][j] = dm * x_mat[obs][j] / sv;
                    }
                }
                // Apply R_i^{-1} cleanly (Sherman-Morrison for exchangeable, tridiagonal for AR1)
                let apply_rinv = |v: &[f64]| -> Vec<f64> {
                    if use_exch && ni > 1 && alpha_corr.abs() > 1e-12 {
                        let c1 = 1.0 / (1.0 - alpha_corr);
                        let c2 = alpha_corr / (1.0 + (ni as f64 - 1.0) * alpha_corr);
                        let s: f64 = v.iter().sum();
                        v.iter().map(|&vi| c1 * (vi - c2 * s)).collect()
                    } else if use_ar1 && ni > 1 && alpha_corr.abs() > 1e-12 {
                        let a = alpha_corr;
                        let a2 = a * a;
                        let d = 1.0 / (1.0 - a2);
                        let mut out = vec![0.0; ni];
                        for k in 0..ni {
                            let diag = if k == 0 || k == ni - 1 { 1.0 } else { 1.0 + a2 };
                            let mut val = diag * v[k];
                            if k > 0 {
                                val -= a * v[k - 1];
                            }
                            if k + 1 < ni {
                                val -= a * v[k + 1];
                            }
                            out[k] = d * val;
                        }
                        out
                    } else {
                        v.to_vec()
                    }
                };
                let rinv_r = apply_rinv(&ri);
                let mut gi = vec![0.0; p];
                for j in 0..p {
                    let mut s = 0.0;
                    for k in 0..ni {
                        s += di[k][j] * rinv_r[k];
                    }
                    gi[j] = s;
                    g[j] += s;
                }
                for a in 0..p {
                    for b in 0..p {
                        meat[a][b] += gi[a] * gi[b];
                    }
                }
                for j in 0..p {
                    let col_j: Vec<f64> = (0..ni).map(|k| di[k][j]).collect();
                    let rinv_dj = apply_rinv(&col_j);
                    for a in 0..p {
                        let mut s = 0.0;
                        for k in 0..ni {
                            s += di[k][a] * rinv_dj[k];
                        }
                        h[a][j] += s;
                    }
                }
            }

            let delta = solve_linear_system(&h, &g)?;
            let mut max_d = 0.0_f64;
            for j in 0..p {
                beta[j] += delta[j];
                max_d = max_d.max(delta[j].abs());
            }
            bread = ee_safe_invert_pos(&h);
            if max_d < 1e-10 {
                break;
            }
        }

        // Model-based V = phi * H^{-1}; robust V = H^{-1} meat H^{-1}
        let vcov = match &vce {
            VceMode::Robust | VceMode::Cluster(_) => sandwich_matrix(&bread, &meat, 1.0),
            _ => bread
                .iter()
                .map(|row| row.iter().map(|&v| v * phi).collect())
                .collect(),
        };
        let ses = ee_diag_sqrt(&vcov);
        let slope_idxs: Vec<usize> = (0..k_x).collect();
        let (chi2_m, df_m) = ee_wald_chi2(&beta, &vcov, &slope_idxs).unwrap_or((0.0, k_x));

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names,
            terms,
            coefs: beta,
            ses,
            vcov,
            noconstant,
            sample_mask,
            n_obs,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: phi.sqrt(),
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: Some(chi2_m),
            r2_p: None,
            rank: p,
            vce,
            n_clust: if n_groups > 0 { Some(n_groups) } else { None },
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!(
                "{:<48}Number of obs     = {:>7}",
                "GEE population-averaged model", obs_s
            );
            println!(
                "Group variable: {:<32}Number of groups  = {:>7}",
                ivar_name.as_deref().unwrap_or("(none)"),
                n_groups
            );
            println!(
                "Family: {:<40}Wald chi2({df_m})      = {:>7.2}",
                fam_opt, chi2_m
            );
            println!(
                "Link:   {:<40}Prob > chi2       = {:>7.4}",
                link,
                chi2_sf(chi2_m, df_m.max(1) as f64)
            );
            println!(
                "Correlation: {:<35}Scale parameter   = {:>7.4}",
                corr_opt, phi
            );
            coef_table::print_stata_coef_table(&fitted, Some(ds), &depvar_name, None, None, self.level, &[]);
        }

        let extra = vec![
            ("family".to_string(), Cell::String(fam_opt)),
            ("link".to_string(), Cell::String(link)),
            ("corr".to_string(), Cell::String(corr_opt)),
            ("N_g".to_string(), Cell::Number(n_groups as f64)),
            ("phi".to_string(), Cell::Number(phi)),
            ("alpha".to_string(), Cell::Number(alpha_corr)),
        ];
        ee_commit_model(self, fitted, format!("xtgee {rest}"), Some("xtgee"), extra);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 14. reri (Relative excess risk due to interaction)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_reri(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("reri", options);
        let noisily = opts.flag(&["noisily", "noi"]);
        let want_rr = opts.flag(&["rr"]);
        let want_or = opts.flag(&["or"]);
        let want_irr = opts.flag(&["irr"]);
        let want_hr = opts.flag(&["hr"]);
        let want_ml = opts.flag(&["ml"]);
        let nofvlabel = opts.flag(&["nofvlabel"]);
        let nolegend = opts.flag(&["nolegend"]);
        let baselevel1_opt = opts.value(&["baselevel1", "base1"]);
        let baselevel2_opt = opts.value(&["baselevel2", "base2"]);
        let user_vce = opts.parse_vce(VcePolicy::MLE)?;
        opts.accept_flag(&["err", "coef", "nolog"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;

        let (subcmd_raw, after_cmd) = split_word(main.trim());
        let subcmd = subcmd_raw.to_ascii_lowercase();
        let (varlist_str, qualifiers) = split_qualifiers(after_cmd)?;
        let tokens = split_names(&varlist_str);
        let is_stcox = subcmd == "stcox";
        let (depvar_opt, v1, v2, covars): (Option<String>, String, String, Vec<String>) = if is_stcox {
            if tokens.len() < 2 {
                return Err(rc_err(102, "reri stcox requires var1 var2"));
            }
            (None, tokens[0].clone(), tokens[1].clone(), tokens[2..].to_vec())
        } else {
            if tokens.len() < 3 {
                return Err(rc_err(102, "reri requires cmd depvar var1 var2"));
            }
            (
                Some(tokens[0].clone()),
                tokens[1].clone(),
                tokens[2].clone(),
                tokens[3..].to_vec(),
            )
        };

        let parse_base = |opt: Option<String>, opt_name: &str| -> Result<i32, String> {
            match opt {
                None => Ok(0),
                Some(s) => s
                    .trim()
                    .parse::<i32>()
                    .map_err(|_| rc_err(198, format!("option {opt_name}() requires an integer"))),
            }
        };
        let b1 = parse_base(baselevel1_opt, "baselevel1")?;
        let b2 = parse_base(baselevel2_opt, "baselevel2")?;

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();

        let pick_exposed = |var: &str, base: i32| -> Result<i32, String> {
            let col = ds.column_index(var)?;
            for &r in &row_indices {
                if let Some(v) = ds.rows[r][col].as_number() {
                    if v.is_finite() && (v - v.round()).abs() < 1e-9 {
                        let code = v.round() as i32;
                        if code != base {
                            return Ok(code);
                        }
                    }
                }
            }
            Ok(if base == 0 { 1 } else { 0 })
        };
        let e1 = pick_exposed(&v1, b1)?;
        let e2 = pick_exposed(&v2, b2)?;

        let fmt_lvl = |var: &str, code: i32| -> String {
            let s = code.to_string();
            if nofvlabel {
                s
            } else {
                coef_table::lookup_value_label(Some(ds), var, &s).unwrap_or(s)
            }
        };
        let lbl_01 = format!("{}#{}", fmt_lvl(&v1, b1), fmt_lvl(&v2, e2));
        let lbl_10 = format!("{}#{}", fmt_lvl(&v1, e1), fmt_lvl(&v2, b2));
        let lbl_11 = format!("{}#{}", fmt_lvl(&v1, e1), fmt_lvl(&v2, e2));

        // Build disjoint exposure interaction terms: b1.v1#e2.v2, e1.v1#b2.v2, e1.v1#e2.v2
        let mut rhs_tokens = vec![
            format!("{b1}.{v1}#{e2}.{v2}"),
            format!("{e1}.{v1}#{b2}.{v2}"),
            format!("{e1}.{v1}#{e2}.{v2}"),
        ];
        rhs_tokens.extend(covars);

        let (term_names, terms) = expand_rhs_design(ds, &rhs_tokens, &row_indices)?;
        let depvar_name = match &depvar_opt {
            Some(dv) => ds.variables[ds.column_index(dv)?].name.clone(),
            None => "_t".to_string(),
        };

        let effective_vce = if let Some(v) = user_vce {
            v
        } else if subcmd == "poisson" {
            let dv = depvar_opt.as_deref().unwrap();
            let dep_col = ds.column_index(dv)?;
            let mut saw_any = false;
            let mut all_01 = true;
            for &r in &row_indices {
                let cells = &ds.rows[r];
                let Some(yv) = cells[dep_col].as_number() else {
                    continue;
                };
                if !terms.iter().all(|t| t.eval(cells).is_some()) {
                    continue;
                }
                saw_any = true;
                if yv != 0.0 && yv != 1.0 {
                    all_01 = false;
                    break;
                }
            }
            if saw_any && all_01 {
                VceMode::Robust
            } else {
                VceMode::Oim
            }
        } else {
            VceMode::Oim
        };

        let fitted = match subcmd.as_str() {
            "binreg" => {
                let depvar_col = ds.column_index(depvar_opt.as_deref().unwrap())?;
                crate::regression::fit_binreg(
                    ds,
                    depvar_col,
                    depvar_name.clone(),
                    term_names,
                    terms,
                    None,
                    "log",
                    &row_indices,
                    false,
                    effective_vce.clone(),
                )?
            }
            "logit" | "logistic" => crate::regression::fit_binary_mle(
                ds,
                depvar_opt.as_deref().unwrap(),
                &rhs_tokens,
                &mask,
                false,
                effective_vce.clone(),
                ModelKind::Logit,
                None,
            )?,
            "poisson" => {
                let depvar_col = ds.column_index(depvar_opt.as_deref().unwrap())?;
                crate::regression::fit_poisson_mle(
                    ds,
                    depvar_col,
                    depvar_name.clone(),
                    term_names,
                    terms,
                    &row_indices,
                    false,
                    effective_vce.clone(),
                    None,
                    None,
                    false,
                )?
            }
            "nbreg" => {
                let depvar_col = ds.column_index(depvar_opt.as_deref().unwrap())?;
                crate::regression::fit_nbreg_mle(
                    ds,
                    depvar_col,
                    depvar_name.clone(),
                    term_names,
                    terms,
                    &row_indices,
                    false,
                    effective_vce.clone(),
                    None,
                    None,
                    false,
                )?
            }
            "stcox" => {
                let t_col = ds
                    .variable_index("_t")
                    .ok_or_else(|| rc_err(119, "data not stset (missing _t)"))?;
                let d_col = ds
                    .variable_index("_d")
                    .ok_or_else(|| rc_err(119, "data not stset (missing _d)"))?;
                let t0_col = ds.variable_index("_t0");
                let st_col = ds.variable_index("_st");
                crate::regression::fit_stcox(
                    ds,
                    t_col,
                    t0_col,
                    d_col,
                    st_col,
                    term_names,
                    terms,
                    &row_indices,
                    false,
                    effective_vce.clone(),
                )?
            }
            other => {
                return Err(rc_err(
                    198,
                    format!("reri: unsupported estimation command '{other}'"),
                ));
            }
        };

        let b1_hat = fitted.coefs[0];
        let b2_hat = fitted.coefs[1];
        let b3_hat = fitted.coefs[2];
        let rr01 = b1_hat.exp();
        let rr10 = b2_hat.exp();
        let rr11 = b3_hat.exp();

        let quad = |g: [f64; 3]| -> f64 {
            let mut s = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    s += g[i] * fitted.vcov[i][j] * g[j];
                }
            }
            s.max(0.0).sqrt()
        };

        let reri = rr11 - rr01 - rr10 + 1.0;
        let se_reri = quad([-rr01, -rr10, rr11]);
        let ap = reri / rr11;
        let se_ap = quad([-rr01 / rr11, -rr10 / rr11, (rr01 + rr10 - 1.0) / rr11]);
        let si_den = rr01 + rr10 - 2.0;
        let si_num = rr11 - 1.0;
        let si = si_num / si_den;
        let se_si = quad([
            -si_num * rr01 / (si_den * si_den),
            -si_num * rr10 / (si_den * si_den),
            rr11 / si_den,
        ]);
        let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
        let lvl_txt = ee_fmt_level(self.level);
        let show_ratio = want_rr || want_or || want_irr || want_hr;

        // Compute all 6 rows of r(reri_table): -+, +-, ++, RERI, AP, SI
        let mut table_rows: Vec<(String, f64, f64, f64, f64, f64, f64)> = Vec::with_capacity(6);
        for (lbl, b_j, v_jj) in [
            ("- +", b1_hat, fitted.vcov[0][0]),
            ("+ -", b2_hat, fitted.vcov[1][1]),
            ("+ +", b3_hat, fitted.vcov[2][2]),
        ] {
            let se_b = v_jj.max(0.0).sqrt();
            let rr_j = b_j.exp();
            let se_rr = rr_j * se_b;
            let z_j = if se_b > 0.0 { b_j / se_b } else { f64::NAN };
            let p_j = if z_j.is_finite() {
                2.0 * (1.0 - normal_cdf(z_j.abs()))
            } else {
                f64::NAN
            };
            let lo_rr = (b_j - zcrit * se_b).exp();
            let hi_rr = (b_j + zcrit * se_b).exp();
            let (est, lo, hi) = if show_ratio {
                (rr_j, lo_rr, hi_rr)
            } else {
                (rr_j - 1.0, lo_rr - 1.0, hi_rr - 1.0)
            };
            table_rows.push((lbl.to_string(), est, se_rr, z_j, p_j, lo, hi));
        }
        let z_r = if se_reri > 0.0 { reri / se_reri } else { f64::NAN };
        let p_r = if z_r.is_finite() {
            2.0 * (1.0 - normal_cdf(z_r.abs()))
        } else {
            f64::NAN
        };
        table_rows.push((
            "RERI".to_string(),
            reri,
            se_reri,
            z_r,
            p_r,
            reri - zcrit * se_reri,
            reri + zcrit * se_reri,
        ));
        let z_a = if se_ap > 0.0 { ap / se_ap } else { f64::NAN };
        let p_a = if z_a.is_finite() {
            2.0 * (1.0 - normal_cdf(z_a.abs()))
        } else {
            f64::NAN
        };
        table_rows.push((
            "Attr. prop.".to_string(),
            ap,
            se_ap,
            z_a,
            p_a,
            ap - zcrit * se_ap,
            ap + zcrit * se_ap,
        ));
        let (z_s, p_s, lo_s, hi_s) = if si > 0.0 && si.is_finite() && se_si > 0.0 && se_si.is_finite() {
            let se_ln = se_si / si;
            let zs = si.ln() / se_ln;
            let ps = 2.0 * (1.0 - normal_cdf(zs.abs()));
            (
                zs,
                ps,
                (si.ln() - zcrit * se_ln).exp(),
                (si.ln() + zcrit * se_ln).exp(),
            )
        } else {
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        };
        table_rows.push((
            "Synergy ind.".to_string(),
            si,
            se_si,
            z_s,
            p_s,
            lo_s,
            hi_s,
        ));

        let mut rt_data = Vec::with_capacity(36);
        for row in &table_rows {
            rt_data.push(row.1);
            rt_data.push(row.2);
            rt_data.push(row.3);
            rt_data.push(row.4);
            rt_data.push(row.5);
            rt_data.push(row.6);
        }
        let reri_table = StataMatrix {
            rows: 6,
            cols: 6,
            data: rt_data,
            row_names: vec![
                "-+".to_string(),
                "+-".to_string(),
                "++".to_string(),
                "RERI".to_string(),
                "AP".to_string(),
                "SI".to_string(),
            ],
            row_eqs: vec!["_".to_string(); 6],
            col_names: vec![
                "b".to_string(),
                "se".to_string(),
                "z".to_string(),
                "pvalue".to_string(),
                "ll".to_string(),
                "ul".to_string(),
            ],
            col_eqs: vec!["_".to_string(); 6],
        };

        let any_nonpos_err = rr01 <= 1.0 || rr10 <= 1.0 || rr11 <= 1.0;

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(fitted.n_obs);
            let eform_lbl = if want_rr {
                "Risk ratio"
            } else if want_or {
                "Odds ratio"
            } else if want_irr {
                "IRR"
            } else if want_hr {
                "Haz. ratio"
            } else {
                match subcmd.as_str() {
                    "binreg" => "Risk ratio",
                    "logit" | "logistic" => "Odds ratio",
                    "poisson" | "nbreg" => "IRR",
                    "stcox" => "Haz. ratio",
                    _ => "Risk ratio",
                }
            };
            let (vce_hdr, se_hdr) = match &effective_vce {
                VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
                    ("Robust", "std. err.")
                }
                _ if subcmd == "binreg" => ("EIM", "std. err."),
                _ => ("", "Std. err."),
            };

            if noisily {
                println!("Fitting {subcmd}:");
                match subcmd.as_str() {
                    "binreg" => {
                        let df_s = coef_table::fmt_int_commas(fitted.df_r);
                        let dev = fitted
                            .extra_e
                            .get("deviance")
                            .and_then(Cell::as_number)
                            .unwrap_or(0.0);
                        let pearson = fitted
                            .extra_e
                            .get("dispers")
                            .and_then(Cell::as_number)
                            .unwrap_or(0.0);
                        let bic = fitted
                            .extra_e
                            .get("bic")
                            .and_then(Cell::as_number)
                            .unwrap_or(0.0);
                        let dev_df = if fitted.df_r > 0 {
                            dev / fitted.df_r as f64
                        } else {
                            f64::NAN
                        };
                        let pear_df = if fitted.df_r > 0 {
                            pearson / fitted.df_r as f64
                        } else {
                            f64::NAN
                        };
                        let opt_str = if want_ml {
                            "Optimization     : ML"
                        } else {
                            "Optimization     : MQL Fisher scoring"
                        };
                        let se_kind = if matches!(
                            effective_vce,
                            VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_)
                        ) {
                            "                   (IRLS robust)"
                        } else {
                            "                   (IRLS EIM)"
                        };
                        println!(
                            "{:<48}Number of obs   = {:>11}",
                            "Generalized linear models", obs_s
                        );
                        println!("{opt_str:<48}Residual df     = {:>11}", df_s);
                        println!("{se_kind:<48}Scale parameter = {:>11}", "1");
                        println!(
                            "Deviance         = {:<29}(1/df) Deviance = {:>11}",
                            coef_table::fmt_g(dev, 12),
                            coef_table::fmt_g(dev_df, 9)
                        );
                        println!(
                            "Pearson          = {:<29}(1/df) Pearson  = {:>11}",
                            coef_table::fmt_g(pearson, 12),
                            coef_table::fmt_g(pear_df, 9)
                        );
                        println!("Variance function: V(u) = u*(1-u/1)             [Binomial]");
                        println!("Link function    : g(u) = ln(u)                 [Log]");
                        println!("{:<48}BIC             = {:>11}", "", coef_table::fmt_g(bic, 9));
                        println!();
                    }
                    "poisson" => {
                        println!("{:<48}Number of obs = {obs_s}", "Poisson regression");
                    }
                    "logit" | "logistic" => {
                        println!("{:<48}Number of obs = {obs_s}", "Logistic regression");
                    }
                    "nbreg" => {
                        println!(
                            "{:<48}Number of obs = {obs_s}",
                            "Negative binomial regression"
                        );
                    }
                    "stcox" => {
                        println!("{:<48}Number of obs = {obs_s}", "Cox regression");
                    }
                    _ => {}
                }
                coef_table::print_stata_coef_table_opts(
                    &fitted,
                    Some(ds),
                    &depvar_name,
                    None,
                    Some(eform_lbl),
                    true,
                    self.level,
                    &[],
                );
                if subcmd == "binreg" {
                    println!("Note: _cons estimates baseline risk.");
                }
            } else {
                println!("Fitting {subcmd} ...");
            }

            let model_desc = match subcmd.as_str() {
                "binreg" => "Binomial generalized linear",
                "poisson" => "Poisson",
                "logit" | "logistic" => "Logistic",
                "nbreg" => "Negative binomial",
                "stcox" => "Cox proportional hazards",
                _ => subcmd.as_str(),
            };
            let pair_hdr = format!("{v1}#{v2}");
            println!("Interaction of {v1} and {v2} on an additive scale");
            if !noisily {
                println!("Model: {model_desc:<39} Number of observations = {obs_s}");
            }
            if !nolegend {
                println!("{pair_hdr:>12}");
                println!("{:>12}   {lbl_01}", "- +");
                println!("{:>12}   {lbl_10}", "+ -");
                println!("{:>12}   {lbl_11}", "+ +");
                println!();
            }
            let est_hdr = if show_ratio { eform_lbl } else { "ERR" };
            println!("{}", "-".repeat(78));
            if !vce_hdr.is_empty() {
                println!("{:>12}   {:>11} {:>10}", "", "", vce_hdr);
            }
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                "", est_hdr, se_hdr, "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            println!("{pair_hdr:>12}");
            for (idx, row) in table_rows.iter().enumerate() {
                if idx == 3 {
                    println!();
                }
                if row.3.is_finite() {
                    println!(
                        "{:>12}   {} {} {:>7.2} {:>8.3}   {} {}",
                        row.0,
                        ee_fmt_num_col(row.1, 11),
                        ee_fmt_num_col(row.2, 10),
                        row.3,
                        row.4,
                        ee_fmt_num_col(row.5, 10),
                        ee_fmt_num_col(row.6, 10)
                    );
                } else {
                    println!(
                        "{:>12}   {} {}",
                        row.0,
                        ee_fmt_num_col(row.1, 11),
                        ee_fmt_num_col(row.2, 10)
                    );
                }
            }
            println!("{}", "-".repeat(78));
            if any_nonpos_err {
                println!("Notes: P>|z| for synergy index (SI) is for test H0: SI = 1.");
                println!("       Some estimates of excess relative risk are not positive.");
            } else {
                println!("Note: P>|z| for synergy index (SI) is for test H0: SI = 1.");
            }
        }

        let est_n = fitted.n_obs as f64;
        let extra = vec![
            ("reri".to_string(), Cell::Number(reri)),
            ("ap".to_string(), Cell::Number(ap)),
            ("si".to_string(), Cell::Number(si)),
            ("subcmd".to_string(), Cell::String(subcmd)),
        ];
        ee_commit_model(self, fitted, format!("reri {rest}"), Some("reri"), extra);
        self.r_results.insert("N".to_string(), Cell::Number(est_n));
        self.r_results.insert("reri".to_string(), Cell::Number(reri));
        self.r_results.insert("ap".to_string(), Cell::Number(ap));
        self.r_results.insert("si".to_string(), Cell::Number(si));
        self.r_results
            .insert("level".to_string(), Cell::Number(self.level));
        self.r_matrices.insert("reri_table".to_string(), reri_table);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 15. nl (Nonlinear least squares)
// ---------------------------------------------------------------------------

fn nl_count_param_occurrences(expr: &EeExpr, counts: &mut [usize]) {
    match expr {
        EeExpr::Param(idx) => {
            if let Some(c) = counts.get_mut(*idx) {
                *c += 1;
            }
        }
        EeExpr::LinComb(terms) => {
            for (idx, _) in terms {
                if let Some(c) = counts.get_mut(*idx) {
                    *c += 1;
                }
            }
        }
        EeExpr::Neg(inner) => nl_count_param_occurrences(inner, counts),
        EeExpr::BinOp(_, l, r) => {
            nl_count_param_occurrences(l, counts);
            nl_count_param_occurrences(r, counts);
        }
        EeExpr::Func(_, args) => {
            for a in args {
                nl_count_param_occurrences(a, counts);
            }
        }
        EeExpr::Num(_) | EeExpr::Var(_) => {}
    }
}

fn nl_collect_additive_params(expr: &EeExpr, out: &mut Vec<usize>) {
    match expr {
        EeExpr::BinOp('+' | '-', l, r) => {
            nl_collect_additive_params(l, out);
            nl_collect_additive_params(r, out);
        }
        EeExpr::Neg(inner) => nl_collect_additive_params(inner, out),
        EeExpr::Param(idx) => out.push(*idx),
        EeExpr::LinComb(terms) => {
            for (idx, dt) in terms {
                if dt.is_none() {
                    out.push(*idx);
                }
            }
        }
        _ => {}
    }
}

fn nl_builtin_equation(name_lower: &str, dep: &str, indep: &str) -> Option<(&'static str, String)> {
    match name_lower {
        "exp3" => Some(("exp3", format!("{dep} = {{b0}} + {{b1}}*{{b2}}^{indep}"))),
        "exp2" => Some(("exp2", format!("{dep} = {{b1}}*{{b2}}^{indep}"))),
        "exp2a" => Some(("exp2a", format!("{dep} = {{b1}}*(1 - {{b2}}^{indep})"))),
        "log4" => Some((
            "log4",
            format!("{dep} = {{b0}} + {{b1}}/(1 + exp(-{{b2}}*({indep} - {{b3}})))"),
        )),
        "log3" => Some((
            "log3",
            format!("{dep} = {{b1}}/(1 + exp(-{{b2}}*({indep} - {{b3}})))"),
        )),
        "gom4" => Some((
            "gom4",
            format!("{dep} = {{b0}} + {{b1}}*exp(-exp(-{{b2}}*({indep} - {{b3}})))"),
        )),
        "gom3" => Some((
            "gom3",
            format!("{dep} = {{b1}}*exp(-exp(-{{b2}}*({indep} - {{b3}})))"),
        )),
        _ => None,
    }
}

fn nl_solve_wls_1(y: &[f64], z: &[f64], w: &[f64]) -> Option<(f64, f64)> {
    let mut s_zz = 0.0;
    let mut s_zy = 0.0;
    for k in 0..y.len() {
        s_zz += w[k] * z[k] * z[k];
        s_zy += w[k] * z[k] * y[k];
    }
    if !(s_zz > 1e-18 && s_zz.is_finite() && s_zy.is_finite()) {
        return None;
    }
    let b1 = s_zy / s_zz;
    let mut rss = 0.0;
    for k in 0..y.len() {
        let r = y[k] - b1 * z[k];
        rss += w[k] * r * r;
    }
    if b1.is_finite() && rss.is_finite() {
        Some((b1, rss))
    } else {
        None
    }
}

fn nl_solve_wls_2x2(y: &[f64], z: &[f64], w: &[f64]) -> Option<(f64, f64, f64)> {
    let mut sw = 0.0;
    let mut sz = 0.0;
    let mut sy = 0.0;
    let mut szz = 0.0;
    let mut szy = 0.0;
    for k in 0..y.len() {
        let wk = w[k];
        let zk = z[k];
        let yk = y[k];
        sw += wk;
        sz += wk * zk;
        sy += wk * yk;
        szz += wk * zk * zk;
        szy += wk * zk * yk;
    }
    let det = sw * szz - sz * sz;
    if !(det.abs() > 1e-18 && det.is_finite()) {
        return None;
    }
    let b0 = (szz * sy - sz * szy) / det;
    let b1 = (sw * szy - sz * sy) / det;
    if !(b0.is_finite() && b1.is_finite()) {
        return None;
    }
    let mut rss = 0.0;
    for k in 0..y.len() {
        let r = y[k] - (b0 + b1 * z[k]);
        rss += w[k] * r * r;
    }
    if rss.is_finite() {
        Some((b0, b1, rss))
    } else {
        None
    }
}

fn nl_builtin_initial(name: &str, y: &[f64], x: &[f64], w: &[f64]) -> Option<Vec<f64>> {
    let n = y.len();
    if n == 0 {
        return None;
    }
    let has_non_int_x = x.iter().any(|&xv| (xv - xv.round()).abs() > 1e-12);
    match name {
        "exp3" | "exp2" | "exp2a" => {
            let candidates: &[f64] = &[
                -0.9, -0.5, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.05, 1.1, 1.2, 1.5,
            ];
            let mut best_rss = f64::INFINITY;
            let mut best_th: Option<Vec<f64>> = None;
            let mut z = vec![0.0; n];
            for &b2 in candidates {
                if b2 <= 0.0 && has_non_int_x {
                    continue;
                }
                let mut ok = true;
                for k in 0..n {
                    let p = b2.powf(x[k]);
                    if !p.is_finite() {
                        ok = false;
                        break;
                    }
                    z[k] = if name == "exp2a" { 1.0 - p } else { p };
                }
                if !ok {
                    continue;
                }
                if name == "exp3" {
                    if let Some((b0, b1, rss)) = nl_solve_wls_2x2(y, &z, w) {
                        if rss < best_rss {
                            best_rss = rss;
                            best_th = Some(vec![b0, b1, b2]);
                        }
                    }
                } else if let Some((b1, rss)) = nl_solve_wls_1(y, &z, w) {
                    if rss < best_rss {
                        best_rss = rss;
                        best_th = Some(vec![b1, b2]);
                    }
                }
            }
            best_th.or_else(|| {
                Some(if name == "exp3" {
                    vec![0.0, 1.0, 0.5]
                } else {
                    vec![1.0, 0.5]
                })
            })
        }
        "log4" | "log3" | "gom4" | "gom3" => {
            let sw = w.iter().sum::<f64>().max(1e-12);
            let x_mean = x.iter().zip(w).map(|(&xv, &wk)| xv * wk).sum::<f64>() / sw;
            let x_var = x
                .iter()
                .zip(w)
                .map(|(&xv, &wk)| wk * (xv - x_mean) * (xv - x_mean))
                .sum::<f64>()
                / sw;
            let x_sd = x_var.sqrt().max(1e-6);
            let x_min = x.iter().copied().fold(f64::INFINITY, f64::min);
            let x_max = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let range = (x_max - x_min).max(1e-6);
            let b3_grid = [x_min + 0.25 * range, x_mean, x_min + 0.75 * range];
            let b2_mults = [-4.0, -2.0, -1.0, -0.5, 0.5, 1.0, 2.0, 4.0];
            let is_log = name.starts_with("log");
            let has_b0 = name.ends_with('4');
            let mut best_rss = f64::INFINITY;
            let mut best_th: Option<Vec<f64>> = None;
            let mut z = vec![0.0; n];
            for &b3 in &b3_grid {
                for &m in &b2_mults {
                    let b2 = m / x_sd;
                    for k in 0..n {
                        let u = b2 * (x[k] - b3);
                        z[k] = if is_log {
                            1.0 / (1.0 + (-u.clamp(-50.0, 50.0)).exp())
                        } else {
                            (-(-u.clamp(-20.0, 20.0)).exp()).exp()
                        };
                    }
                    if has_b0 {
                        if let Some((b0, b1, rss)) = nl_solve_wls_2x2(y, &z, w) {
                            if rss < best_rss {
                                best_rss = rss;
                                best_th = Some(vec![b0, b1, b2, b3]);
                            }
                        }
                    } else if let Some((b1, rss)) = nl_solve_wls_1(y, &z, w) {
                        if rss < best_rss {
                            best_rss = rss;
                            best_th = Some(vec![b1, b2, b3]);
                        }
                    }
                }
            }
            best_th.or_else(|| {
                Some(if has_b0 {
                    vec![0.0, 1.0, 1.0 / x_sd, x_mean]
                } else {
                    vec![1.0, 1.0 / x_sd, x_mean]
                })
            })
        }
        _ => None,
    }
}

fn nl_apply_from_opt(
    from_opt: Option<&str>,
    param_names: &[String],
    matrices: &HashMap<String, StataMatrix>,
    theta: &mut [f64],
    theta_check: &mut [f64],
) {
    let Some(fspec) = from_opt else {
        return;
    };
    let p = param_names.len();
    let (fmain, fopts) = split_comma(fspec);
    let is_copy = fopts
        .split_whitespace()
        .any(|t| t.eq_ignore_ascii_case("copy"));
    let toks: Vec<&str> = fmain
        .split(|c: char| c.is_whitespace() || c == ',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .collect();
    let match_param = |raw: &str| -> Option<usize> {
        let pname = raw.trim().trim_start_matches('/');
        param_names.iter().position(|pn| {
            let base = pn.split(':').next().unwrap_or(pn.as_str());
            pn.eq_ignore_ascii_case(pname) || base.eq_ignore_ascii_case(pname)
        })
    };
    if toks.len() == 1 && !toks[0].contains('=') {
        if let Some(m) = matrices.get(toks[0]) {
            let mut matched_any = false;
            if !is_copy && m.col_names.len() == m.cols {
                for j in 0..m.cols.min(m.data.len()) {
                    let val = m.data[j];
                    if !val.is_finite() {
                        continue;
                    }
                    let eq = m.col_eqs.get(j).map(String::as_str).unwrap_or("_");
                    let cn = m.col_names[j].as_str();
                    let full = if eq != "_" && !eq.is_empty() {
                        format!("{eq}:{cn}")
                    } else {
                        cn.to_string()
                    };
                    if let Some(pi) = match_param(&full).or_else(|| match_param(cn)) {
                        theta[pi] = val;
                        theta_check[pi] = val;
                        matched_any = true;
                    }
                }
            }
            if !matched_any {
                for j in 0..p.min(m.data.len()) {
                    if m.data[j].is_finite() {
                        theta[j] = m.data[j];
                        theta_check[j] = m.data[j];
                    }
                }
            }
        } else if let Ok(v) = toks[0].parse::<f64>() {
            theta[0] = v;
            theta_check[0] = v;
        }
    } else if toks.iter().any(|t| t.contains('=')) {
        for tok in &toks {
            if let Some((nm, vs)) = tok.split_once('=') {
                if let Ok(v) = vs.trim().parse::<f64>() {
                    if let Some(pi) = match_param(nm) {
                        theta[pi] = v;
                        theta_check[pi] = v;
                    }
                }
            }
        }
    } else if toks.iter().all(|t| t.parse::<f64>().is_ok()) {
        for (j, tok) in toks.iter().take(p).enumerate() {
            if let Ok(v) = tok.parse::<f64>() {
                theta[j] = v;
                theta_check[j] = v;
            }
        }
    } else {
        let mut idx = 0usize;
        while idx + 1 < toks.len() {
            if let Ok(v) = toks[idx + 1].parse::<f64>() {
                if let Some(pi) = match_param(toks[idx]) {
                    theta[pi] = v;
                    theta_check[pi] = v;
                }
            }
            idx += 2;
        }
    }
}

fn nl_unique_tempvar(ds: &Dataset, prefix: &str) -> String {
    let mut n = 0usize;
    loop {
        let cand = if n == 0 {
            prefix.to_string()
        } else {
            format!("{prefix}_{n}")
        };
        if !ds.variables.iter().any(|v| v.name == cand) {
            return cand;
        }
        n += 1;
    }
}

impl Interpreter {
    pub(super) fn exec_nl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut defines: HashMap<String, String> = HashMap::new();
        let mut level = self.level;
        let mut max_iter = 200usize;
        let mut nolog = false;
        let mut noconstant = false;
        let mut leave = false;
        let mut vce_mode = VceMode::Ols;
        let mut vce_explicit = false;
        let mut title_opt_arg: Option<String> = None;
        let mut title2_opt: Option<String> = None;
        let mut from_opt: Option<String> = None;
        let mut lnlsq_k: Option<f64> = None;
        let mut parameters_opt: Option<String> = None;
        let mut nparameters_opt: Option<String> = None;
        let mut variables_opt: Option<String> = None;
        let mut hasconstant_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["define", "def"]) {
                if let Some((nm, body)) = inner.split_once(':') {
                    defines.insert(nm.trim().to_string(), body.trim().to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv = inner.trim().parse::<f64>().unwrap_or(self.level);
                if lv > 0.0 && lv < 100.0 {
                    level = lv;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
                max_iter = inner.trim().parse::<usize>().unwrap_or(200);
            } else if let Some(inner) = parse_paren_option(&opt, &["lnlsq"]) {
                let k_val = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid lnlsq() value: {inner}")))?;
                lnlsq_k = Some(k_val);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let vlow = inner.trim().to_ascii_lowercase();
                if vlow == "robust" || vlow == "r" {
                    vce_mode = VceMode::Robust;
                    vce_explicit = true;
                } else if vlow == "hc2" {
                    vce_mode = VceMode::Hc2;
                    vce_explicit = true;
                } else if vlow == "hc3" {
                    vce_mode = VceMode::Hc3;
                    vce_explicit = true;
                } else if vlow == "gnr" || vlow == "ols" {
                    vce_mode = VceMode::Ols;
                    vce_explicit = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title_opt_arg = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["title2"]) {
                title2_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["from", "initial", "init"]) {
                from_opt = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["parameters", "param"]) {
                parameters_opt = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["nparameters", "nparam"]) {
                nparameters_opt = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["variables", "vars"]) {
                variables_opt = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["hasconstant", "hascons"]) {
                hasconstant_opt = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("nolog") {
                nolog = true;
            } else if opt.eq_ignore_ascii_case("noconstant")
                || opt.eq_ignore_ascii_case("noconst")
                || opt.eq_ignore_ascii_case("nocons")
            {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("leave") {
                leave = true;
            } else if parse_paren_option(&opt, &["eps"]).is_some()
                || opt.eq_ignore_ascii_case("hasconstant")
            {
                // accepted
            }
        }
        let _ = nolog;

        let nl_bare_param = |nm: &str| -> String {
            nm.split_once(':')
                .map(|(eq, cn)| if cn == "_cons" { eq } else { nm })
                .unwrap_or(nm)
                .to_string()
        };

        // Parse one of the 3 nl forms:
        //   1. `nl (depvar = <sexp>) [if] [in] [weight] [, opts]`
        //   2. `nl funcprog @ depvar [varlist] [if] [in] [weight], parameters()|nparameters() [opts]`
        //   3. `nl sexpprog: depvar [varlist] [if] [in] [weight] [, opts]` (or built-in curve)
        let trimmed = main.trim();

        enum NlParsed {
            Expr {
                eq_str: String,
                qualifiers: Qualifiers,
                weight_spec: Option<(WeightKind, String)>,
                title_opt: Option<String>,
                nl_type: &'static str,
                builtin: Option<(&'static str, usize)>,
            },
            Func {
                full_prog_name: String,
                prog: UserProgram,
                depvar_col: usize,
                depvar_name: String,
                rhs_canon: Vec<String>,
                used_cols: Vec<usize>,
                qualifiers: Qualifiers,
                weight_spec: Option<(WeightKind, String)>,
                param_raw_names: Vec<String>,
                param_names: Vec<String>,
            },
        }

        let parsed = if trimmed.starts_with('(') {
            let mut depth = 0usize;
            let mut in_str = false;
            let mut end_pos = None;
            for (idx, ch) in trimmed.char_indices() {
                if ch == '"' {
                    in_str = !in_str;
                } else if !in_str {
                    if ch == '(' {
                        depth += 1;
                    } else if ch == ')' {
                        depth -= 1;
                        if depth == 0 {
                            end_pos = Some(idx + ch.len_utf8());
                            break;
                        }
                    }
                }
            }
            let end_pos = end_pos.ok_or_else(|| rc_err(198, "unclosed '(' in nl equation"))?;
            let eqs = split_parenthesized_exprs(&trimmed[..end_pos])?;
            let eq0 = eqs
                .into_iter()
                .next()
                .ok_or_else(|| rc_err(198, "nl requires an equation"))?;
            let (tail_no_w, weight_spec) = split_weight_clause(&trimmed[end_pos..])?;
            let (_, q) = split_qualifiers(&tail_no_w)?;
            NlParsed::Expr {
                eq_str: eq0,
                qualifiers: q,
                weight_spec,
                title_opt: None,
                nl_type: "sexpress",
                builtin: None,
            }
        } else if let Some((prog_raw, after_at)) = trimmed.split_once('@') {
            let prog_trim = prog_raw.trim();
            let full_prog_name = format!("nl{prog_trim}");
            let prog = self
                .lookup_user_program(&full_prog_name)
                .or_else(|| self.lookup_user_program(prog_trim))
                .ok_or_else(|| rc_err(199, format!("program {full_prog_name} not found")))?;
            let param_raw_names: Vec<String> = match (parameters_opt.as_deref(), nparameters_opt.as_deref()) {
                (Some(ps), Some(nps)) => {
                    let names = split_names(ps);
                    let np = nps
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid nparameters({nps})")))?;
                    if names.len() != np {
                        return Err(rc_err(
                            198,
                            "nparameters() does not match number of parameters in parameters()",
                        ));
                    }
                    names
                }
                (Some(ps), None) => split_names(ps),
                (None, Some(nps)) => {
                    let np = nps
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid nparameters({nps})")))?;
                    (1..=np).map(|i| format!("b{i}")).collect()
                }
                (None, None) => {
                    return Err(rc_err(
                        198,
                        "nl function evaluator requires parameters() or nparameters()",
                    ));
                }
            };
            if param_raw_names.is_empty() {
                return Err(rc_err(
                    198,
                    "nl function evaluator requires at least one parameter",
                ));
            }
            let (after_at_no_w, weight_spec) = split_weight_clause(after_at)?;
            let (vl, q) = split_qualifiers(&after_at_no_w)?;
            let var_tokens = split_names(&vl);
            if var_tokens.is_empty() {
                return Err(rc_err(198, "nl requires a dependent variable"));
            }
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = ds.column_index(&var_tokens[0])?;
            let depvar_name = ds.variables[depvar_col].name.clone();
            let mut rhs_canon = Vec::with_capacity(var_tokens.len().saturating_sub(1));
            let mut used_cols = Vec::new();
            for tok in var_tokens.iter().skip(1) {
                let c = ds.column_index(tok)?;
                rhs_canon.push(ds.variables[c].name.clone());
                if !used_cols.contains(&c) {
                    used_cols.push(c);
                }
            }
            if let Some(ref vopt) = variables_opt {
                for tok in split_names(vopt) {
                    let c = ds.column_index(&tok)?;
                    if !used_cols.contains(&c) {
                        used_cols.push(c);
                    }
                }
            }
            let param_names: Vec<String> = param_raw_names
                .iter()
                .map(|nm| format!("{nm}:_cons"))
                .collect();
            NlParsed::Func {
                full_prog_name,
                prog,
                depvar_col,
                depvar_name,
                rhs_canon,
                used_cols,
                qualifiers: q,
                weight_spec,
                param_raw_names,
                param_names,
            }
        } else if let Some((prog_raw, after_colon)) = trimmed.split_once(':') {
            let prog_trim = prog_raw.trim();
            let prog = format!("nl{prog_trim}");
            let (after_colon_no_w, weight_spec) = split_weight_clause(after_colon)?;
            let (vl, q) = split_qualifiers(&after_colon_no_w)?;
            let prog_low = prog_trim.to_ascii_lowercase();
            let has_user_prog = self.lookup_user_program(&prog).is_some();
            if !has_user_prog
                && matches!(
                    prog_low.as_str(),
                    "exp3" | "exp2" | "exp2a" | "log4" | "log3" | "gom4" | "gom3"
                )
            {
                let vtoks = split_names(&vl);
                if vtoks.len() != 2 {
                    return Err(rc_err(
                        198,
                        format!("nl {prog_low} requires exactly two variables (depvar indepvar)"),
                    ));
                }
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let dcol = ds.column_index(&vtoks[0])?;
                let xcol = ds.column_index(&vtoks[1])?;
                let dname = ds.variables[dcol].name.clone();
                let xname = ds.variables[xcol].name.clone();
                let (bname, eq_str) =
                    nl_builtin_equation(&prog_low, &dname, &xname).expect("matched builtin");
                NlParsed::Expr {
                    eq_str,
                    qualifiers: q,
                    weight_spec,
                    title_opt: None,
                    nl_type: "sexpprog",
                    builtin: Some((bname, xcol)),
                }
            } else {
                let call = if let Some(ref c) = q.condition {
                    format!("{prog} {} if {c}", vl.trim())
                } else {
                    format!("{prog} {}", vl.trim())
                };
                let _ = self.exec_command_line(&call, true)?;
                let eq_ret = match self.r_results.get("eq") {
                    Some(Cell::String(s)) => s.clone(),
                    _ => return Err(rc_err(198, format!("program {prog} did not return r(eq)"))),
                };
                let title_ret = match self.r_results.get("title") {
                    Some(Cell::String(s)) => Some(s.clone()),
                    _ => None,
                };
                NlParsed::Expr {
                    eq_str: eq_ret,
                    qualifiers: q,
                    weight_spec,
                    title_opt: title_ret,
                    nl_type: "sexpprog",
                    builtin: None,
                }
            }
        } else {
            return Err(rc_err(
                198,
                "nl requires a parenthesized equation, progname: varlist, or progname @ varlist",
            ));
        };

        // Shared weight resolution helper
        let resolve_sample = |interp: &Interpreter,
                              depvar_col: usize,
                              used_cols: &[usize],
                              qualifiers: &Qualifiers,
                              weight_spec: &Option<(WeightKind, String)>| -> SampleResolution {
            let ds = interp
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let w_info = if let Some((wk, ref wexpr)) = weight_spec {
                let wcol = ds.column_index(wexpr)?;
                let wname = ds.variables[wcol].name.clone();
                Some((*wk, wcol, wname))
            } else {
                None
            };
            let mask = interp.selected_mask(ds, qualifiers)?;
            let mut sample_mask = vec![false; ds.row_count()];
            let mut rows_idx = Vec::new();
            let mut y_vec = Vec::new();
            let mut raw_w = Vec::new();
            for (r, &keep) in mask.iter().enumerate() {
                if !keep {
                    continue;
                }
                let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                    continue;
                };
                if !used_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                    continue;
                }
                let wv = if let Some((_, wcol, _)) = w_info.as_ref() {
                    let Some(w) = ds.rows[r][*wcol].as_number() else {
                        continue;
                    };
                    if !(w.is_finite() && w > 0.0) {
                        continue;
                    }
                    w
                } else {
                    1.0
                };
                sample_mask[r] = true;
                rows_idx.push(r);
                y_vec.push(yv);
                raw_w.push(wv);
            }
            let n_obs = y_vec.len();
            let sum_w: f64 = raw_w.iter().sum();
            let (w_tilde, n_obs_eff, w_meta) = if let Some((wk, _, wname)) = w_info {
                let (wt_str, w_norm, neff) = match wk {
                    WeightKind::AWeight => {
                        let scale = if sum_w > 0.0 {
                            (n_obs as f64) / sum_w
                        } else {
                            1.0
                        };
                        (
                            "aweight",
                            raw_w.iter().map(|&w| w * scale).collect(),
                            n_obs,
                        )
                    }
                    WeightKind::FWeight => ("fweight", raw_w, sum_w.round() as usize),
                    WeightKind::PWeight => ("pweight", raw_w, n_obs),
                    WeightKind::IWeight => ("iweight", raw_w, n_obs),
                };
                (w_norm, neff, Some((wt_str, format!("= {wname}"))))
            } else {
                (raw_w, n_obs, None)
            };
            Ok((sample_mask, rows_idx, y_vec, w_tilde, sum_w, n_obs_eff, w_meta))
        };

        // Branch into Expr vs Func preparation
        let (
            depvar_col,
            depvar_name,
            param_names,
            theta,
            theta_check,
            const_param,
            sample_mask,
            rows_idx,
            y_vec,
            w_tilde,
            sum_w,
            n_obs_eff,
            w_meta,
            title_opt,
            nl_type,
            sexp_str,
            rhs_expanded_meta,
            funcprog_meta,
            expr_opt,
            func_ctx,
            lc_params,
        ) = match parsed {
            NlParsed::Expr {
                eq_str,
                qualifiers,
                weight_spec,
                title_opt,
                nl_type,
                builtin,
            } => {
                let (depvar, rhs_raw) = ee_split_eq(&eq_str)?;
                let rhs_expanded = ee_expand_defines(&rhs_raw, &defines);
                let (
                    depvar_col,
                    depvar_name,
                    param_names,
                    param_inits,
                    power_params,
                    log_params,
                    lc_params,
                    expr,
                ) = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let depvar_col = ds.column_index(&depvar)?;
                    let depvar_name = ds.variables[depvar_col].name.clone();
                    let mut param_names = Vec::new();
                    let mut param_inits = Vec::new();
                    let mut param_index = HashMap::new();
                    let mut lincombs = HashMap::new();
                    let mut power_params = Vec::new();
                    let mut log_params = Vec::new();
                    let expr = {
                        let mut parser = EeExprParser {
                            src: &rhs_expanded,
                            bytes: rhs_expanded.as_bytes(),
                            pos: 0,
                            dataset: ds,
                            param_names: &mut param_names,
                            param_inits: &mut param_inits,
                            param_index: &mut param_index,
                            lincombs: &mut lincombs,
                            power_params: &mut power_params,
                            log_params: &mut log_params,
                        };
                        parser.parse_expr()?
                    };
                    let mut lc_params = Vec::new();
                    for terms in lincombs.values() {
                        for &(pi, _) in terms {
                            if !lc_params.contains(&pi) {
                                lc_params.push(pi);
                            }
                        }
                    }
                    (
                        depvar_col,
                        depvar_name,
                        param_names,
                        param_inits,
                        power_params,
                        log_params,
                        lc_params,
                        expr,
                    )
                };
                let p = param_names.len();
                if p == 0 {
                    return Err(rc_err(198, "nl expression contains no parameters"));
                }
                if leave {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    for pn in &param_names {
                        let vn = nl_bare_param(pn);
                        if ds.variables.iter().any(|v| v.name == vn) {
                            return Err(rc_err(110, format!("variable {vn} already defined")));
                        }
                    }
                }
                let mut param_counts = vec![0usize; p];
                nl_count_param_occurrences(&expr, &mut param_counts);
                let mut add_params = Vec::new();
                nl_collect_additive_params(&expr, &mut add_params);
                let const_param: Option<usize> = if noconstant {
                    None
                } else {
                    add_params
                        .into_iter()
                        .find(|&idx| param_counts.get(idx).copied().unwrap_or(0) == 1)
                };
                let mut used_cols = Vec::new();
                expr.collect_var_cols(&mut used_cols);
                let (sample_mask, rows_idx, y_vec, w_tilde, sum_w, n_obs_eff, w_meta) =
                    resolve_sample(self, depvar_col, &used_cols, &qualifiers, &weight_spec)?;
                if y_vec.len() <= p {
                    return Err(rc_err(2001, "insufficient observations for nl"));
                }
                let mut theta = vec![0.0; p];
                let mut theta_check = vec![0.0; p];
                for j in 0..p {
                    if param_inits[j].is_finite() {
                        theta[j] = param_inits[j];
                        theta_check[j] = param_inits[j];
                    } else {
                        theta_check[j] = 0.0;
                        theta[j] = if log_params.contains(&j) || power_params.contains(&j) {
                            0.5
                        } else {
                            0.1
                        };
                    }
                }
                if let Some((bname, xcol)) = builtin {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let x_vec: Vec<f64> = rows_idx
                        .iter()
                        .map(|&r| ds.rows[r][xcol].as_number().unwrap_or(f64::NAN))
                        .collect();
                    if let Some(inits) = nl_builtin_initial(bname, &y_vec, &x_vec, &w_tilde) {
                        let n_init = p.min(inits.len());
                        theta[..n_init].copy_from_slice(&inits[..n_init]);
                        theta_check[..n_init].copy_from_slice(&inits[..n_init]);
                    }
                }
                nl_apply_from_opt(
                    from_opt.as_deref(),
                    &param_names,
                    &self.matrices,
                    &mut theta,
                    &mut theta_check,
                );
                (
                    depvar_col,
                    depvar_name,
                    param_names,
                    theta,
                    theta_check,
                    const_param,
                    sample_mask,
                    rows_idx,
                    y_vec,
                    w_tilde,
                    sum_w,
                    n_obs_eff,
                    w_meta,
                    title_opt,
                    nl_type,
                    Some(format!("= {}", rhs_raw.trim())),
                    Some(rhs_expanded),
                    None,
                    Some(expr),
                    None,
                    lc_params,
                )
            }
            NlParsed::Func {
                full_prog_name,
                prog,
                depvar_col,
                depvar_name,
                rhs_canon,
                used_cols,
                qualifiers,
                weight_spec,
                param_raw_names,
                param_names,
            } => {
                let p = param_names.len();
                if leave {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    for pn in &param_names {
                        let vn = nl_bare_param(pn);
                        if ds.variables.iter().any(|v| v.name == vn) {
                            return Err(rc_err(110, format!("variable {vn} already defined")));
                        }
                    }
                }
                let (sample_mask, rows_idx, y_vec, w_tilde, sum_w, n_obs_eff, w_meta) =
                    resolve_sample(self, depvar_col, &used_cols, &qualifiers, &weight_spec)?;
                if y_vec.len() <= p {
                    return Err(rc_err(2001, "insufficient observations for nl"));
                }
                let mut theta = vec![0.0; p];
                let mut theta_check = vec![0.0; p];
                nl_apply_from_opt(
                    from_opt.as_deref(),
                    &param_names,
                    &self.matrices,
                    &mut theta,
                    &mut theta_check,
                );
                let const_param: Option<usize> = if noconstant {
                    None
                } else if let Some(ref hc) = hasconstant_opt {
                    let cname = hc.trim().trim_start_matches('/');
                    param_raw_names
                        .iter()
                        .position(|nm| nm.eq_ignore_ascii_case(cname))
                } else {
                    None
                };
                (
                    depvar_col,
                    depvar_name,
                    param_names,
                    theta,
                    theta_check,
                    const_param,
                    sample_mask,
                    rows_idx,
                    y_vec,
                    w_tilde,
                    sum_w,
                    n_obs_eff,
                    w_meta,
                    None,
                    "funcprog",
                    None,
                    None,
                    Some(full_prog_name),
                    None,
                    Some((prog, rhs_canon, weight_spec, param_raw_names)),
                    Vec::new(),
                )
            }
        };
        let _ = depvar_col;
        let p = param_names.len();
        let n_obs = y_vec.len();
        let has_const = const_param.is_some();
        if matches!(w_meta.as_ref().map(|(wt, _)| *wt), Some("pweight")) && !vce_explicit {
            vce_mode = VceMode::Robust;
        }
        let sum_w_tilde: f64 = w_tilde.iter().sum();

        // Transform target if lnlsq(#) is specified
        let (y_fit, gm2): (Vec<f64>, f64) = if let Some(ks) = lnlsq_k {
            let mut yt = Vec::with_capacity(n_obs);
            for &yv in &y_vec {
                let shifted = yv - ks;
                if !(shifted > 0.0 && shifted.is_finite()) {
                    return Err(rc_err(
                        482,
                        "cannot take logarithm of nonpositive value for lnlsq()",
                    ));
                }
                yt.push(shifted.ln());
            }
            let mean_ln: f64 = yt
                .iter()
                .zip(&w_tilde)
                .map(|(&yv, &wk)| wk * yv)
                .sum::<f64>()
                / sum_w_tilde.max(1e-12);
            (yt, (2.0 * mean_ln).exp())
        } else {
            (y_vec.clone(), 1.0)
        };

        let apply_lnlsq = |raw: f64| -> f64 {
            if let Some(ks) = lnlsq_k {
                let shifted = raw - ks;
                if shifted > 0.0 && shifted.is_finite() {
                    shifted.ln()
                } else {
                    f64::NAN
                }
            } else {
                raw
            }
        };

        // For function evaluator programs, create tempvars `lhs_tmp` and `touse`
        // and clean them up (plus the `at` matrix) on every exit path.
        let (func_cleanup, func_exec_ctx) = if let Some((prog, rhs_canon, weight_spec, param_raw_names)) = func_ctx {
            let (lhs_tmp, touse, lhs_col) = {
                let ds_mut = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let lhs_tmp = nl_unique_tempvar(ds_mut, "__nl_lhs");
                let lhs_vals: Vec<Cell> = (0..ds_mut.row_count())
                    .map(|r| {
                        if sample_mask[r] {
                            ds_mut.rows[r][depvar_col].clone()
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                ds_mut.add_variable(lhs_tmp.clone(), VariableType::Double, lhs_vals)?;
                let lhs_col = ds_mut.column_index(&lhs_tmp)?;
                let touse = nl_unique_tempvar(ds_mut, "__nl_touse");
                let touse_vals: Vec<Cell> = sample_mask
                    .iter()
                    .map(|&keep| Cell::Number(if keep { 1.0 } else { 0.0 }))
                    .collect();
                ds_mut.add_variable(touse.clone(), VariableType::Double, touse_vals)?;
                (lhs_tmp, touse, lhs_col)
            };
            let at_name = "__nl_at".to_string();
            let prev_at = self.matrices.get(&at_name).cloned();
            let w_clause = weight_spec
                .as_ref()
                .map(|(wk, wvar)| {
                    let wt = match wk {
                        WeightKind::AWeight => "aw",
                        WeightKind::FWeight => "fw",
                        WeightKind::PWeight => "pw",
                        WeightKind::IWeight => "iw",
                    };
                    format!(" [{wt}={wvar}]")
                })
                .unwrap_or_default();
            let call_args = if rhs_canon.is_empty() {
                format!("{lhs_tmp} if {touse}{w_clause}, at({at_name})")
            } else {
                format!("{lhs_tmp} {} if {touse}{w_clause}, at({at_name})", rhs_canon.join(" "))
            };
            (
                Some((lhs_tmp, touse, at_name.clone(), prev_at)),
                Some((prog, lhs_col, at_name, call_args, param_raw_names)),
            )
        } else {
            (None, None)
        };

        let eval_batch = |interp: &mut Interpreter, th: &[f64]| -> Result<Vec<f64>, String> {
            if let Some(ref expr) = expr_opt {
                let ds = interp
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                Ok(rows_idx
                    .iter()
                    .map(|&r| apply_lnlsq(expr.eval(th, &ds.rows[r])))
                    .collect())
            } else if let Some((ref prog, lhs_col, ref at_name, ref call_args, ref param_raw_names)) =
                func_exec_ctx
            {
                interp.matrices.insert(
                    at_name.clone(),
                    StataMatrix {
                        rows: 1,
                        cols: p,
                        data: th.to_vec(),
                        row_names: vec!["r1".to_string()],
                        row_eqs: vec!["_".to_string()],
                        col_names: param_raw_names.clone(),
                        col_eqs: vec!["_".to_string(); p],
                    },
                );
                interp.call_user_program(prog, call_args, true)?;
                let ds = interp
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                Ok(rows_idx
                    .iter()
                    .map(|&r| apply_lnlsq(ds.rows[r][lhs_col].as_number().unwrap_or(f64::NAN)))
                    .collect())
            } else {
                unreachable!()
            }
        };

        let calc_rss_from_preds = |preds: &[f64]| -> f64 {
            let mut rss_acc = 0.0;
            for k in 0..n_obs {
                let pr = preds[k];
                if !pr.is_finite() {
                    return f64::INFINITY;
                }
                let e = y_fit[k] - pr;
                rss_acc += w_tilde[k] * e * e;
            }
            rss_acc
        };

        let compute_jac = |interp: &mut Interpreter,
                           th: &[f64],
                           base_preds: &[f64]|
         -> Result<Vec<Vec<f64>>, String> {
            let mut j_mat = vec![vec![0.0; p]; n_obs];
            let mut tp = th.to_vec();
            for j in 0..p {
                let h = 1e-6 * th[j].abs().max(1.0);
                tp[j] = th[j] + h;
                let fp = eval_batch(interp, &tp)?;
                tp[j] = th[j] - h;
                let fm = eval_batch(interp, &tp)?;
                for k in 0..n_obs {
                    let deriv = if fp[k].is_finite() && fm[k].is_finite() {
                        (fp[k] - fm[k]) / (2.0 * h)
                    } else if fp[k].is_finite() && base_preds[k].is_finite() {
                        (fp[k] - base_preds[k]) / h
                    } else if fm[k].is_finite() && base_preds[k].is_finite() {
                        (base_preds[k] - fm[k]) / h
                    } else {
                        0.0
                    };
                    j_mat[k][j] = deriv;
                }
                tp[j] = th[j];
            }
            Ok(j_mat)
        };

        let fit_res: LmCoreFit = (|| {
            // Verify equation can be evaluated at initial values (raises r(480) on div-by-zero/non-finite)
            let check_preds = eval_batch(self, &theta_check)?;
            if !check_preds.iter().all(|v| v.is_finite()) {
                return Err(rc_err(
                    480,
                    "starting values invalid or some RHS variables have missing values",
                ));
            }

            let run_lm = |interp: &mut Interpreter,
                          mut th: Vec<f64>|
             -> LmFitResult {
                let mut cur_preds = eval_batch(interp, &th)?;
                let mut rss_fit = calc_rss_from_preds(&cur_preds);
                if !rss_fit.is_finite() {
                    return Ok((th, Vec::new(), Vec::new(), f64::INFINITY, false, 0, false));
                }

                let mut lambda = 1e-3_f64;
                let mut res_vec = vec![0.0; n_obs];
                let mut jtj = vec![vec![0.0; p]; p];
                let mut jtr = vec![0.0; p];
                let mut converged = false;
                let mut ic = 0usize;
                let mut init_zero_jac = false;

                for iter in 0..max_iter {
                    ic = iter + 1;
                    for k in 0..n_obs {
                        res_vec[k] = y_fit[k] - cur_preds[k];
                    }
                    let j_mat = compute_jac(interp, &th, &cur_preds)?;
                    if iter == 0 {
                        init_zero_jac = (0..p)
                            .any(|j| j_mat.iter().all(|row| row[j].abs() <= 1e-15));
                    }
                    jtj.iter_mut().for_each(|r| r.fill(0.0));
                    jtr.fill(0.0);
                    for k in 0..n_obs {
                        let wk = w_tilde[k];
                        for a in 0..p {
                            let wja = wk * j_mat[k][a];
                            jtr[a] += wja * res_vec[k];
                            for b in 0..p {
                                jtj[a][b] += wja * j_mat[k][b];
                            }
                        }
                    }
                    let mut a_mat = jtj.clone();
                    for (i, row) in a_mat.iter_mut().enumerate() {
                        row[i] += lambda * row[i].abs().max(1.0);
                    }
                    let Ok(delta) = solve_linear_system(&a_mat, &jtr) else {
                        lambda *= 10.0;
                        continue;
                    };
                    let th_new: Vec<f64> = (0..p).map(|j| th[j] + delta[j]).collect();
                    let max_delta = delta.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                    let new_preds = eval_batch(interp, &th_new)?;
                    let rss_new = calc_rss_from_preds(&new_preds);
                    if rss_new.is_finite() && rss_new < rss_fit {
                        let rel = (rss_fit - rss_new) / rss_fit.max(1e-12);
                        th = th_new;
                        cur_preds = new_preds;
                        rss_fit = rss_new;
                        lambda = (lambda * 0.3).max(1e-12);
                        if rel < 1e-16 && max_delta < 1e-12 {
                            converged = true;
                            break;
                        }
                    } else {
                        lambda *= 5.0;
                        if lambda > 1e14 {
                            let rss_sqrt = rss_fit.max(1e-12).sqrt();
                            let ortho_max = (0..p)
                                .map(|j| jtr[j].abs() / (rss_sqrt * jtj[j][j].max(1e-12).sqrt()))
                                .fold(0.0_f64, f64::max);
                            if ortho_max < 1e-4 {
                                converged = true;
                            }
                            break;
                        }
                    }
                }

                // Final residuals & Jacobian
                for k in 0..n_obs {
                    res_vec[k] = y_fit[k] - cur_preds[k];
                }
                let j_mat = compute_jac(interp, &th, &cur_preds)?;
                Ok((th, j_mat, res_vec, rss_fit, converged, ic, init_zero_jac))
            };

            let (
                mut best_th,
                mut best_j,
                mut best_res,
                mut best_rss,
                mut best_conv,
                mut best_ic,
                init_zero_jac,
            ) = run_lm(self, theta.clone())?;
            if !best_rss.is_finite() {
                return Err(rc_err(
                    480,
                    "starting values invalid or some RHS variables have missing values",
                ));
            }
            // When linear-combination terms start at 0.0 and leave another parameter's
            // initial Jacobian column identically zero (e.g., d/db0 = 1 - exp(0) = 0),
            // LM can jump into a suboptimal local minimum on step 1.
            // Retry from nonzero linear-combination starts (0.1) and keep the lower RSS.
            if init_zero_jac && from_opt.is_none() && !lc_params.is_empty() {
                let mut alt_theta = theta.clone();
                let mut nudged = false;
                for &pi in &lc_params {
                    if alt_theta[pi] == 0.0 {
                        alt_theta[pi] = 0.1;
                        nudged = true;
                    }
                }
                if nudged {
                    if let Ok((ath, aj, ares, arss, aconv, aic, _)) = run_lm(self, alt_theta) {
                        if arss.is_finite() && arss < best_rss {
                            best_th = ath;
                            best_j = aj;
                            best_res = ares;
                            best_rss = arss;
                            best_conv = aconv;
                            best_ic = aic;
                        }
                    }
                }
            }
            Ok((best_th, best_j, best_res, best_rss, best_conv, best_ic))
        })();

        // Always clean up tempvars & `at` matrix for function evaluator programs
        if let Some((lhs_tmp, touse, at_name, prev_at)) = func_cleanup {
            if let Some(ds_mut) = self.dataset.as_mut() {
                let _ = ds_mut.drop_variable(&touse);
                let _ = ds_mut.drop_variable(&lhs_tmp);
            }
            match prev_at {
                Some(m) => {
                    self.matrices.insert(at_name, m);
                }
                None => {
                    self.matrices.remove(&at_name);
                }
            }
        }

        let (theta, j_mat, res_vec, rss_fit, converged, ic) = fit_res?;

        let mut jtj = vec![vec![0.0; p]; p];
        for k in 0..n_obs {
            let wk = w_tilde[k];
            for a in 0..p {
                let wja = wk * j_mat[k][a];
                for b in 0..p {
                    jtj[a][b] += wja * j_mat[k][b];
                }
            }
        }
        let df_r = n_obs_eff.saturating_sub(p);
        let (df_m, df_t, tss) = if has_const {
            let y_mean = y_fit
                .iter()
                .zip(&w_tilde)
                .map(|(&y, &wk)| wk * y)
                .sum::<f64>()
                / sum_w_tilde.max(1e-12);
            let tss_c: f64 = y_fit
                .iter()
                .zip(&w_tilde)
                .map(|(&y, &wk)| wk * (y - y_mean) * (y - y_mean))
                .sum::<f64>()
                * gm2;
            (p.saturating_sub(1), n_obs_eff.saturating_sub(1), tss_c)
        } else {
            let tss_u: f64 = y_fit
                .iter()
                .zip(&w_tilde)
                .map(|(&y, &wk)| wk * y * y)
                .sum::<f64>()
                * gm2;
            (p, n_obs_eff, tss_u)
        };
        let rss = rss_fit * gm2;
        let mse_cov = rss_fit / df_r.max(1) as f64;
        let msr = rss / df_r.max(1) as f64;
        let rmse = msr.sqrt();
        let inv_jtj = ee_safe_invert_pos(&jtj);
        let vcov: Vec<Vec<f64>> = match vce_mode {
            VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
                let mut meat = vec![vec![0.0; p]; p];
                let dof_scale = (n_obs_eff as f64) / (df_r.max(1) as f64);
                for k in 0..n_obs {
                    let wk = w_tilde[k];
                    let e = res_vec[k];
                    let w = match vce_mode {
                        VceMode::Robust => dof_scale * wk * wk * e * e,
                        VceMode::Hc2 | VceMode::Hc3 => {
                            let mut hii = 0.0;
                            for a in 0..p {
                                let ja = j_mat[k][a];
                                for b in 0..p {
                                    hii += ja * inv_jtj[a][b] * j_mat[k][b];
                                }
                            }
                            let one_minus_h = (1.0 - wk * hii).max(1e-12);
                            if matches!(vce_mode, VceMode::Hc2) {
                                (wk * wk * e * e) / one_minus_h
                            } else {
                                (wk * wk * e * e) / (one_minus_h * one_minus_h)
                            }
                        }
                        _ => unreachable!(),
                    };
                    for a in 0..p {
                        let wja = w * j_mat[k][a];
                        for b in 0..p {
                            meat[a][b] += wja * j_mat[k][b];
                        }
                    }
                }
                sandwich_matrix(&inv_jtj, &meat, 1.0)
            }
            _ => inv_jtj
                .iter()
                .map(|r| r.iter().map(|&v| v * mse_cov).collect())
                .collect(),
        };
        let ses = ee_diag_sqrt(&vcov);
        let (vce_str, vcetype_opt) = match vce_mode {
            VceMode::Robust => ("robust", Some("Robust")),
            VceMode::Hc2 => ("hc2", Some("HC2")),
            VceMode::Hc3 => ("hc3", Some("HC3")),
            _ => ("ols", None),
        };

        let mss = (tss - rss).max(0.0);
        let mms = if df_m > 0 { mss / df_m as f64 } else { 0.0 };
        let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
        let r2_a = if df_r > 0 && df_t > 0 && tss > 0.0 {
            1.0 - (rss / df_r as f64) / (tss / df_t as f64)
        } else {
            r2
        };
        let sigma2_mle = rss / n_obs_eff as f64;
        let dev = if sigma2_mle > 0.0 {
            (n_obs_eff as f64) * (1.0 + (2.0 * std::f64::consts::PI * sigma2_mle).ln())
        } else {
            f64::NAN
        };
        let ll = if dev.is_finite() { -0.5 * dev } else { f64::NAN };

        let final_title = title_opt_arg.or(title_opt);
        if !quiet {
            if let Some(ref t) = final_title {
                println!("{t}");
            }
            if let Some(ref t2) = title2_opt {
                println!("{t2}");
            }
            let obs_s = coef_table::fmt_int_commas(n_obs_eff);
            println!("      Source |       SS           df       MS");
            println!(
                "-------------+----------------------------------   Number of obs   = {:>9}",
                obs_s
            );
            println!(
                "       Model | {:>12} {:>5} {:>12}   R-squared       = {:>9.4}",
                coef_table::fmt_g(mss, 10),
                df_m,
                coef_table::fmt_g(mms, 11),
                r2
            );
            println!(
                "    Residual | {:>12} {:>5} {:>12}   Adj R-squared   = {:>9.4}",
                coef_table::fmt_g(rss, 10),
                df_r,
                coef_table::fmt_g(msr, 11),
                r2_a
            );
            println!(
                "-------------+----------------------------------   Root MSE        = {:>9}",
                coef_table::fmt_g(rmse, 9)
            );
            println!(
                "       Total | {:>12} {:>5} {:>12}   Res. dev.       = {:>9}",
                coef_table::fmt_g(tss, 10),
                df_t,
                coef_table::fmt_g(tss / df_t.max(1) as f64, 11),
                coef_table::fmt_g(dev, 9)
            );
            let tcrit = t_inv_two_sided(1.0 - level / 100.0, df_r.max(1) as f64);
            let lvl_txt = ee_fmt_level(level);
            println!("{}", "-".repeat(78));
            if let Some(vt) = vcetype_opt {
                println!("{:>12} | {:>11} {:>10}", "", "", vt);
            }
            println!(
                "{depvar_name:>12} | {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                "Coefficient",
                if vcetype_opt.is_some() {
                    "std. err."
                } else {
                    "Std. err."
                },
                "t",
                "P>|t|"
            );
            println!("{}", "-".repeat(78));
            for i in 0..p {
                let lbl = if let Some((eq, cn)) = param_names[i].split_once(':') {
                    if cn == "_cons" {
                        format!("/{eq}")
                    } else {
                        param_names[i].clone()
                    }
                } else {
                    param_names[i].clone()
                };
                let b = theta[i];
                let se = ses[i];
                let t = if se > 0.0 { b / se } else { 0.0 };
                let pv = t_two_sided_p(t.abs(), df_r.max(1) as f64);
                println!(
                    "{lbl:>12} | {} {} {:>7.2} {:>8.3}   {} {}",
                    ee_fmt_num_col(b, 11),
                    ee_fmt_num_col(se, 10),
                    t,
                    pv,
                    ee_fmt_num_col(b - tcrit * se, 10),
                    ee_fmt_num_col(b + tcrit * se, 10)
                );
            }
            println!("{}", "-".repeat(78));
            if let Some(ci) = const_param {
                let const_lbl = param_names[ci]
                    .split_once(':')
                    .map(|(eq, cn)| if cn == "_cons" { eq } else { &param_names[ci] })
                    .unwrap_or(&param_names[ci]);
                println!(
                    "Note: Parameter {const_lbl} is used as a constant term during estimation."
                );
            }
        }

        let bare_params: Vec<String> = param_names.iter().map(|nm| nl_bare_param(nm)).collect();
        let mut expr_names: Vec<String> = defines.keys().cloned().collect();
        expr_names.sort();
        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("nl".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("nl {rest}")));
        eres.insert("depvar".to_string(), Cell::String(depvar_name.clone()));
        eres.insert("type".to_string(), Cell::String(nl_type.to_string()));
        eres.insert("N".to_string(), Cell::Number(n_obs_eff as f64));
        eres.insert("sum_w".to_string(), Cell::Number(sum_w));
        if let Some((wt, we)) = w_meta {
            eres.insert("wtype".to_string(), Cell::String(wt.to_string()));
            eres.insert("wexp".to_string(), Cell::String(we));
        }
        eres.insert("ic".to_string(), Cell::Number(ic as f64));
        eres.insert("k".to_string(), Cell::Number(p as f64));
        eres.insert("k_eq_model".to_string(), Cell::Number(0.0));
        eres.insert("df_m".to_string(), Cell::Number(df_m as f64));
        eres.insert("df_r".to_string(), Cell::Number(df_r as f64));
        eres.insert("df_t".to_string(), Cell::Number(df_t as f64));
        eres.insert("rss".to_string(), Cell::Number(rss));
        eres.insert("mss".to_string(), Cell::Number(mss));
        eres.insert("tss".to_string(), Cell::Number(tss));
        eres.insert("mms".to_string(), Cell::Number(mms));
        eres.insert("msr".to_string(), Cell::Number(msr));
        eres.insert("r2".to_string(), Cell::Number(r2));
        eres.insert("r2_a".to_string(), Cell::Number(r2_a));
        eres.insert("rmse".to_string(), Cell::Number(rmse));
        eres.insert("dev".to_string(), Cell::Number(dev));
        if ll.is_finite() {
            eres.insert("ll".to_string(), Cell::Number(ll));
        }
        eres.insert(
            "converged".to_string(),
            Cell::Number(if converged { 1.0 } else { 0.0 }),
        );
        eres.insert(
            "cons_j".to_string(),
            Cell::Number(const_param.map(|i| (i + 1) as f64).unwrap_or(0.0)),
        );
        eres.insert(
            "log_t".to_string(),
            Cell::Number(if lnlsq_k.is_some() { 1.0 } else { 0.0 }),
        );
        eres.insert("gm_2".to_string(), Cell::Number(gm2));
        if let Some(ks) = lnlsq_k {
            eres.insert("lnlsq".to_string(), Cell::Number(ks));
        }
        eres.insert("params".to_string(), Cell::String(bare_params.join(" ")));
        eres.insert("expressions".to_string(), Cell::String(expr_names.join(" ")));
        if let Some(sexp) = sexp_str {
            eres.insert("sexp".to_string(), Cell::String(sexp));
        }
        if let Some(rhs_exp) = rhs_expanded_meta {
            eres.insert("nl_rhs".to_string(), Cell::String(rhs_exp));
        }
        if let Some(fp) = funcprog_meta {
            eres.insert("funcprog".to_string(), Cell::String(fp));
        }
        eres.insert("nl_params".to_string(), Cell::String(param_names.join(" ")));
        eres.insert("vce".to_string(), Cell::String(vce_str.to_string()));
        if let Some(vt) = vcetype_opt {
            eres.insert("vcetype".to_string(), Cell::String(vt.to_string()));
        }
        if leave {
            if let Some(ds_mut) = self.dataset.as_mut() {
                let nrows = ds_mut.row_count();
                for (j, vn) in bare_params.iter().enumerate() {
                    let mut col = vec![Cell::Missing; nrows];
                    for (k, &r) in rows_idx.iter().enumerate() {
                        let dv = j_mat[k][j];
                        if dv.is_finite() {
                            col[r] = Cell::Number(dv);
                        }
                    }
                    ds_mut.variables.push(VariableMeta {
                        name: vn.clone(),
                        storage_type: VariableType::Double,
                        format: "%9.0g".to_string(),
                        value_label: String::new(),
                        label: format!("d({depvar_name})/d({vn})"),
                    });
                    for (r, val) in col.into_iter().enumerate() {
                        ds_mut.rows[r].push(val);
                    }
                }
            }
        }
        ee_commit_eclass_only(
            self,
            &param_names,
            &theta,
            &vcov,
            sample_mask,
            Some(df_r as f64),
            eres,
            Vec::new(),
        );
        if (level - self.level).abs() > 1e-12 {
            let rt = ee_build_r_table_custom(&param_names, &theta, &ses, Some(df_r as f64), level);
            self.r_matrices.insert("table".to_string(), rt);
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 16. nlsur (Nonlinear seemingly unrelated regression, IFGNLS / FGNLS)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_nlsur(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("nlsur", options);
        let ifgnls = opts.flag(&["ifgnls"]);
        let _fgnls = opts.flag(&["fgnls"]);
        let nls_only = opts.flag(&["nls"]);
        let noconstants = opts.flag(&["noconstants", "noconstant"]);
        let coeflegend = opts.flag(&["coeflegend"]);
        let hasconstants_opt = opts.value(&["hasconstants", "hasconstant"]);
        let nequations_opt = opts.value(&["nequations", "neq"]);
        let parameters_opt = opts.value(&["parameters", "params", "param"]);
        let nparameters_opt = opts.value(&["nparameters", "nparams", "nparam"]);
        let initial_opt = opts.value(&["initial", "init"]);
        let title_opt = opts.value(&["title"]).map(|s| strip_quotes(s.trim()).to_string());
        let title2_opt = opts.value(&["title2"]).map(|s| strip_quotes(s.trim()).to_string());
        opts.accept_flag(&["nolog", "nocnsreport"]);
        opts.accept_value(&[
            "level", "l", "iterate", "iter", "ifgnlsiterate", "ifgnlseps", "eps", "delta",
            "variables", "vars",
        ]);
        opts.finish()?;

        let main_trimmed = main.trim();
        let has_const_list: Option<Vec<Option<String>>> = hasconstants_opt.map(|s| {
            split_names(&s)
                .into_iter()
                .map(|t| if t == "." { None } else { Some(t) })
                .collect()
        });
        let init_opt_clone = initial_opt.clone();

        // Dispatch between:
        //   (3) Function evaluator program: `nlsur prog @ varlist [if] [in] [, nequations(#) parameters(...) ...]`
        //   (2) Programmed sexp:            `nlsur prog : varlist [if] [in] [, options]`
        //   (1) Interactive equations:      `nlsur (y1 = ...) (y2 = ...) [if] [in] [, options]`
        if !main_trimmed.starts_with('(') {
            let (first_tok, after_first) = split_word(main_trimmed);
            let after_t = after_first.trim();
            if let Some(rest_at) = after_t.strip_prefix('@') {
                return self.exec_nlsur_func(
                    first_tok,
                    rest_at.trim(),
                    rest,
                    quiet,
                    ifgnls,
                    nls_only,
                    noconstants,
                    coeflegend,
                    nequations_opt,
                    parameters_opt,
                    nparameters_opt,
                    has_const_list,
                    init_opt_clone,
                    title_opt,
                    title2_opt,
                );
            }
            if first_tok.ends_with(':') || after_t.starts_with(':') {
                let (prog_name, after_colon) = if let Some(pn) = first_tok.strip_suffix(':') {
                    (pn.trim().to_string(), after_t.to_string())
                } else {
                    (first_tok.trim().to_string(), after_t.strip_prefix(':').unwrap_or("").trim().to_string())
                };
                let full_name = format!("nlsur{prog_name}");
                let prog = self
                    .lookup_user_program(&full_name)
                    .or_else(|| self.lookup_user_program(&prog_name))
                    .ok_or_else(|| rc_err(199, format!("program {full_name} not found")))?;
                self.call_user_program(&prog, &after_colon, true)?;
                let n_eq = match self.r_results.get("n_eq") {
                    Some(Cell::Number(n)) => *n as usize,
                    Some(Cell::String(s)) => s.trim().parse::<usize>().unwrap_or(0),
                    _ => 0,
                };
                if n_eq == 0 {
                    return Err(rc_err(198, format!("program {full_name} did not return r(n_eq)")));
                }
                let mut prog_eqs = Vec::with_capacity(n_eq);
                for k in 1..=n_eq {
                    let key = format!("eq_{k}");
                    let eq_str = match self.r_results.get(&key) {
                        Some(Cell::String(s)) => s.trim().to_string(),
                        _ => return Err(rc_err(198, format!("program {full_name} did not return r({key})"))),
                    };
                    prog_eqs.push(eq_str);
                }
                let prog_title = match self.r_results.get("title") {
                    Some(Cell::String(s)) if !s.trim().is_empty() => Some(s.trim().to_string()),
                    _ => None,
                };
                let (_, qualifiers) = split_qualifiers(&after_colon)?;
                return self.exec_nlsur_sexp(
                    &prog_eqs,
                    qualifiers,
                    rest,
                    quiet,
                    ifgnls,
                    nls_only,
                    noconstants,
                    coeflegend,
                    has_const_list,
                    init_opt_clone,
                    title_opt.or(prog_title),
                    title2_opt,
                );
            }
        }

        let (eqs_part, qualifiers) = split_qualifiers(main_trimmed)?;
        let raw_eqs = split_parenthesized_exprs(eqs_part.trim())?;
        if raw_eqs.is_empty() {
            return Err(rc_err(198, "nlsur requires at least one parenthesized equation"));
        }
        self.exec_nlsur_sexp(
            &raw_eqs,
            qualifiers,
            rest,
            quiet,
            ifgnls,
            nls_only,
            noconstants,
            coeflegend,
            has_const_list,
            init_opt_clone,
            title_opt,
            title2_opt,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn exec_nlsur_sexp(
        &mut self,
        raw_eqs: &[String],
        qualifiers: Qualifiers,
        rest: &str,
        quiet: bool,
        ifgnls: bool,
        nls_only: bool,
        noconstants: bool,
        coeflegend: bool,
        has_const_list: Option<Vec<Option<String>>>,
        initial_opt: Option<String>,
        title_opt: Option<String>,
        title2_opt: Option<String>,
    ) -> Result<(), String> {
        let m_eq = raw_eqs.len();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        let mut param_names = Vec::new();
        let mut param_inits = Vec::new();
        let mut param_index = HashMap::new();
        let mut lincombs = HashMap::new();
        let mut power_params = Vec::new();
        let mut log_params = Vec::new();
        let mut dep_cols = Vec::with_capacity(m_eq);
        let mut dep_names = Vec::with_capacity(m_eq);
        let mut exprs = Vec::with_capacity(m_eq);
        let mut used_cols = Vec::new();

        for eq_s in raw_eqs {
            let (dv, rhs) = ee_split_eq(eq_s)?;
            let dc = ds.column_index(&dv)?;
            dep_cols.push(dc);
            dep_names.push(ds.variables[dc].name.clone());
            if !used_cols.contains(&dc) {
                used_cols.push(dc);
            }
            let ex = {
                let mut parser = EeExprParser {
                    src: &rhs,
                    bytes: rhs.as_bytes(),
                    pos: 0,
                    dataset: ds,
                    param_names: &mut param_names,
                    param_inits: &mut param_inits,
                    param_index: &mut param_index,
                    lincombs: &mut lincombs,
                    power_params: &mut power_params,
                    log_params: &mut log_params,
                };
                parser.parse_expr()?
            };
            ex.collect_var_cols(&mut used_cols);
            exprs.push(ex);
        }
        let p = param_names.len();
        if p == 0 {
            return Err(rc_err(198, "nlsur equations contain no parameters"));
        }

        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut sample_mask = vec![false; ds.row_count()];
        let mut rows_idx = Vec::new();
        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            if !used_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                continue;
            }
            sample_mask[r] = true;
            rows_idx.push(r);
        }
        let n_obs = rows_idx.len();
        if n_obs < 2 {
            return Err(rc_err(2000, "no observations"));
        }

        let mut theta = vec![0.0; p];
        for j in 0..p {
            if param_inits[j].is_finite() {
                theta[j] = param_inits[j];
            } else if power_params.contains(&j) {
                theta[j] = 1.0;
            } else {
                theta[j] = 0.5;
            }
        }
        self.ee_apply_nlsur_initial(initial_opt.as_deref(), &param_names, &mut theta)?;

        // Pre-store observed Y
        let y_mat: Vec<Vec<f64>> = (0..n_obs)
            .map(|k| {
                let r = rows_idx[k];
                (0..m_eq)
                    .map(|e| ds.rows[r][dep_cols[e]].as_number().unwrap())
                    .collect()
            })
            .collect();

        // Start with Sigma_inv = I_M
        let mut sigma_inv = vec![vec![0.0; m_eq]; m_eq];
        for (e, row) in sigma_inv.iter_mut().enumerate() {
            row[e] = 1.0;
        }

        let outer_iters = if nls_only {
            1
        } else if ifgnls {
            80
        } else {
            2
        };
        let mut final_h = vec![vec![0.0; p]; p];

        for outer in 0..outer_iters {
            let prev_th = theta.clone();
            let obj_fn = |th: &[f64]| -> f64 {
                let mut s = 0.0;
                let mut res = vec![0.0; m_eq];
                for k in 0..n_obs {
                    let r = rows_idx[k];
                    for e in 0..m_eq {
                        let pv = exprs[e].eval(th, &ds.rows[r]);
                        if !pv.is_finite() {
                            return f64::INFINITY;
                        }
                        res[e] = y_mat[k][e] - pv;
                    }
                    for a in 0..m_eq {
                        for b in 0..m_eq {
                            s += res[a] * sigma_inv[a][b] * res[b];
                        }
                    }
                }
                s
            };
            let mut cur_obj = obj_fn(&theta);
            let mut lambda = 1e-3_f64;
            for _ in 0..100 {
                let mut h = vec![vec![0.0; p]; p];
                let mut g = vec![0.0; p];
                let mut j_i = vec![vec![0.0; p]; m_eq];
                let mut r_i = vec![0.0; m_eq];
                let mut sr = vec![0.0; m_eq];
                let mut sj = vec![0.0; m_eq];
                for k in 0..n_obs {
                    let r = rows_idx[k];
                    for e in 0..m_eq {
                        r_i[e] = y_mat[k][e] - exprs[e].eval(&theta, &ds.rows[r]);
                    }
                    let mut tp = theta.clone();
                    for j in 0..p {
                        let step = 1e-6 * theta[j].abs().max(1.0);
                        tp[j] = theta[j] + step;
                        let fp: Vec<f64> = (0..m_eq).map(|e| exprs[e].eval(&tp, &ds.rows[r])).collect();
                        tp[j] = theta[j] - step;
                        for e in 0..m_eq {
                            let fm = exprs[e].eval(&tp, &ds.rows[r]);
                            j_i[e][j] = (fp[e] - fm) / (2.0 * step);
                        }
                        tp[j] = theta[j];
                    }
                    for a in 0..m_eq {
                        sr[a] = (0..m_eq).map(|b| sigma_inv[a][b] * r_i[b]).sum();
                    }
                    for j in 0..p {
                        g[j] += (0..m_eq).map(|a| j_i[a][j] * sr[a]).sum::<f64>();
                        for a in 0..m_eq {
                            sj[a] = (0..m_eq).map(|b| sigma_inv[a][b] * j_i[b][j]).sum();
                        }
                        for j2 in 0..p {
                            h[j][j2] += (0..m_eq).map(|a| j_i[a][j2] * sj[a]).sum::<f64>();
                        }
                    }
                }
                final_h = h.clone();
                let mut ah = h;
                for (i, row) in ah.iter_mut().enumerate() {
                    row[i] += lambda * row[i].abs().max(1.0);
                }
                let Ok(delta) = solve_linear_system(&ah, &g) else {
                    lambda *= 10.0;
                    continue;
                };
                let max_delta = delta.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                let th_new: Vec<f64> = (0..p).map(|j| theta[j] + delta[j]).collect();
                let new_obj = obj_fn(&th_new);
                if new_obj.is_finite() && new_obj < cur_obj {
                    let rel = (cur_obj - new_obj) / cur_obj.max(1e-12);
                    theta = th_new;
                    cur_obj = new_obj;
                    lambda = (lambda * 0.3).max(1e-12);
                    if rel < 1e-13 && max_delta < 1e-10 {
                        break;
                    }
                } else {
                    lambda *= 5.0;
                    if lambda > 1e14 {
                        break;
                    }
                }
            }

            // Update Sigma = (1/N) sum r_i r_i'
            let mut sigma = vec![vec![0.0; m_eq]; m_eq];
            for k in 0..n_obs {
                let r = rows_idx[k];
                let res: Vec<f64> = (0..m_eq)
                    .map(|e| y_mat[k][e] - exprs[e].eval(&theta, &ds.rows[r]))
                    .collect();
                for a in 0..m_eq {
                    for b in 0..m_eq {
                        sigma[a][b] += res[a] * res[b] / n_obs as f64;
                    }
                }
            }
            if outer + 1 < outer_iters {
                sigma_inv = ee_safe_invert_pos(&sigma);
                let max_chg = (0..p)
                    .map(|j| (theta[j] - prev_th[j]).abs())
                    .fold(0.0_f64, f64::max);
                if outer >= 1 && max_chg < 1e-10 {
                    break;
                }
            }
        }

        // Recompute final information matrix H with converged Sigma_inv
        final_h.iter_mut().for_each(|r| r.fill(0.0));
        for &r in rows_idx.iter().take(n_obs) {
            let mut j_i = vec![vec![0.0; p]; m_eq];
            let mut tp = theta.clone();
            for j in 0..p {
                let step = 1e-6 * theta[j].abs().max(1.0);
                tp[j] = theta[j] + step;
                let fp: Vec<f64> = (0..m_eq).map(|e| exprs[e].eval(&tp, &ds.rows[r])).collect();
                tp[j] = theta[j] - step;
                for e in 0..m_eq {
                    j_i[e][j] = (fp[e] - exprs[e].eval(&tp, &ds.rows[r])) / (2.0 * step);
                }
                tp[j] = theta[j];
            }
            for j in 0..p {
                for j2 in 0..p {
                    let mut s = 0.0;
                    for a in 0..m_eq {
                        for b in 0..m_eq {
                            s += j_i[a][j] * sigma_inv[a][b] * j_i[b][j2];
                        }
                    }
                    final_h[j][j2] += s;
                }
            }
        }
        let vcov = ee_safe_invert_pos(&final_h);
        let ses = ee_diag_sqrt(&vcov);

        // Compute per-equation stats and detect constant parameters
        let mut eq_rss = vec![0.0; m_eq];
        let mut eq_parms = vec![Some(0usize); m_eq];
        let mut eq_consts: Vec<Option<String>> = vec![None; m_eq];
        for e in 0..m_eq {
            eq_rss[e] = (0..n_obs)
                .map(|k| {
                    let d = y_mat[k][e] - exprs[e].eval(&theta, &ds.rows[rows_idx[k]]);
                    d * d
                })
                .sum();
            let mut eq_params = Vec::new();
            fn collect_params(e: &EeExpr, out: &mut Vec<usize>) {
                match e {
                    EeExpr::Param(i) => {
                        if !out.contains(i) {
                            out.push(*i);
                        }
                    }
                    EeExpr::LinComb(ts) => {
                        for (pi, _) in ts {
                            if !out.contains(pi) {
                                out.push(*pi);
                            }
                        }
                    }
                    EeExpr::Neg(x) => collect_params(x, out),
                    EeExpr::BinOp(_, l, r) => {
                        collect_params(l, out);
                        collect_params(r, out);
                    }
                    EeExpr::Func(_, args) => {
                        for a in args {
                            collect_params(a, out);
                        }
                    }
                    _ => {}
                }
            }
            collect_params(&exprs[e], &mut eq_params);
            eq_parms[e] = Some(eq_params.len());
            eq_consts[e] = if noconstants {
                None
            } else if let Some(ref hc) = has_const_list {
                hc.get(e).cloned().flatten()
            } else {
                ee_find_const_param(&exprs[e], &param_names)
            };
        }

        if !quiet {
            self.ee_print_nlsur_output(
                nls_only,
                n_obs,
                &dep_names,
                &y_mat,
                &eq_rss,
                &eq_parms,
                &eq_consts,
                &param_names,
                &theta,
                &ses,
                title_opt.as_deref(),
                title2_opt.as_deref(),
                coeflegend,
            );
        }

        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("nlsur".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("nlsur {rest}")));
        eres.insert("depvar".to_string(), Cell::String(dep_names.join(" ")));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("k_eq".to_string(), Cell::Number(m_eq as f64));
        eres.insert(
            "method".to_string(),
            Cell::String(
                if nls_only {
                    "nls"
                } else if ifgnls {
                    "ifgnls"
                } else {
                    "fgnls"
                }
                .to_string(),
            ),
        );
        ee_commit_eclass_only(self, &param_names, &theta, &vcov, sample_mask, None, eres, Vec::new());
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn exec_nlsur_func(
        &mut self,
        prog_name: &str,
        after_at: &str,
        rest: &str,
        quiet: bool,
        ifgnls: bool,
        nls_only: bool,
        noconstants: bool,
        coeflegend: bool,
        nequations_opt: Option<String>,
        parameters_opt: Option<String>,
        nparameters_opt: Option<String>,
        has_const_list: Option<Vec<Option<String>>>,
        initial_opt: Option<String>,
        title_opt: Option<String>,
        title2_opt: Option<String>,
    ) -> Result<(), String> {
        let full_name = format!("nlsur{prog_name}");
        let prog = self
            .lookup_user_program(&full_name)
            .or_else(|| self.lookup_user_program(prog_name))
            .ok_or_else(|| rc_err(199, format!("program {full_name} not found")))?;
        let m_eq: usize = nequations_opt
            .as_deref()
            .and_then(|s| s.trim().parse::<usize>().ok())
            .filter(|&v| v > 0)
            .ok_or_else(|| rc_err(198, "nlsur function evaluator requires nequations(#)"))?;
        let param_raw_names: Vec<String> = if let Some(ps) = parameters_opt {
            split_names(&ps)
        } else if let Some(nps) = nparameters_opt {
            let np = nps
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid nparameters({nps})")))?;
            (1..=np).map(|i| format!("b{i}")).collect()
        } else {
            return Err(rc_err(198, "nlsur function evaluator requires parameters() or nparameters()"));
        };
        let p = param_raw_names.len();
        if p == 0 {
            return Err(rc_err(198, "nlsur function evaluator requires at least one parameter"));
        }
        let param_names: Vec<String> = param_raw_names.iter().map(|nm| format!("{nm}:_cons")).collect();

        let (varlist_str, qualifiers) = split_qualifiers(after_at)?;
        let var_tokens = split_names(&varlist_str);
        if var_tokens.len() < m_eq {
            return Err(rc_err(198, format!("nlsur requires at least {m_eq} dependent variables")));
        }

        let (dep_cols, dep_names, all_cols, sample_mask, rows_idx, y_mat, saved_y, saved_types) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mut dcols = Vec::with_capacity(m_eq);
            let mut dnames = Vec::with_capacity(m_eq);
            for tok in var_tokens.iter().take(m_eq) {
                let c = ds.column_index(tok)?;
                dcols.push(c);
                dnames.push(ds.variables[c].name.clone());
            }
            let mut acols = Vec::new();
            for tok in &var_tokens {
                let c = ds.column_index(tok)?;
                if !acols.contains(&c) {
                    acols.push(c);
                }
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut smask = vec![false; ds.row_count()];
            let mut ridx = Vec::new();
            for (r, &keep) in mask.iter().enumerate() {
                if keep && acols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                    smask[r] = true;
                    ridx.push(r);
                }
            }
            let n_obs = ridx.len();
            if n_obs < 2 {
                return Err(rc_err(2000, "no observations"));
            }
            let y_mat: Vec<Vec<f64>> = (0..n_obs)
                .map(|k| {
                    let r = ridx[k];
                    (0..m_eq).map(|e| ds.rows[r][dcols[e]].as_number().unwrap()).collect()
                })
                .collect();
            let saved_y: Vec<Vec<Cell>> = (0..m_eq)
                .map(|e| (0..ds.row_count()).map(|r| ds.rows[r][dcols[e]].clone()).collect())
                .collect();
            let saved_types: Vec<VariableType> = (0..m_eq)
                .map(|e| ds.variables[dcols[e]].storage_type)
                .collect();
            (dcols, dnames, acols, smask, ridx, y_mat, saved_y, saved_types)
        };
        let _ = all_cols;
        let n_obs = rows_idx.len();

        let mut theta = vec![0.0; p];
        self.ee_apply_nlsur_initial(initial_opt.as_deref(), &param_names, &mut theta)?;

        // Match Stata's internal double tempvar copies so `replace` inside the
        // evaluator program does not truncate `float` depvars to f32 (which
        // corrupts finite-difference Jacobians and stalls LM convergence).
        if let Some(ds_mut) = self.dataset.as_mut() {
            for &dc in &dep_cols {
                ds_mut.variables[dc].storage_type = VariableType::Double;
            }
        }

        let at_name = "__nlsur_at";
        let prev_at = self.matrices.get(at_name).cloned();
        let call_args = format!("{after_at}, at({at_name})");

        let eval_res: NlsurEval = (|| {
            let eval_preds = |interp: &mut Interpreter, th: &[f64]| -> Result<Vec<Vec<f64>>, String> {
                interp.matrices.insert(
                    at_name.to_string(),
                    StataMatrix {
                        rows: 1,
                        cols: p,
                        data: th.to_vec(),
                        row_names: vec!["r1".to_string()],
                        row_eqs: vec!["_".to_string()],
                        col_names: param_raw_names.clone(),
                        col_eqs: vec!["_".to_string(); p],
                    },
                );
                interp.call_user_program(&prog, &call_args, true)?;
                let ds = interp
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut preds = Vec::with_capacity(n_obs);
                for &r in &rows_idx {
                    let mut row_p = Vec::with_capacity(m_eq);
                    for &dc in &dep_cols {
                        row_p.push(ds.rows[r][dc].as_number().unwrap_or(f64::NAN));
                    }
                    preds.push(row_p);
                }
                Ok(preds)
            };

            let compute_jac = |interp: &mut Interpreter,
                               th: &[f64],
                               base_preds: Option<&[Vec<f64>]>,
                               central: bool|
             -> Result<Vec<f64>, String> {
                let mut j_flat = vec![0.0_f64; n_obs * m_eq * p];
                let mut tp = th.to_vec();
                let rel_step = if central { 1e-6 } else { 1e-7 };
                for j in 0..p {
                    let step = rel_step * th[j].abs().max(1.0);
                    tp[j] = th[j] + step;
                    let fp = eval_preds(interp, &tp)?;
                    if central {
                        tp[j] = th[j] - step;
                        let fm = eval_preds(interp, &tp)?;
                        let inv_2s = 1.0 / (2.0 * step);
                        for k in 0..n_obs {
                            let row_off = k * m_eq * p;
                            for e in 0..m_eq {
                                j_flat[row_off + e * p + j] = (fp[k][e] - fm[k][e]) * inv_2s;
                            }
                        }
                    } else if let Some(fb) = base_preds {
                        let inv_s = 1.0 / step;
                        for k in 0..n_obs {
                            let row_off = k * m_eq * p;
                            for e in 0..m_eq {
                                j_flat[row_off + e * p + j] = (fp[k][e] - fb[k][e]) * inv_s;
                            }
                        }
                    }
                    tp[j] = th[j];
                }
                Ok(j_flat)
            };

            let build_normal_eqs = |preds: &[Vec<f64>], j_flat: &[f64], si: &[Vec<f64>]| {
                let mut h = vec![vec![0.0; p]; p];
                let mut g = vec![0.0; p];
                let mut r_i = vec![0.0; m_eq];
                let mut sr = vec![0.0; m_eq];
                let mut sj = vec![0.0; m_eq];
                for k in 0..n_obs {
                    let row_off = k * m_eq * p;
                    for e in 0..m_eq {
                        r_i[e] = y_mat[k][e] - preds[k][e];
                    }
                    for a in 0..m_eq {
                        sr[a] = (0..m_eq).map(|b| si[a][b] * r_i[b]).sum();
                    }
                    for j in 0..p {
                        let mut gj = 0.0;
                        for a in 0..m_eq {
                            gj += j_flat[row_off + a * p + j] * sr[a];
                            let mut sja = 0.0;
                            for b in 0..m_eq {
                                sja += si[a][b] * j_flat[row_off + b * p + j];
                            }
                            sj[a] = sja;
                        }
                        g[j] += gj;
                        for j2 in j..p {
                            let mut s = 0.0;
                            for a in 0..m_eq {
                                s += j_flat[row_off + a * p + j2] * sj[a];
                            }
                            h[j][j2] += s;
                        }
                    }
                }
                symmetrize_from_upper(&mut h);
                (h, g)
            };

            let mut sigma_inv = vec![vec![0.0; m_eq]; m_eq];
            for (e, row) in sigma_inv.iter_mut().enumerate() {
                row[e] = 1.0;
            }
            let outer_iters = if nls_only {
                1
            } else if ifgnls {
                80
            } else {
                2
            };
            let mut th = theta.clone();

            let weighted_rss = |preds: &[Vec<f64>], si: &[Vec<f64>]| -> f64 {
                let mut s = 0.0;
                for k in 0..n_obs {
                    let mut res = vec![0.0; m_eq];
                    for e in 0..m_eq {
                        if !preds[k][e].is_finite() {
                            return f64::INFINITY;
                        }
                        res[e] = y_mat[k][e] - preds[k][e];
                    }
                    for a in 0..m_eq {
                        for b in 0..m_eq {
                            s += res[a] * si[a][b] * res[b];
                        }
                    }
                }
                s
            };

            let mut cur_preds = eval_preds(self, &th)?;
            let mut cached_jac: Option<(Vec<f64>, Vec<f64>)> = None;

            for outer in 0..outer_iters {
                let prev_th = th.clone();
                let mut cur_obj = weighted_rss(&cur_preds, &sigma_inv);
                let mut lambda = 1e-4_f64;
                let mut h = vec![vec![0.0; p]; p];
                let mut g = vec![0.0; p];
                // Reuse Jacobian when entering a new outer iteration at the same `th`
                let mut need_normal_eqs = true;
                let mut need_jac = match &cached_jac {
                    Some((jth, _)) => jth != &th,
                    None => true,
                };
                for _ in 0..60 {
                    if need_jac {
                        let j_flat = compute_jac(self, &th, Some(&cur_preds), false)?;
                        cached_jac = Some((th.clone(), j_flat));
                        need_jac = false;
                        need_normal_eqs = true;
                    }
                    if need_normal_eqs {
                        let (_, j_flat) = cached_jac.as_ref().unwrap();
                        let (nh, ng) = build_normal_eqs(&cur_preds, j_flat, &sigma_inv);
                        h = nh;
                        g = ng;
                        need_normal_eqs = false;
                    }
                    // Scale-invariant Marquardt damping; do not recompute Jacobian on rejected steps
                    let mut ah = h.clone();
                    for (i, row) in ah.iter_mut().enumerate() {
                        row[i] += lambda * row[i].abs().max(1e-8);
                    }
                    let Ok(delta) = solve_linear_system(&ah, &g) else {
                        lambda *= 10.0;
                        if lambda > 1e12 {
                            break;
                        }
                        continue;
                    };
                    let max_rel_delta = (0..p)
                        .map(|j| delta[j].abs() / th[j].abs().max(1.0))
                        .fold(0.0_f64, f64::max);
                    let th_new: Vec<f64> = (0..p).map(|j| th[j] + delta[j]).collect();
                    let new_preds = eval_preds(self, &th_new)?;
                    let new_obj = weighted_rss(&new_preds, &sigma_inv);
                    if new_obj.is_finite() && new_obj < cur_obj {
                        let rel = (cur_obj - new_obj) / cur_obj.max(1e-12);
                        th = th_new;
                        cur_preds = new_preds;
                        cur_obj = new_obj;
                        lambda = (lambda * 0.3).max(1e-12);
                        need_jac = true;
                        if (rel < 1e-12 && max_rel_delta < 1e-8) || max_rel_delta < 1e-10 {
                            break;
                        }
                    } else {
                        lambda *= 5.0;
                        if max_rel_delta < 1e-10 || lambda > 1e12 {
                            break;
                        }
                    }
                }
                let mut sigma = vec![vec![0.0; m_eq]; m_eq];
                for k in 0..n_obs {
                    for a in 0..m_eq {
                        let ra = y_mat[k][a] - cur_preds[k][a];
                        for b in 0..m_eq {
                            let rb = y_mat[k][b] - cur_preds[k][b];
                            sigma[a][b] += ra * rb / n_obs as f64;
                        }
                    }
                }
                if outer + 1 < outer_iters {
                    sigma_inv = ee_safe_invert_pos(&sigma);
                    let max_chg = (0..p)
                        .map(|j| (th[j] - prev_th[j]).abs() / th[j].abs().max(1.0))
                        .fold(0.0_f64, f64::max);
                    if outer >= 1 && max_chg < 1e-8 {
                        break;
                    }
                }
            }

            // Final covariance (central differences once at convergence) and RSS
            let final_j = compute_jac(self, &th, None, true)?;
            let (final_h, _) = build_normal_eqs(&cur_preds, &final_j, &sigma_inv);
            let vcov = ee_safe_invert_pos(&final_h);
            let eq_rss: Vec<f64> = (0..m_eq)
                .map(|e| {
                    (0..n_obs)
                        .map(|k| {
                            let d = y_mat[k][e] - cur_preds[k][e];
                            d * d
                        })
                        .sum()
                })
                .collect();
            Ok((th, vcov, eq_rss))
        })();

        // Unconditionally restore dependent variable columns, storage types, and temp matrix
        if let Some(ds_mut) = self.dataset.as_mut() {
            for (e, &dc) in dep_cols.iter().enumerate() {
                ds_mut.variables[dc].storage_type = saved_types[e];
                for (r, cell) in saved_y[e].iter().enumerate() {
                    if let Some(row) = ds_mut.rows.get_mut(r) {
                        if let Some(slot) = row.get_mut(dc) {
                            *slot = cell.clone();
                        }
                    }
                }
            }
        }
        match prev_at {
            Some(m) => {
                self.matrices.insert(at_name.to_string(), m);
            }
            None => {
                self.matrices.remove(at_name);
            }
        }

        let (theta, vcov, eq_rss) = eval_res?;
        let ses = ee_diag_sqrt(&vcov);
        let eq_parms: Vec<Option<usize>> = vec![None; m_eq];
        let eq_consts: Vec<Option<String>> = (0..m_eq)
            .map(|e| {
                if noconstants {
                    None
                } else {
                    has_const_list.as_ref().and_then(|hc| hc.get(e).cloned().flatten())
                }
            })
            .collect();

        if !quiet {
            self.ee_print_nlsur_output(
                nls_only,
                n_obs,
                &dep_names,
                &y_mat,
                &eq_rss,
                &eq_parms,
                &eq_consts,
                &param_names,
                &theta,
                &ses,
                title_opt.as_deref(),
                title2_opt.as_deref(),
                coeflegend,
            );
        }

        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("nlsur".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("nlsur {rest}")));
        eres.insert("depvar".to_string(), Cell::String(dep_names.join(" ")));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("k_eq".to_string(), Cell::Number(m_eq as f64));
        eres.insert(
            "method".to_string(),
            Cell::String(
                if nls_only {
                    "nls"
                } else if ifgnls {
                    "ifgnls"
                } else {
                    "fgnls"
                }
                .to_string(),
            ),
        );
        ee_commit_eclass_only(self, &param_names, &theta, &vcov, sample_mask, None, eres, Vec::new());
        Ok(())
    }

    fn ee_apply_nlsur_initial(
        &self,
        initial_opt: Option<&str>,
        param_names: &[String],
        theta: &mut [f64],
    ) -> Result<(), String> {
        let Some(spec) = initial_opt else {
            return Ok(());
        };
        let toks = split_names(spec);
        if toks.is_empty() {
            return Ok(());
        }
        if toks.len() == 1 {
            if let Some(m) = self.matrices.get(&toks[0]) {
                for j in 0..theta.len().min(m.data.len()) {
                    if m.data[j].is_finite() {
                        theta[j] = m.data[j];
                    }
                }
                return Ok(());
            }
        }
        let mut idx = 0;
        while idx + 1 < toks.len() {
            let pname = toks[idx].trim_start_matches('/');
            if let Ok(val) = toks[idx + 1].parse::<f64>() {
                if let Some(j) = param_names.iter().position(|pn| {
                    let base = pn.split(':').next().unwrap_or(pn.as_str());
                    pn.eq_ignore_ascii_case(pname) || base.eq_ignore_ascii_case(pname)
                }) {
                    theta[j] = val;
                }
            }
            idx += 2;
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn ee_print_nlsur_output(
        &self,
        nls_only: bool,
        n_obs: usize,
        dep_names: &[String],
        y_mat: &[Vec<f64>],
        eq_rss: &[f64],
        eq_parms: &[Option<usize>],
        eq_consts: &[Option<String>],
        param_names: &[String],
        theta: &[f64],
        ses: &[f64],
        title: Option<&str>,
        title2: Option<&str>,
        coeflegend: bool,
    ) {
        let m_eq = dep_names.len();
        println!(
            "{} (obs = {})",
            if nls_only { "NLS regression" } else { "FGNLS regression" },
            coef_table::fmt_int_commas(n_obs)
        );
        println!("{}", "-".repeat(78));
        println!(
            "{:>4}   {:<14} {:>6} {:>7} {:>12} {:>11} {:>12}",
            "", "Equation", "Obs", "Parms", "RMSE", "R-sq", "Constant"
        );
        println!("{}", "-".repeat(78));
        let mut any_uncentered = false;
        for e in 0..m_eq {
            let ys: Vec<f64> = (0..n_obs).map(|k| y_mat[k][e]).collect();
            let rss = eq_rss[e];
            let rmse = (rss / n_obs as f64).sqrt();
            let has_const = eq_consts[e].is_some();
            let (r2, r2_s) = if has_const {
                let ybar = ys.iter().sum::<f64>() / n_obs as f64;
                let tss: f64 = ys.iter().map(|v| (v - ybar) * (v - ybar)).sum();
                let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
                (r2, format!("{r2:>10.4} "))
            } else {
                any_uncentered = true;
                let tss: f64 = ys.iter().map(|v| v * v).sum();
                let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
                (r2, format!("{r2:>10.4}*"))
            };
            let _ = r2;
            let parms_s = match eq_parms[e] {
                Some(k) => format!("{k:>7}"),
                None => format!("{:>7}", "."),
            };
            let const_s = eq_consts[e].as_deref().unwrap_or("(none)");
            println!(
                "{:>4}   {:<14} {:>6} {parms_s} {} {r2_s} {:>12}",
                e + 1,
                dep_names[e],
                coef_table::fmt_int_commas(n_obs),
                ee_fmt_num_col(rmse, 12),
                const_s
            );
        }
        println!("{}", "-".repeat(78));
        if any_uncentered {
            println!("* Uncentered R-sq");
            println!();
        }
        if let Some(t) = title {
            println!("{t}");
        }
        if let Some(t2) = title2 {
            println!("{t2}");
        }
        let p = param_names.len();
        if coeflegend {
            println!("{}", "-".repeat(78));
            println!("{:>14}   {:>11}   Legend", "", "Coefficient");
            println!("{}", "-".repeat(78));
            for i in 0..p {
                let lbl = if let Some((eq, cn)) = param_names[i].split_once(':') {
                    if cn == "_cons" {
                        format!("/{eq}")
                    } else {
                        param_names[i].clone()
                    }
                } else {
                    param_names[i].clone()
                };
                println!(
                    "{lbl:>14}   {}   _b[{}]",
                    ee_fmt_num_col(theta[i], 11),
                    param_names[i]
                );
            }
            println!("{}", "-".repeat(78));
            return;
        }
        let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
        let lvl_txt = ee_fmt_level(self.level);
        println!(
            "{:>14}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
            "", "Coefficient", "Std. err.", "z", "P>|z|"
        );
        println!("{}", "-".repeat(78));
        for i in 0..p {
            let lbl = if let Some((eq, cn)) = param_names[i].split_once(':') {
                if cn == "_cons" {
                    format!("/{eq}")
                } else {
                    param_names[i].clone()
                }
            } else {
                param_names[i].clone()
            };
            let b = theta[i];
            let se = ses[i];
            let z = if se > 0.0 { b / se } else { 0.0 };
            let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
            println!(
                "{lbl:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                ee_fmt_num_col(b, 11),
                ee_fmt_num_col(se, 10),
                z,
                pv,
                ee_fmt_num_col(b - zcrit * se, 10),
                ee_fmt_num_col(b + zcrit * se, 10)
            );
        }
        println!("{}", "-".repeat(78));
    }
}

/// Detect an additive constant parameter at the top level of an `nlsur` equation AST.
fn ee_find_const_param(expr: &EeExpr, param_names: &[String]) -> Option<String> {
    match expr {
        EeExpr::Param(pi) => {
            let pn = param_names.get(*pi)?;
            Some(pn.split(':').next().unwrap_or(pn.as_str()).to_string())
        }
        EeExpr::LinComb(ts) => {
            for (pi, dt) in ts {
                if dt.is_none() {
                    let pn = param_names.get(*pi)?;
                    return Some(pn.clone());
                }
            }
            None
        }
        EeExpr::Neg(inner) => ee_find_const_param(inner, param_names),
        EeExpr::BinOp('+', l, r) | EeExpr::BinOp('-', l, r) => {
            ee_find_const_param(l, param_names).or_else(|| ee_find_const_param(r, param_names))
        }
        _ => None,
    }
}

// ---------------------------------------------------------------------------
// 17. mlexp (Expression-based maximum likelihood estimation)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_mlexp(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut deriv_specs: Vec<String> = Vec::new();
        for tok in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&tok, &["deriv", "derivative", "derivatives"]) {
                deriv_specs.push(inner);
            }
        }
        let mut opts = ParsedOptions::parse("mlexp", options);
        let coeflegend = opts.flag(&["coeflegend"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "difficult", "nocnsreport"]);
        opts.accept_value(&["level", "l", "iterate", "iter", "from", "deriv", "derivatives", "derivative"]);
        opts.finish()?;

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let trimmed = main_no_w.trim();

        // Replay last mlexp estimates (e.g. `mlexp, coeflegend`)
        if trimmed.is_empty() {
            let is_mlexp = matches!(
                self.e_results.get("cmd"),
                Some(Cell::String(c)) if c == "mlexp"
            );
            if !is_mlexp {
                return Err(rc_err(301, "last estimates not found"));
            }
            let b_mat = self
                .e_matrices
                .get("b")
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let v_mat = self
                .e_matrices
                .get("V")
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let n_obs = self
                .e_results
                .get("N")
                .and_then(Cell::as_number)
                .unwrap_or(0.0) as usize;
            let ll = self
                .e_results
                .get("ll")
                .and_then(Cell::as_number)
                .unwrap_or(f64::NAN);
            let p = b_mat.cols;
            let param_names: Vec<String> = (0..p)
                .map(|j| {
                    let eq = b_mat.col_eqs.get(j).map(String::as_str).unwrap_or("_");
                    let cn = b_mat.col_names.get(j).map(String::as_str).unwrap_or("");
                    if eq == "_" || eq.is_empty() {
                        cn.to_string()
                    } else {
                        format!("{eq}:{cn}")
                    }
                })
                .collect();
            let coefs = b_mat.data.clone();
            let ses: Vec<f64> = (0..p)
                .map(|j| v_mat.data.get(j * p + j).copied().unwrap_or(0.0).max(0.0).sqrt())
                .collect();
            let lc_eqs: Vec<String> = self
                .e_results
                .get("mlexp_lc_eqs")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                    _ => None,
                })
                .unwrap_or_default();
            if !quiet {
                self.ee_print_mlexp_output(n_obs, ll, &param_names, &coefs, &ses, &lc_eqs, coeflegend);
            }
            return Ok(());
        }

        let (expr_str, qualifiers) = if trimmed.starts_with('(') {
            let mut depth = 0usize;
            let mut end_pos = 0usize;
            for (idx, ch) in trimmed.char_indices() {
                if ch == '(' {
                    depth += 1;
                } else if ch == ')' {
                    depth -= 1;
                    if depth == 0 {
                        end_pos = idx;
                        break;
                    }
                }
            }
            let inner = trimmed[1..end_pos].trim().to_string();
            let (_, q) = split_qualifiers(&trimmed[end_pos + 1..])?;
            (inner, q)
        } else {
            let (e, q) = split_qualifiers(trimmed)?;
            (e, q)
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let wspec = match &weight_raw {
            Some((wk, wv)) => Some(WeightSpec {
                kind: *wk,
                col: ds.column_index(wv)?,
            }),
            None => None,
        };
        let cl_col = match &vce {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        let vce = match (vce, cl_col) {
            (VceMode::Cluster(_), Some(cc)) => VceMode::Cluster(ds.variables[cc].name.clone()),
            (v, _) => v,
        };

        let mut param_names = Vec::new();
        let mut param_inits = Vec::new();
        let mut param_index = HashMap::new();
        let mut lincombs = HashMap::new();
        let mut power_params = Vec::new();
        let mut log_params = Vec::new();
        let expr = {
            let mut parser = EeExprParser {
                src: &expr_str,
                bytes: expr_str.as_bytes(),
                pos: 0,
                dataset: ds,
                param_names: &mut param_names,
                param_inits: &mut param_inits,
                param_index: &mut param_index,
                lincombs: &mut lincombs,
                power_params: &mut power_params,
                log_params: &mut log_params,
            };
            parser.parse_expr()?
        };
        let p = param_names.len();
        if p == 0 {
            return Err(rc_err(198, "mlexp expression contains no parameters"));
        }

        // Parse optional analytic derivatives `deriv(/name = dexp)`
        let mut parsed_derivs: Vec<(String, EeExpr)> = Vec::new();
        let mut used_cols = Vec::new();
        expr.collect_var_cols(&mut used_cols);
        for dspec in &deriv_specs {
            let (lhs, rhs) = ee_split_eq(dspec)?;
            let target = lhs.trim().trim_start_matches('/').trim().to_string();
            let mut d_power = Vec::new();
            let mut d_log = Vec::new();
            let dexpr = {
                let mut parser = EeExprParser {
                    src: &rhs,
                    bytes: rhs.as_bytes(),
                    pos: 0,
                    dataset: ds,
                    param_names: &mut param_names,
                    param_inits: &mut param_inits,
                    param_index: &mut param_index,
                    lincombs: &mut lincombs,
                    power_params: &mut d_power,
                    log_params: &mut d_log,
                };
                parser.parse_expr()?
            };
            if param_names.len() != p {
                return Err(rc_err(198, format!("unknown parameter in derivative() for {target}")));
            }
            dexpr.collect_var_cols(&mut used_cols);
            parsed_derivs.push((target, dexpr));
        }
        let mut deriv_covered = vec![false; p];
        for (target, _) in &parsed_derivs {
            if let Some(terms) = lincombs.get(target) {
                for (pi, _) in terms {
                    deriv_covered[*pi] = true;
                }
            } else if let Some(&pi) = param_index.get(&format!("{target}:_cons")) {
                deriv_covered[pi] = true;
            } else if let Some(&pi) = param_index.get(target) {
                deriv_covered[pi] = true;
            }
        }
        let use_analytic_grad = !parsed_derivs.is_empty() && deriv_covered.iter().all(|&c| c);

        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut sample_mask = vec![false; ds.row_count()];
        let mut rows_idx = Vec::new();
        let mut w_vec = Vec::new();
        let mut cl_vec = Vec::new();

        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            if !used_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                continue;
            }
            let Some(wi) = ee_row_weight(ds, r, wspec) else {
                continue;
            };
            sample_mask[r] = true;
            rows_idx.push(r);
            w_vec.push(wi);
            if let Some(cc) = cl_col {
                cl_vec.push(format_cell_for_display(&ds.rows[r][cc]));
            }
        }
        let n_obs = rows_idx.len();
        if n_obs < 2 {
            return Err(rc_err(2000, "no observations"));
        }

        // Track non-_cons slope terms inside lincombs so they initialize safely to 0.0
        let mut is_lc_slope = vec![false; p];
        for terms in lincombs.values() {
            for (pi, dt) in terms {
                if matches!(dt, Some(DesignTerm::Continuous(_))) {
                    is_lc_slope[*pi] = true;
                }
            }
        }
        let mut x0 = vec![0.0; p];
        for j in 0..p {
            if param_inits[j].is_finite() {
                x0[j] = param_inits[j];
            } else if log_params.contains(&j)
                || param_names[j].to_ascii_lowercase().contains("sigma")
                || param_names[j].to_ascii_lowercase().contains("sd")
            {
                x0[j] = 1.0;
            } else if is_lc_slope[j] {
                x0[j] = 0.0;
            } else {
                x0[j] = 0.5;
            }
        }
        let total_ll = |theta: &[f64]| -> f64 {
            let mut s = 0.0;
            for (k, &r) in rows_idx.iter().enumerate() {
                let v = expr.eval(theta, &ds.rows[r]);
                if !v.is_finite() {
                    return f64::NEG_INFINITY;
                }
                s += w_vec[k] * v;
            }
            s
        };
        if !total_ll(&x0).is_finite() {
            for trial in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0] {
                let cand: Vec<f64> = (0..p)
                    .map(|j| {
                        if param_inits[j].is_finite() {
                            param_inits[j]
                        } else if is_lc_slope[j] {
                            0.0
                        } else {
                            trial
                        }
                    })
                    .collect();
                if total_ll(&cand).is_finite() {
                    x0 = cand;
                    break;
                }
            }
        }

        // Rescale parameters internally by their initial magnitude for ill-scaled covariates
        let mut p_scale = vec![1.0; p];
        for terms in lincombs.values() {
            for (pi, dt) in terms {
                if let Some(DesignTerm::Continuous(col)) = dt {
                    let mx = rows_idx
                        .iter()
                        .filter_map(|&r| ds.rows[r][*col].as_number())
                        .map(f64::abs)
                        .fold(0.0_f64, f64::max);
                    if mx > 1.0 {
                        p_scale[*pi] = 1.0 / mx;
                    }
                }
            }
        }
        let eval_analytic_scores = |theta: &[f64]| -> Vec<Vec<f64>> {
            let mut scores = vec![vec![0.0; p]; n_obs];
            for (k, &r) in rows_idx.iter().enumerate() {
                let row = &ds.rows[r];
                let wk = w_vec[k];
                for (target, dexpr) in &parsed_derivs {
                    let dv = wk * dexpr.eval(theta, row);
                    if let Some(terms) = lincombs.get(target) {
                        for (pi, dt) in terms {
                            let xv = match dt {
                                Some(term) => term.eval(row).unwrap_or(f64::NAN),
                                None => 1.0,
                            };
                            scores[k][*pi] += dv * xv;
                        }
                    } else if let Some(&pi) = param_index.get(&format!("{target}:_cons")) {
                        scores[k][pi] += dv;
                    } else if let Some(&pi) = param_index.get(target) {
                        scores[k][pi] += dv;
                    }
                }
            }
            scores
        };
        let eval_analytic_grad = |theta: &[f64]| -> Vec<f64> {
            let mut g = vec![0.0; p];
            for (k, &r) in rows_idx.iter().enumerate() {
                let row = &ds.rows[r];
                let wk = w_vec[k];
                for (target, dexpr) in &parsed_derivs {
                    let dv = wk * dexpr.eval(theta, row);
                    if !dv.is_finite() {
                        continue;
                    }
                    if let Some(terms) = lincombs.get(target) {
                        for (pi, dt) in terms {
                            let xv = match dt {
                                Some(term) => term.eval(row).unwrap_or(0.0),
                                None => 1.0,
                            };
                            g[*pi] += dv * xv;
                        }
                    } else if let Some(&pi) = param_index.get(&format!("{target}:_cons")) {
                        g[pi] += dv;
                    } else if let Some(&pi) = param_index.get(target) {
                        g[pi] += dv;
                    }
                }
            }
            g
        };

        let u_to_th = |u: &[f64]| -> Vec<f64> { (0..p).map(|j| u[j] * p_scale[j]).collect() };
        let u0: Vec<f64> = (0..p).map(|j| x0[j] / p_scale[j]).collect();
        let ll_u = |u: &[f64]| total_ll(&u_to_th(u));
        let g_u = |u: &[f64]| -> Vec<f64> {
            if use_analytic_grad {
                let th = u_to_th(u);
                let gth = eval_analytic_grad(&th);
                (0..p).map(|j| gth[j] * p_scale[j]).collect()
            } else {
                ee_num_grad(&ll_u, u)
            }
        };
        let h_u = |u: &[f64]| ee_num_hess_from_grad(&g_u, u);

        let (ub, _, _) = ee_bfgs_maximize(&ll_u, &g_u, &u0, 200, 1e-6);
        let (u_opt, ll, _, _) = ee_nr_maximize(&ll_u, &g_u, &h_u, &ub, 40, 1e-8);
        let coefs = u_to_th(&u_opt);

        // OIM covariance via per-observation direct Hessian (avoids cancellation on large N)
        let obs_ll = |k: usize, theta: &[f64]| -> f64 {
            let r = rows_idx[k];
            w_vec[k] * expr.eval(theta, &ds.rows[r])
        };
        let h_final = ee_num_hess_per_obs(&obs_ll, n_obs, &coefs);
        let mut neg_h = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                neg_h[i][j] = -h_final[i][j];
            }
        }
        let bread = ee_safe_invert_pos(&neg_h);
        let (vcov, n_clust) = match &vce {
            VceMode::Oim => (bread, None),
            _ => {
                let scores = if use_analytic_grad {
                    eval_analytic_scores(&coefs)
                } else {
                    let mut sc = vec![vec![0.0; p]; n_obs];
                    let mut tp = coefs.clone();
                    for j in 0..p {
                        let h = 1e-6 * coefs[j].abs().max(1.0);
                        tp[j] = coefs[j] + h;
                        let fp: Vec<f64> = (0..n_obs)
                            .map(|k| w_vec[k] * expr.eval(&tp, &ds.rows[rows_idx[k]]))
                            .collect();
                        tp[j] = coefs[j] - h;
                        for k in 0..n_obs {
                            sc[k][j] =
                                (fp[k] - w_vec[k] * expr.eval(&tp, &ds.rows[rows_idx[k]])) / (2.0 * h);
                        }
                        tp[j] = coefs[j];
                    }
                    sc
                };
                let cl_slice = if cl_col.is_some() {
                    Some(cl_vec.as_slice())
                } else {
                    None
                };
                ee_sandwich_from_scores(&bread, &scores, cl_slice, true)
            }
        };
        let ses = ee_diag_sqrt(&vcov);
        let lc_eqs: Vec<String> = lincombs.keys().cloned().collect();

        if !quiet {
            self.ee_print_mlexp_output(n_obs, ll, &param_names, &coefs, &ses, &lc_eqs, coeflegend);
        }

        let vce_str = match &vce {
            VceMode::Oim => "oim",
            VceMode::Robust => "robust",
            VceMode::Cluster(_) => "cluster",
            VceMode::Hc2 => "hc2",
            VceMode::Hc3 => "hc3",
            VceMode::Ols => "ols",
        };
        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("mlexp".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("mlexp {rest}")));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("ll".to_string(), Cell::Number(ll));
        eres.insert("k".to_string(), Cell::Number(p as f64));
        eres.insert("k_eq".to_string(), Cell::Number(lincombs.len().max(1) as f64));
        eres.insert("converged".to_string(), Cell::Number(1.0));
        eres.insert("vce".to_string(), Cell::String(vce_str.to_string()));
        if use_analytic_grad {
            eres.insert("hasderiv".to_string(), Cell::String("yes".to_string()));
        }
        if !lc_eqs.is_empty() {
            eres.insert("mlexp_lc_eqs".to_string(), Cell::String(lc_eqs.join(" ")));
        }
        if let Some(g) = n_clust {
            eres.insert("N_clust".to_string(), Cell::Number(g as f64));
        }
        // Record first linear combination equation name/vars for `predict mu, xb`
        if let Some((eq_name, terms)) = lincombs.iter().next() {
            let vlist: Vec<String> = terms
                .iter()
                .map(|(pi, dt)| match dt {
                    Some(DesignTerm::Continuous(c)) => ds.variables[*c].name.clone(),
                    None => "_cons".to_string(),
                    Some(_) => param_names[*pi]
                        .split_once(':')
                        .map(|(_, n)| n.to_string())
                        .unwrap_or_else(|| param_names[*pi].clone()),
                })
                .collect();
            eres.insert("mlexp_xb_eq".to_string(), Cell::String(eq_name.clone()));
            eres.insert("mlexp_xb_vars".to_string(), Cell::String(vlist.join(" ")));
        }
        ee_commit_eclass_only(self, &param_names, &coefs, &vcov, sample_mask, None, eres, Vec::new());
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn ee_print_mlexp_output(
        &self,
        n_obs: usize,
        ll: f64,
        param_names: &[String],
        coefs: &[f64],
        ses: &[f64],
        lc_eqs: &[String],
        coeflegend: bool,
    ) {
        let obs_s = coef_table::fmt_int_commas(n_obs);
        println!("Maximum likelihood estimation");
        println!();
        println!(
            "Log likelihood = {:<24}Number of obs = {obs_s}",
            coef_table::fmt_g(ll, 10)
        );
        let p = param_names.len();
        println!("{}", "-".repeat(78));
        if coeflegend {
            println!("{:>14}   {:>11}    Legend", "", "Coefficient");
            println!("{}", "-".repeat(78));
            let mut last_eq = String::new();
            for i in 0..p {
                let (lbl, legend) = if let Some((eq, cn)) = param_names[i].split_once(':') {
                    let is_lc = lc_eqs.iter().any(|l| l == eq);
                    if is_lc {
                        if eq != last_eq {
                            println!("{eq}");
                            last_eq = eq.to_string();
                        }
                        (cn.to_string(), format!("_b[{eq}:{cn}]"))
                    } else if cn == "_cons" {
                        last_eq.clear();
                        (format!("/{eq}"), format!("_b[{eq}:_cons]"))
                    } else {
                        last_eq.clear();
                        (param_names[i].clone(), format!("_b[{}]", param_names[i]))
                    }
                } else {
                    last_eq.clear();
                    (param_names[i].clone(), format!("_b[{}]", param_names[i]))
                };
                println!(
                    "{lbl:>14}   {}    {legend}",
                    ee_fmt_num_col(coefs[i], 11)
                );
            }
            println!("{}", "-".repeat(78));
            return;
        }
        let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
        let lvl_txt = ee_fmt_level(self.level);
        println!(
            "{:>14}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
            "", "Coefficient", "Std. err.", "z", "P>|z|"
        );
        println!("{}", "-".repeat(78));
        let mut last_eq = String::new();
        for i in 0..p {
            let lbl = if let Some((eq, cn)) = param_names[i].split_once(':') {
                let is_lc = lc_eqs.iter().any(|l| l == eq);
                if is_lc {
                    if eq != last_eq {
                        println!("{eq}");
                        last_eq = eq.to_string();
                    }
                    cn.to_string()
                } else if cn == "_cons" {
                    last_eq.clear();
                    format!("/{eq}")
                } else {
                    last_eq.clear();
                    param_names[i].clone()
                }
            } else {
                last_eq.clear();
                param_names[i].clone()
            };
            let b = coefs[i];
            let se = ses[i];
            let z = if se > 0.0 { b / se } else { 0.0 };
            let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
            println!(
                "{lbl:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                ee_fmt_num_col(b, 11),
                ee_fmt_num_col(se, 10),
                z,
                pv,
                ee_fmt_num_col(b - zcrit * se, 10),
                ee_fmt_num_col(b + zcrit * se, 10)
            );
        }
        println!("{}", "-".repeat(78));
    }
}

// ---------------------------------------------------------------------------
// 18. npregress (kernel local-linear & cubic B-spline series)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_npregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after) = split_word(rest.trim());
        match subcmd.to_ascii_lowercase().as_str() {
            "kernel" => self.exec_npregress_kernel(after, quiet),
            "series" => self.exec_npregress_series(after, quiet),
            other => Err(subcommand_err("npregress", other)),
        }
    }

    pub(super) fn exec_npgraph(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let is_npk = matches!(
            self.e_results.get("cmd"),
            Some(Cell::String(c)) if c == "npregress"
        ) && matches!(
            self.e_results.get("subcmd"),
            Some(Cell::String(s)) if s == "kernel"
        );
        if !is_npk {
            return Err(rc_err(301, "npgraph is only valid after npregress kernel"));
        }
        let depvar_name = match self.e_results.get("depvar") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "e(depvar) not found")),
        };
        let indep_str = match self.e_results.get("indepvars") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "e(indepvars) not found")),
        };
        let indep_names: Vec<String> = indep_str.split_whitespace().map(str::to_string).collect();
        if indep_names.len() != 1 {
            return Err(rc_err(198, "npgraph requires a single-covariate npregress kernel model"));
        }
        let x_name = &indep_names[0];
        let mean_var = match self.e_results.get("np_mean_var") {
            Some(Cell::String(s)) => s.clone(),
            _ => format!("_Mean_{depvar_name}"),
        };
        let kernel_opt = match self.e_results.get("kernel") {
            Some(Cell::String(s)) => s.clone(),
            _ => "epanechnikov".to_string(),
        };
        let bw0 = self
            .e_matrices
            .get("bwidth")
            .and_then(|m| m.data.first().copied())
            .unwrap_or(1.0);
        let (_, opts_str) = split_comma(rest);
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        let (xs, ys, x_label, y_label) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let x_col = ds.column_index(x_name)?;
            let y_col = ds.column_index(&depvar_name)?;
            let xl = if ds.variables[x_col].label.is_empty() {
                x_name.clone()
            } else {
                ds.variables[x_col].label.clone()
            };
            let yl = if ds.variables[y_col].label.is_empty() {
                depvar_name.clone()
            } else {
                ds.variables[y_col].label.clone()
            };
            let mut pts: Vec<(f64, f64)> = Vec::new();
            if let Some(m_col) = ds.variable_index(&mean_var) {
                for (r, row) in ds.rows.iter().enumerate() {
                    if let Some(ref sm) = self.e_sample {
                        if !sm.get(r).copied().unwrap_or(false) {
                            continue;
                        }
                    }
                    if let (Some(xv), Some(mv)) = (row[x_col].as_number(), row[m_col].as_number()) {
                        pts.push((xv, mv));
                    }
                }
            }
            if pts.is_empty() {
                // Fallback: recompute local-linear fit from e(bwidth)
                let mut x_all = Vec::new();
                let mut y_all = Vec::new();
                for (r, row) in ds.rows.iter().enumerate() {
                    if let Some(ref sm) = self.e_sample {
                        if !sm.get(r).copied().unwrap_or(false) {
                            continue;
                        }
                    }
                    if let (Some(xv), Some(yv)) = (row[x_col].as_number(), row[y_col].as_number()) {
                        x_all.push(xv);
                        y_all.push(yv);
                    }
                }
                let k_fn = |u: f64| -> f64 {
                    match kernel_opt.as_str() {
                        "gaussian" | "normal" => ee_normal_pdf(u),
                        "biweight" | "quartic" => {
                            if u.abs() <= 1.0 { 0.9375 * (1.0 - u * u).powi(2) } else { 0.0 }
                        }
                        "triangle" | "triangular" => (1.0 - u.abs()).max(0.0),
                        "rectangle" | "uniform" => if u.abs() <= 1.0 { 0.5 } else { 0.0 },
                        _ => {
                            const SQRT_5: f64 = 2.236_067_977_499_79;
                            if u.abs() <= SQRT_5 { 0.75 * (1.0 - (u * u) / 5.0) / SQRT_5 } else { 0.0 }
                        }
                    }
                };
                for &x0 in &x_all {
                    let mut s0 = 0.0;
                    let mut s1 = 0.0;
                    let mut s2 = 0.0;
                    let mut t0 = 0.0;
                    let mut t1 = 0.0;
                    for (&xi, &yi) in x_all.iter().zip(&y_all) {
                        let d = xi - x0;
                        let w = k_fn(d / bw0) / bw0;
                        if w > 0.0 {
                            s0 += w;
                            s1 += w * d;
                            s2 += w * d * d;
                            t0 += w * yi;
                            t1 += w * d * yi;
                        }
                    }
                    let det = s0 * s2 - s1 * s1;
                    if det.abs() > 1e-18 {
                        pts.push((x0, (s2 * t0 - s1 * t1) / det));
                    }
                }
            }
            pts.sort_by(|a, b| a.0.total_cmp(&b.0));
            let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
            let ys: Vec<f64> = pts.iter().map(|p| p.1).collect();
            (xs, ys, xl, yl)
        };
        if gopts.title.is_none() {
            gopts.title = Some(format!("Mean function of {depvar_name}"));
        }
        if gopts.xtitle.is_none() {
            gopts.xtitle = Some(x_label.clone());
        }
        if gopts.ytitle.is_none() {
            gopts.ytitle = Some(y_label);
        }
        let series = vec![crate::graphics::Series {
            label: format!("Mean function of {depvar_name}"),
            kind: crate::graphics::PlotKind::Line,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, &x_label, &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    fn exec_npregress_kernel(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("npregress kernel", options);
        let kernel_opt = opts
            .value(&["kernel"])
            .unwrap_or_else(|| "epanechnikov".into())
            .to_ascii_lowercase();
        let reps_opt = opts.value(&["reps"]);
        let seed_opt = opts.value(&["seed"]);
        let predict_opt = opts.value(&["predict", "pred"]);
        let noderivatives_top = opts.flag(&["noderivatives", "noderiv"]);
        opts.accept_flag(&["nolog", "coeflegend", "bwreplace"]);
        opts.accept_value(&[
            "level", "l", "estimator", "bwidth", "meanbwidth", "derivbwidth", "vce", "citype",
            "iterate", "tolerance",
        ]);
        opts.finish()?;

        let reps: usize = reps_opt
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(0);
        let seed: u64 = seed_opt
            .and_then(|s| s.trim().parse::<u64>().ok())
            .unwrap_or(123_456_789);

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "npregress kernel requires depvar and indepvars"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        // Keep each factor variable (e.g. `i.csize`) as a single Li-Racine discrete covariate.
        let mut raw_cols = Vec::new();
        let mut term_names = Vec::new();
        let mut is_discrete = Vec::new();
        for tok in rhs_tokens {
            let t = tok.trim();
            let low = t.to_ascii_lowercase();
            let (disc, vname) = if let Some(rest_v) = low.strip_prefix("i.") {
                (true, &t[2..rest_v.len() + 2])
            } else if let Some(rest_v) = low.strip_prefix("c.") {
                (false, &t[2..rest_v.len() + 2])
            } else {
                (false, t)
            };
            let cidx = ds.column_index(vname)?;
            raw_cols.push(cidx);
            term_names.push(ds.variables[cidx].name.clone());
            is_discrete.push(disc);
        }
        let k_x = raw_cols.len();
        if k_x == 0 {
            return Err(rc_err(100, "npregress kernel requires at least one covariate"));
        }

        let mut y_vec = Vec::new();
        let mut x_mat = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];
        for &r in &row_indices {
            let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                continue;
            };
            let mut x = Vec::with_capacity(k_x);
            let mut ok = true;
            for &cidx in &raw_cols {
                match ds.rows[r][cidx].as_number() {
                    Some(v) => x.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            sample_mask[r] = true;
            y_vec.push(yv);
            x_mat.push(x);
        }
        let n_obs = y_vec.len();
        if n_obs < k_x + 3 {
            return Err(rc_err(2001, "insufficient observations for npregress kernel"));
        }

        let k_fn = |u: f64| -> f64 {
            match kernel_opt.as_str() {
                "gaussian" | "normal" => ee_normal_pdf(u),
                "biweight" | "quartic" => {
                    if u.abs() <= 1.0 {
                        0.9375 * (1.0 - u * u).powi(2)
                    } else {
                        0.0
                    }
                }
                "triangle" | "triangular" => (1.0 - u.abs()).max(0.0),
                "rectangle" | "uniform" => {
                    if u.abs() <= 1.0 {
                        0.5
                    } else {
                        0.0
                    }
                }
                _ => {
                    // Stata canonical Epanechnikov kernel: support [-sqrt(5), sqrt(5)]
                    const SQRT_5: f64 = 2.236_067_977_499_79;
                    if u.abs() <= SQRT_5 {
                        0.75 * (1.0 - (u * u) / 5.0) / SQRT_5
                    } else {
                        0.0
                    }
                }
            }
        };

        // Silverman rule-of-thumb initial bandwidths (continuous) and 0.4 (discrete Li-Racine)
        let mut bw_mean = vec![1.0; k_x];
        let mut bw_init_cont = vec![1.0; k_x];
        for j in 0..k_x {
            if is_discrete[j] {
                bw_mean[j] = 0.4;
                continue;
            }
            let m = x_mat.iter().map(|r| r[j]).sum::<f64>() / n_obs as f64;
            let sd = (x_mat.iter().map(|r| (r[j] - m) * (r[j] - m)).sum::<f64>()
                / (n_obs - 1) as f64)
                .sqrt();
            let h0 = (1.06 * sd * (n_obs as f64).powf(-0.2)).max(1e-4);
            bw_mean[j] = h0;
            bw_init_cont[j] = h0;
        }

        // Local-linear evaluator at point x0 (optionally leaving out index `loo`)
        let ll_fit_at = |x0: &[f64], bw: &[f64], loo: Option<usize>, idxs: &[usize]| -> Option<(Vec<f64>, f64)> {
            let p = k_x + 1;
            let mut xwx = vec![vec![0.0; p]; p];
            let mut xwy = vec![0.0; p];
            let mut n_wt = 0.0;
            let mut dx = vec![0.0; p];
            dx[0] = 1.0;
            for &i in idxs {
                if loo == Some(i) {
                    continue;
                }
                let mut w = 1.0;
                for j in 0..k_x {
                    let d = x_mat[i][j] - x0[j];
                    if is_discrete[j] {
                        w *= if d.abs() < 1e-12 { 1.0 } else { bw[j] };
                    } else {
                        let kv = k_fn(d / bw[j]) / bw[j];
                        if kv == 0.0 {
                            w = 0.0;
                            break;
                        }
                        w *= kv;
                    }
                }
                if w <= 0.0 {
                    continue;
                }
                n_wt += 1.0;
                for j in 0..k_x {
                    dx[j + 1] = x_mat[i][j] - x0[j];
                }
                let yi = y_vec[i];
                for a in 0..p {
                    xwy[a] += w * dx[a] * yi;
                    for b in a..p {
                        xwx[a][b] += w * dx[a] * dx[b];
                    }
                }
            }
            symmetrize_from_upper(&mut xwx);
            if n_wt < p as f64 {
                return None;
            }
            let sol = solve_linear_system(&xwx, &xwy).ok()?;
            Some((sol, n_wt))
        };

        // Coordinate-descent LOOCV bandwidth optimization (Li & Racine 2004)
        let all_idxs: Vec<usize> = (0..n_obs).collect();
        let cv_vec = |bw: &[f64]| -> f64 {
            let mut mse = 0.0;
            let mut cnt = 0usize;
            for i in 0..n_obs {
                if let Some((g, _)) = ll_fit_at(&x_mat[i], bw, Some(i), &all_idxs) {
                    let e = y_vec[i] - g[0];
                    if e.is_finite() {
                        mse += e * e;
                        cnt += 1;
                    }
                } else {
                    mse += 1e6;
                    cnt += 1;
                }
            }
            mse / cnt.max(1) as f64
        };
        let n_passes = if k_x == 1 { 1 } else { 3 };
        let mut best_cv = cv_vec(&bw_mean);
        for _pass in 0..n_passes {
            for j in 0..k_x {
                let (mut lo, mut hi) = if is_discrete[j] {
                    (0.05_f64, 0.99_f64)
                } else {
                    // Coarse grid first to avoid local minima on the first pass
                    let base = bw_init_cont[j];
                    let mut best_h = bw_mean[j];
                    let mut cur_bw = bw_mean.clone();
                    for &s in &[0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4, 2.8] {
                        cur_bw[j] = (base * s).max(1e-4);
                        let c = cv_vec(&cur_bw);
                        if c < best_cv {
                            best_cv = c;
                            best_h = cur_bw[j];
                        }
                    }
                    bw_mean[j] = best_h;
                    ((best_h * 0.72).max(1e-4), best_h * 1.28)
                };
                let mut cur_bw = bw_mean.clone();
                for _ in 0..20 {
                    let m1 = lo + 0.381_966_011_25 * (hi - lo);
                    let m2 = lo + 0.618_033_988_75 * (hi - lo);
                    cur_bw[j] = m1;
                    let c1 = cv_vec(&cur_bw);
                    cur_bw[j] = m2;
                    let c2 = cv_vec(&cur_bw);
                    if c1 < c2 {
                        hi = m2;
                        if c1 < best_cv {
                            best_cv = c1;
                            bw_mean[j] = m1;
                        }
                    } else {
                        lo = m1;
                        if c2 < best_cv {
                            best_cv = c2;
                            bw_mean[j] = m2;
                        }
                    }
                }
            }
        }
        // Derivative bandwidth (wider than mean bandwidth; discrete covariates reuse bw_mean)
        let bw_deriv: Vec<f64> = (0..k_x)
            .map(|j| {
                if is_discrete[j] {
                    bw_mean[j]
                } else {
                    bw_mean[j] * 1.6
                }
            })
            .collect();

        // Collect sorted unique levels and value labels for discrete factor covariates
        let has_discrete = is_discrete.iter().any(|&d| d);
        let has_continuous = is_discrete.iter().any(|&d| !d);
        let mut disc_levels: Vec<Vec<f64>> = vec![Vec::new(); k_x];
        let mut disc_labels: Vec<Vec<String>> = vec![Vec::new(); k_x];
        for j in 0..k_x {
            if !is_discrete[j] {
                continue;
            }
            let mut lvls: Vec<f64> = x_mat.iter().map(|r| r[j]).collect();
            lvls.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            lvls.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
            let lbls: Vec<String> = lvls
                .iter()
                .map(|&v| {
                    ee_extract_value_label(Some(ds), &term_names[j], v)
                        .unwrap_or_else(|| ee_fmt_cat_val(v))
                })
                .collect();
            disc_levels[j] = lvls;
            disc_labels[j] = lbls;
        }
        struct NpContrastSpec {
            var_idx: usize,
            base_val: f64,
            level_val: f64,
            base_label: String,
            level_label: String,
        }
        enum NpEffectSpec {
            Deriv(usize),
            Contrast(NpContrastSpec),
        }
        let mut effect_specs: Vec<NpEffectSpec> = Vec::new();
        let mut deriv_pos: Vec<Option<usize>> = vec![None; k_x];
        let mut contrast_pos: Vec<Vec<usize>> = vec![Vec::new(); k_x];
        for j in 0..k_x {
            if is_discrete[j] {
                if disc_levels[j].len() >= 2 {
                    let base_val = disc_levels[j][0];
                    let base_label = disc_labels[j][0].clone();
                    for li in 1..disc_levels[j].len() {
                        let ei = effect_specs.len();
                        effect_specs.push(NpEffectSpec::Contrast(NpContrastSpec {
                            var_idx: j,
                            base_val,
                            level_val: disc_levels[j][li],
                            base_label: base_label.clone(),
                            level_label: disc_labels[j][li].clone(),
                        }));
                        contrast_pos[j].push(ei);
                    }
                }
            } else {
                deriv_pos[j] = Some(effect_specs.len());
                effect_specs.push(NpEffectSpec::Deriv(j));
            }
        }
        let n_eff = effect_specs.len();

        // Compute mean, average derivatives (continuous), average contrasts (factor), E(Kernel obs), and R-squared
        let eval_summary = |idxs: &[usize]| -> (Vec<f64>, f64, f64) {
            let mut sum_m = 0.0;
            let mut sum_e = vec![0.0; n_eff];
            let mut cnt_e = vec![0usize; n_eff];
            let mut sum_kobs = 0.0;
            let mut rss = 0.0;
            let mut cnt = 0usize;
            let mut x_tmp = vec![0.0; k_x];
            for &i in idxs {
                let mut gm_val: Option<f64> = None;
                if let Some((gm, kobs)) = ll_fit_at(&x_mat[i], &bw_mean, None, idxs) {
                    gm_val = Some(gm[0]);
                    sum_m += gm[0];
                    sum_kobs += kobs;
                    let e = y_vec[i] - gm[0];
                    rss += e * e;
                    cnt += 1;
                }
                if has_continuous {
                    if let Some((gd, _)) = ll_fit_at(&x_mat[i], &bw_deriv, None, idxs) {
                        for j in 0..k_x {
                            if let Some(ei) = deriv_pos[j] {
                                sum_e[ei] += gd[j + 1];
                                cnt_e[ei] += 1;
                            }
                        }
                    }
                }
                if has_discrete {
                    x_tmp.copy_from_slice(&x_mat[i]);
                    for j in 0..k_x {
                        if !is_discrete[j] || disc_levels[j].len() < 2 {
                            continue;
                        }
                        let orig = x_mat[i][j];
                        let base = disc_levels[j][0];
                        let g_base = if (orig - base).abs() < 1e-12 {
                            gm_val
                        } else {
                            x_tmp[j] = base;
                            ll_fit_at(&x_tmp, &bw_mean, None, idxs).map(|(g, _)| g[0])
                        };
                        if let Some(gb) = g_base {
                            for (off, &ei) in contrast_pos[j].iter().enumerate() {
                                let lvl = disc_levels[j][off + 1];
                                let g_lvl = if (orig - lvl).abs() < 1e-12 {
                                    gm_val
                                } else {
                                    x_tmp[j] = lvl;
                                    ll_fit_at(&x_tmp, &bw_mean, None, idxs).map(|(g, _)| g[0])
                                };
                                if let Some(gl) = g_lvl {
                                    sum_e[ei] += gl - gb;
                                    cnt_e[ei] += 1;
                                }
                            }
                        }
                        x_tmp[j] = orig;
                    }
                }
            }
            let cf = cnt.max(1) as f64;
            let mut est = Vec::with_capacity(1 + n_eff);
            est.push(sum_m / cf);
            for ei in 0..n_eff {
                est.push(sum_e[ei] / cnt_e[ei].max(1) as f64);
            }
            let ym = idxs.iter().map(|&i| y_vec[i]).sum::<f64>() / idxs.len().max(1) as f64;
            let tss: f64 = idxs.iter().map(|&i| (y_vec[i] - ym) * (y_vec[i] - ym)).sum();
            let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
            (est, sum_kobs / cf, r2)
        };

        let (coefs, _avg_kobs, r2) = eval_summary(&all_idxs);
        // Stata reports E(Kernel obs) = round(N * product of continuous mean bandwidths)
        let bw_cont_prod: f64 = (0..k_x)
            .filter(|&j| !is_discrete[j])
            .map(|j| bw_mean[j])
            .product();
        let e_kobs = (n_obs as f64 * bw_cont_prod).round();
        let p = coefs.len();
        let mut vcov = vec![vec![0.0; p]; p];
        if reps >= 2 {
            let mut rng = crate::rng::Mt64::new(seed);
            let mut draws = Vec::with_capacity(reps);
            let mut b_idxs = Vec::with_capacity(n_obs);
            for _ in 0..reps {
                b_idxs.clear();
                for _ in 0..n_obs {
                    let ri = (ee_uniform(&mut rng) * n_obs as f64) as usize;
                    b_idxs.push(ri.min(n_obs - 1));
                }
                let (be, _, _) = eval_summary(&b_idxs);
                if be.iter().all(|v| v.is_finite()) {
                    draws.push(be);
                }
            }
            if draws.len() >= 2 {
                let rf = draws.len() as f64;
                let mut mean = vec![0.0; p];
                for d in &draws {
                    for j in 0..p {
                        mean[j] += d[j] / rf;
                    }
                }
                for d in &draws {
                    for a in 0..p {
                        for b in 0..p {
                            vcov[a][b] += (d[a] - mean[a]) * (d[b] - mean[b]) / (rf - 1.0);
                        }
                    }
                }
            }
        }
        let ses = ee_diag_sqrt(&vcov);
        let mut names = vec![format!("Mean:{depvar_name}")];
        for spec in &effect_specs {
            match spec {
                NpEffectSpec::Deriv(j) => names.push(format!("Effect:{}", term_names[*j])),
                NpEffectSpec::Contrast(c) => {
                    let lv = ee_fmt_cat_val(c.level_val);
                    let bv = ee_fmt_cat_val(c.base_val);
                    names.push(format!("Effect:r{lv}vs{bv}.{}", term_names[c.var_idx]));
                }
            }
        }

        if !quiet {
            println!("Bandwidth");
            println!("{}", "-".repeat(42));
            println!("{:>14}   {:>11} {:>11}", "", "Mean", "Effect");
            println!("{}", "-".repeat(42));
            for j in 0..k_x {
                println!(
                    "{:>14}   {} {}",
                    term_names[j],
                    ee_fmt_num_col(bw_mean[j], 11),
                    ee_fmt_num_col(bw_deriv[j], 11)
                );
            }
            println!("{}", "-".repeat(42));
            println!();
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!(
                "{:<48}Number of obs   = {:>7}",
                "Local-linear regression", obs_s
            );
            if has_discrete {
                println!(
                    "{:<48}E(Kernel obs)   = {:>7.0}",
                    format!("Continuous kernel : {kernel_opt}"),
                    e_kobs
                );
                println!(
                    "{:<48}R-squared       = {:>7.4}",
                    "Discrete kernel   : liracine",
                    r2
                );
                println!("Bandwidth         : cross-validation");
            } else {
                println!(
                    "{:<48}E(Kernel obs)   = {:>7.0}",
                    format!("Kernel   : {kernel_opt}"),
                    e_kobs
                );
                println!("{:<48}R-squared       = {:>7.4}", "", r2);
            }
            let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            let lvl_txt = ee_fmt_level(self.level);
            println!("{}", "-".repeat(78));
            println!(
                "{depvar_name:>14}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                "Estimate", "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            println!("Mean");
            println!(
                "{depvar_name:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                ee_fmt_num_col(coefs[0], 11),
                ee_fmt_num_col(ses[0], 10),
                if ses[0] > 0.0 { coefs[0] / ses[0] } else { 0.0 },
                if ses[0] > 0.0 {
                    2.0 * (1.0 - normal_cdf((coefs[0] / ses[0]).abs()))
                } else {
                    0.0
                },
                ee_fmt_num_col(coefs[0] - zcrit * ses[0], 10),
                ee_fmt_num_col(coefs[0] + zcrit * ses[0], 10)
            );
            println!("Effect");
            let trunc_lbl = |s: &str| -> String {
                let chars: Vec<char> = s.chars().collect();
                if chars.len() <= 10 {
                    s.to_string()
                } else {
                    let mut out: String = chars.into_iter().take(8).collect();
                    out.push_str("..");
                    out
                }
            };
            let mut last_disc_var: Option<usize> = None;
            for (ei, spec) in effect_specs.iter().enumerate() {
                let b = coefs[ei + 1];
                let se = ses[ei + 1];
                let zv = if se > 0.0 { b / se } else { 0.0 };
                let pv = if se > 0.0 {
                    2.0 * (1.0 - normal_cdf(zv.abs()))
                } else {
                    0.0
                };
                match spec {
                    NpEffectSpec::Deriv(j) => {
                        last_disc_var = None;
                        println!(
                            "{:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                            term_names[*j],
                            ee_fmt_num_col(b, 11),
                            ee_fmt_num_col(se, 10),
                            zv,
                            pv,
                            ee_fmt_num_col(b - zcrit * se, 10),
                            ee_fmt_num_col(b + zcrit * se, 10)
                        );
                    }
                    NpEffectSpec::Contrast(c) => {
                        if last_disc_var != Some(c.var_idx) {
                            println!();
                            println!("{:>14}", term_names[c.var_idx]);
                            last_disc_var = Some(c.var_idx);
                        }
                        let lvl_d = trunc_lbl(&c.level_label);
                        let base_d = trunc_lbl(&c.base_label);
                        println!("{:>14}", format!("({lvl_d}"));
                        println!("{:>14}", "vs");
                        println!(
                            "{:>14}   {} {} {:>7.2} {:>8.3}   {} {}",
                            format!("{base_d})"),
                            ee_fmt_num_col(b, 11),
                            ee_fmt_num_col(se, 10),
                            zv,
                            pv,
                            ee_fmt_num_col(b - zcrit * se, 10),
                            ee_fmt_num_col(b + zcrit * se, 10)
                        );
                    }
                }
            }
            println!("{}", "-".repeat(78));
            if has_discrete {
                println!("Note: Effect estimates are averages of derivatives for continuous covariates");
                println!("      and averages of contrasts for factor covariates.");
            }
        }

        // Parse predict() option: `predict(mean deriv)` or `predict(stub* [, replace noderivatives])`
        let (pred_names_opt, pred_replace, pred_noderiv) = match &predict_opt {
            None => (None, true, noderivatives_top),
            Some(spec) => {
                let (pvars, psub) = split_comma(spec);
                let psub_low = psub.to_ascii_lowercase();
                let do_replace = psub_low.contains("replace");
                let do_noderiv = noderivatives_top || psub_low.contains("noderiv");
                let toks = split_names(pvars.trim());
                if toks.len() == 1 && toks[0].ends_with('*') {
                    let stub = toks[0].trim_end_matches('*');
                    let count = if do_noderiv { 1 } else { 1 + k_x };
                    let names: Vec<String> = (1..=count).map(|i| format!("{stub}{i}")).collect();
                    (Some(names), do_replace, do_noderiv)
                } else {
                    (Some(toks), do_replace, do_noderiv)
                }
            }
        };
        let mean_var_name = pred_names_opt
            .as_ref()
            .and_then(|v| v.first().cloned())
            .unwrap_or_else(|| format!("_Mean_{depvar_name}"));
        let deriv_var_names: Vec<String> = if pred_noderiv {
            Vec::new()
        } else {
            (0..k_x)
                .map(|j| {
                    pred_names_opt
                        .as_ref()
                        .and_then(|v| v.get(j + 1).cloned())
                        .unwrap_or_else(|| format!("_d_Mean_{depvar_name}_d{}", term_names[j]))
                })
                .collect()
        };

        // Store per-observation mean & derivative predictions in dataset
        let n_rows_total = ds.row_count();
        let mut pred_mean_col = vec![Cell::Missing; n_rows_total];
        let mut pred_deriv_cols: Vec<Vec<Cell>> = (0..k_x)
            .map(|_| vec![Cell::Missing; n_rows_total])
            .collect();
        let mut obs_pos = 0usize;
        for (r, &in_s) in sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            if let Some((gm, _)) = ll_fit_at(&x_mat[obs_pos], &bw_mean, None, &all_idxs) {
                if gm[0].is_finite() {
                    pred_mean_col[r] = Cell::Number(gm[0]);
                }
            }
            if !pred_noderiv {
                if let Some((gd, _)) = ll_fit_at(&x_mat[obs_pos], &bw_deriv, None, &all_idxs) {
                    for j in 0..k_x {
                        if gd[j + 1].is_finite() {
                            pred_deriv_cols[j][r] = Cell::Number(gd[j + 1]);
                        }
                    }
                }
            }
            obs_pos += 1;
        }

        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("npregress".to_string()));
        eres.insert("subcmd".to_string(), Cell::String("kernel".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("npregress kernel {rest}")));
        eres.insert("depvar".to_string(), Cell::String(depvar_name));
        eres.insert("indepvars".to_string(), Cell::String(term_names.join(" ")));
        eres.insert("np_mean_var".to_string(), Cell::String(mean_var_name.clone()));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("r2".to_string(), Cell::Number(r2));
        eres.insert("kernel".to_string(), Cell::String(kernel_opt));
        eres.insert("kobs".to_string(), Cell::Number(e_kobs));
        let is_disc_str: String = is_discrete
            .iter()
            .map(|&d| if d { "1" } else { "0" })
            .collect::<Vec<_>>()
            .join(" ");
        eres.insert("kernel_is_disc".to_string(), Cell::String(is_disc_str));
        let term_names_for_labels = term_names.clone();
        let bw_mat = StataMatrix {
            rows: 2,
            cols: k_x,
            data: bw_mean.into_iter().chain(bw_deriv).collect(),
            row_names: vec!["Mean".to_string(), "Effect".to_string()],
            row_eqs: vec!["_".to_string(); 2],
            col_names: term_names,
            col_eqs: vec!["_".to_string(); k_x],
        };
        // Commit mean/derivative columns to dataset (replacing existing system vars or when replace specified)
        let write_np_col = |ds_mut: &mut Dataset,
                            vname: String,
                            vlabel: String,
                            vals: Vec<Cell>,
                            allow_replace: bool|
         -> Result<(), String> {
            if let Some(existing) = ds_mut.variable_index(&vname) {
                if !allow_replace {
                    return Err(rc_err(110, format!("variable {vname} already defined")));
                }
                for (r, cell) in vals.into_iter().enumerate() {
                    if let Some(row) = ds_mut.rows.get_mut(r) {
                        if let Some(slot) = row.get_mut(existing) {
                            *slot = cell;
                        }
                    }
                }
                ds_mut.variables[existing].storage_type = VariableType::Double;
                ds_mut.variables[existing].label = vlabel;
            } else {
                ds_mut.add_variable(vname, VariableType::Double, vals)?;
                if let Some(meta) = ds_mut.variables.last_mut() {
                    meta.label = vlabel;
                }
            }
            Ok(())
        };
        if let Some(ds_mut) = self.dataset.as_mut() {
            write_np_col(
                ds_mut,
                mean_var_name,
                "Mean function".to_string(),
                pred_mean_col,
                pred_replace,
            )?;
            for (j, dvname) in deriv_var_names.into_iter().enumerate() {
                let dlabel = format!("derivative of mean function w.r.t {}", term_names_for_labels[j]);
                write_np_col(
                    ds_mut,
                    dvname,
                    dlabel,
                    std::mem::take(&mut pred_deriv_cols[j]),
                    pred_replace,
                )?;
            }
        }
        ee_commit_eclass_only(
            self,
            &names,
            &coefs,
            &vcov,
            sample_mask,
            None,
            eres,
            vec![("bwidth".to_string(), bw_mat)],
        );
        Ok(())
    }

    fn exec_npregress_series(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("npregress series", options);
        let basis_prefix = opts.value(&["basis"]);
        let rescale_prefix = opts.value(&["rescale"]);
        let knots_opt = opts.value(&["knots"]);
        let bspline_opt = opts.value(&["bspline", "spline"]);
        opts.accept_flag(&["nolog", "aequations", "coeflegend"]);
        opts.accept_value(&["level", "l", "vce", "nointeract", "asis", "polynomial", "criterion"]);
        opts.finish()?;

        let degree: usize = bspline_opt
            .and_then(|s| s.trim().parse::<usize>().ok())
            .unwrap_or(3)
            .clamp(1, 5);
        let fixed_knots: Option<usize> = knots_opt.and_then(|s| s.trim().parse::<usize>().ok());

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "npregress series requires depvar and indepvars"));
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let depvar_col = ds.column_index(depvar)?;
        let depvar_name = ds.variables[depvar_col].name.clone();
        // Parse continuous covariate (first non-i. token) and optional factor covariates (`i.var`)
        let mut cont_col_opt: Option<usize> = None;
        let mut cont_name = String::new();
        let mut fac_cols: Vec<usize> = Vec::new();
        let mut fac_names: Vec<String> = Vec::new();
        for tok in rhs_tokens {
            let t = tok.trim();
            let low = t.to_ascii_lowercase();
            if let Some(rest_v) = low.strip_prefix("i.") {
                let vn = &t[2..rest_v.len() + 2];
                let ci = ds.column_index(vn)?;
                fac_cols.push(ci);
                fac_names.push(ds.variables[ci].name.clone());
            } else {
                let vn = if let Some(rest_v) = low.strip_prefix("c.") {
                    &t[2..rest_v.len() + 2]
                } else {
                    t
                };
                let ci = ds.column_index(vn)?;
                if cont_col_opt.is_none() {
                    cont_col_opt = Some(ci);
                    cont_name = ds.variables[ci].name.clone();
                } else {
                    fac_cols.push(ci);
                    fac_names.push(ds.variables[ci].name.clone());
                }
            }
        }
        let x_col = cont_col_opt.ok_or_else(|| rc_err(100, "npregress series requires a continuous covariate"))?;
        let x_name = cont_name;

        let mut y_vec = Vec::new();
        let mut x_vec = Vec::new();
        let mut f_rows: Vec<Vec<i64>> = Vec::new();
        let mut rows_idx = Vec::new();
        let mut sample_mask = vec![false; ds.row_count()];
        for &r in &row_indices {
            let (Some(yv), Some(xv)) = (
                ds.rows[r][depvar_col].as_number(),
                ds.rows[r][x_col].as_number(),
            ) else {
                continue;
            };
            let mut fv = Vec::with_capacity(fac_cols.len());
            let mut ok = true;
            for &fc in &fac_cols {
                match ds.rows[r][fc].as_number() {
                    Some(v) => fv.push(v.round() as i64),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            sample_mask[r] = true;
            rows_idx.push(r);
            y_vec.push(yv);
            x_vec.push(xv);
            f_rows.push(fv);
        }
        let n_obs = y_vec.len();
        if n_obs < degree + 4 {
            return Err(rc_err(2001, "insufficient observations for npregress series"));
        }

        // Collect unique sorted factor-combination cells for full interaction `B * fac_cells`
        let mut cell_keys: Vec<Vec<i64>> = f_rows.clone();
        cell_keys.sort();
        cell_keys.dedup();
        if cell_keys.is_empty() {
            cell_keys.push(Vec::new());
        }
        let n_cells = cell_keys.len();
        let obs_cell: Vec<usize> = f_rows
            .iter()
            .map(|fv| cell_keys.binary_search(fv).unwrap_or(0))
            .collect();

        let xmin = x_vec.iter().copied().fold(f64::INFINITY, f64::min);
        let xmax = x_vec.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let span = (xmax - xmin).max(1e-12);
        let u_vec: Vec<f64> = x_vec.iter().map(|&v| ((v - xmin) / span).clamp(0.0, 1.0)).collect();

        // Build B-spline knot vector with `n_int` interior quantile knots on [0, 1]
        let make_knots = |n_int: usize| -> Vec<f64> {
            let mut u_sorted = u_vec.clone();
            u_sorted.sort_by(f64::total_cmp);
            let mut t = vec![0.0; degree + 1];
            for k in 1..=n_int {
                let q = k as f64 / (n_int + 1) as f64;
                let h = q * (n_obs - 1) as f64;
                let lo = h.floor() as usize;
                let hi = (lo + 1).min(n_obs - 1);
                let frac = h - lo as f64;
                t.push(u_sorted[lo] + frac * (u_sorted[hi] - u_sorted[lo]));
            }
            t.extend(std::iter::repeat_n(1.0, degree + 1));
            t
        };

        let eval_bspline_and_deriv = |u: f64, knots: &[f64]| -> (Vec<f64>, Vec<f64>) {
            let m = knots.len() - degree - 1;
            let eval_basis = |u_val: f64, deg: usize| -> Vec<f64> {
                let n0 = knots.len() - 1;
                let mut b = vec![0.0; n0];
                if u_val >= knots[n0] {
                    // Right boundary: activate only the unique last non-degenerate span.
                    for j in (0..n0).rev() {
                        if knots[j] < knots[j + 1] {
                            b[j] = 1.0;
                            break;
                        }
                    }
                } else {
                    for j in 0..n0 {
                        if knots[j] <= u_val && u_val < knots[j + 1] {
                            b[j] = 1.0;
                            break;
                        }
                    }
                }
                for d in 1..=deg {
                    let mut bn = vec![0.0; n0 - d];
                    for j in 0..(n0 - d) {
                        let d1 = knots[j + d] - knots[j];
                        let d2 = knots[j + d + 1] - knots[j + 1];
                        let t1 = if d1 > 1e-15 {
                            (u_val - knots[j]) / d1 * b[j]
                        } else {
                            0.0
                        };
                        let t2 = if d2 > 1e-15 {
                            (knots[j + d + 1] - u_val) / d2 * b[j + 1]
                        } else {
                            0.0
                        };
                        bn[j] = t1 + t2;
                    }
                    b = bn;
                }
                b
            };
            let b_vals = eval_basis(u, degree);
            // Analytical derivative: B'_{j,p}(u) = p * (B_{j,p-1}(u)/(t_{j+p}-t_j) - B_{j+1,p-1}(u)/(t_{j+p+1}-t_{j+1}))
            let b_prev = eval_basis(u, degree - 1);
            let mut db = vec![0.0; m];
            for j in 0..m {
                let d1 = knots[j + degree] - knots[j];
                let d2 = knots[j + degree + 1] - knots[j + 1];
                let t1 = if d1 > 1e-15 { b_prev[j] / d1 } else { 0.0 };
                let t2 = if d2 > 1e-15 { b_prev[j + 1] / d2 } else { 0.0 };
                db[j] = (degree as f64) * (t1 - t2) / span; // chain rule du/dx = 1/span
            }
            (b_vals, db)
        };

        // Select number of interior knots by exact leave-one-out CV criterion.
        // With factor covariates, build full interaction basis `B * cell` per [R] npregress series.
        let fit_for_knots = |n_int: usize| -> KnotFit {
            let knots = make_knots(n_int);
            let m_spl = knots.len() - degree - 1;
            let nb = m_spl * n_cells;
            let mut z_mat = Vec::with_capacity(n_obs);
            let mut dz_mat = Vec::with_capacity(n_obs);
            for (i, &u) in u_vec.iter().enumerate() {
                let (b, db) = eval_bspline_and_deriv(u, &knots);
                if n_cells == 1 {
                    z_mat.push(b);
                    dz_mat.push(db);
                } else {
                    let mut zrow = vec![0.0; nb];
                    let mut dzrow = vec![0.0; nb];
                    let off = obs_cell[i] * m_spl;
                    zrow[off..off + m_spl].copy_from_slice(&b);
                    dzrow[off..off + m_spl].copy_from_slice(&db);
                    z_mat.push(zrow);
                    dz_mat.push(dzrow);
                }
            }
            let mut ztz = vec![vec![0.0; nb]; nb];
            let mut zty = vec![0.0; nb];
            for i in 0..n_obs {
                for a in 0..nb {
                    let za = z_mat[i][a];
                    if za == 0.0 {
                        continue;
                    }
                    zty[a] += za * y_vec[i];
                    for b in 0..nb {
                        let zb = z_mat[i][b];
                        if zb != 0.0 {
                            ztz[a][b] += za * zb;
                        }
                    }
                }
            }
            let inv = invert_matrix(&ztz).ok()?;
            let beta = solve_linear_system(&ztz, &zty).ok()?;
            // Exact LOO-CV = (1/n) sum_i ((y_i - yhat_i) / (1 - h_ii))^2
            let mut cv = 0.0;
            for i in 0..n_obs {
                let yhat: f64 = z_mat[i].iter().zip(&beta).map(|(z, b)| z * b).sum();
                let mut hii = 0.0;
                for a in 0..nb {
                    let za = z_mat[i][a];
                    if za == 0.0 {
                        continue;
                    }
                    for b in 0..nb {
                        let zb = z_mat[i][b];
                        if zb != 0.0 {
                            hii += za * inv[a][b] * zb;
                        }
                    }
                }
                let e = (y_vec[i] - yhat) / (1.0 - hii).max(1e-6);
                cv += e * e / n_obs as f64;
            }
            Some((knots, beta, inv, z_mat, dz_mat, cv))
        };

        let (best_k, best_res) = if let Some(fk) = fixed_knots {
            (fk, fit_for_knots(fk).ok_or_else(|| "singular B-spline basis".to_string())?)
        } else {
            let mut best: Option<(usize, _, f64)> = None;
            for k in 1..=8 {
                if let Some(res) = fit_for_knots(k) {
                    let cv = res.5;
                    if best.as_ref().is_none_or(|b| cv < b.2) {
                        best = Some((k, res, cv));
                    }
                }
            }
            let (bk, bres, _) = best.ok_or_else(|| "failed to fit B-spline basis".to_string())?;
            (bk, bres)
        };
        let (knots, beta, inv_ztz, z_mat, dz_mat, _cv) = best_res;
        let nb = beta.len();

        // Robust HC1 covariance for spline coefficients
        let mut meat = vec![vec![0.0; nb]; nb];
        for i in 0..n_obs {
            let yhat: f64 = z_mat[i].iter().zip(&beta).map(|(z, b)| z * b).sum();
            let e = y_vec[i] - yhat;
            let e2 = e * e;
            for a in 0..nb {
                for b in 0..nb {
                    meat[a][b] += e2 * z_mat[i][a] * z_mat[i][b];
                }
            }
        }
        let v_beta = sandwich_matrix(&inv_ztz, &meat, n_obs as f64 / n_obs.saturating_sub(nb).max(1) as f64);

        // Average marginal effect & delta-method SE
        let mut d_bar = vec![0.0; nb];
        for row in dz_mat.iter().take(n_obs) {
            for (d, x) in d_bar.iter_mut().zip(row) {
                *d += x / n_obs as f64;
            }
        }
        let ame: f64 = d_bar.iter().zip(&beta).map(|(d, b)| d * b).sum();
        let mut var_ame = 0.0;
        for a in 0..nb {
            for b in 0..nb {
                var_ame += d_bar[a] * v_beta[a][b] * d_bar[b];
            }
        }
        let se_ame = var_ame.max(0.0).sqrt();

        // Collect factor value labels before mutating dataset
        let fac_val_labels: Vec<HashMap<i64, String>> = fac_cols
            .iter()
            .map(|&fc| {
                let mut map = HashMap::new();
                let vl_name = &ds.variables[fc].value_label;
                if !vl_name.is_empty() {
                    if let Some(set) = ds.value_labels.iter().find(|s| s.name() == vl_name) {
                        for entry in set.entries() {
                            map.insert(entry.value() as i64, entry.label().to_string());
                        }
                    }
                }
                map
            })
            .collect();

        // Persist default system variables (`__x1rs`, `_x1__b1..`) or custom `basis(stub)` / `rescale(stub)`
        {
            let use_defaults = basis_prefix.is_none() && rescale_prefix.is_none();
            let b_stub = basis_prefix.as_deref().or(if use_defaults { Some("_x1__b") } else { None });
            let r_var_name = if let Some(ref rpref) = rescale_prefix {
                Some(format!("{rpref}1"))
            } else if use_defaults {
                Some("__x1rs".to_string())
            } else {
                None
            };
            let ds_mut = self.dataset.as_mut().unwrap();
            let nr = ds_mut.row_count();
            let set_or_add = |ds_m: &mut Dataset, name: String, label: String, vals: Vec<Cell>| {
                if let Some(ci) = ds_m.variable_index(&name) {
                    for (row, val) in ds_m.rows.iter_mut().zip(vals) {
                        row[ci] = val;
                    }
                    ds_m.variables[ci].storage_type = VariableType::Double;
                    ds_m.variables[ci].format = "%10.0g".to_string();
                    ds_m.variables[ci].label = label;
                } else {
                    if ds_m.add_variable(name, VariableType::Double, vals).is_ok() {
                        if let Some(meta) = ds_m.variables.last_mut() {
                            meta.label = label;
                        }
                    }
                }
            };
            if let Some(rname) = r_var_name {
                let mut col_vals = vec![Cell::Missing; nr];
                for (i, &r) in rows_idx.iter().enumerate() {
                    col_vals[r] = Cell::Number(u_vec[i]);
                }
                set_or_add(ds_mut, rname, format!("{x_name} rescaled to [0,1]"), col_vals);
            }
            if let Some(bpref) = b_stub {
                let z_cols: Vec<Vec<f64>> = (0..nb)
                    .map(|j| z_mat.iter().map(|row| row[j]).collect())
                    .collect();
                for (j, col) in z_cols.iter().enumerate() {
                    let mut col_vals = vec![Cell::Missing; nr];
                    for (i, &r) in rows_idx.iter().enumerate() {
                        col_vals[r] = Cell::Number(col[i]);
                    }
                    set_or_add(
                        ds_mut,
                        format!("{bpref}{}", j + 1),
                        format!("Basis term {} for {x_name}", j + 1),
                        col_vals,
                    );
                }
            }
        }

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            println!(
                "{:<48}Number of obs   = {:>7}",
                "Cubic B-spline estimation", obs_s
            );
            println!(
                "{:<48}Number of knots = {:>7}",
                "Criterion: cross-validation", best_k
            );
            let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            let lvl_txt = ee_fmt_level(self.level);
            let z = if se_ame > 0.0 { ame / se_ame } else { 0.0 };
            let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
            println!("{}", "-".repeat(78));
            println!(
                "{depvar_name:>12}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                "Effect", "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            println!(
                "{x_name:>12}   {} {} {:>7.2} {:>8.3}   {} {}",
                ee_fmt_num_col(ame, 11),
                ee_fmt_num_col(se_ame, 10),
                z,
                pv,
                ee_fmt_num_col(ame - zcrit * se_ame, 10),
                ee_fmt_num_col(ame + zcrit * se_ame, 10)
            );
            // Print factor covariate average contrast rows (level vs base level)
            let m_spl = knots.len() - degree - 1;
            let trunc_label = |s: &str, max_len: usize| -> String {
                if s.chars().count() <= max_len {
                    s.to_string()
                } else {
                    let take = max_len.saturating_sub(2);
                    let mut out: String = s.chars().take(take).collect();
                    out.push_str("..");
                    out
                }
            };
            for (fk, fname) in fac_names.iter().enumerate() {
                let mut levels: Vec<i64> = f_rows.iter().map(|r| r[fk]).collect();
                levels.sort();
                levels.dedup();
                if levels.len() < 2 {
                    continue;
                }
                let base_lv = levels[0];
                let vl_map = &fac_val_labels[fk];
                let lbl_for = |lv: i64| -> String {
                    vl_map.get(&lv).cloned().unwrap_or_else(|| lv.to_string())
                };
                let base_lbl = trunc_label(&lbl_for(base_lv), 10);
                println!("{:>12} |", fname);
                for &lv in &levels[1..] {
                    let mut g = vec![0.0_f64; nb];
                    let mut count_valid = 0usize;
                    for i in 0..n_obs {
                        let mut key_v = f_rows[i].clone();
                        key_v[fk] = lv;
                        let mut key_0 = f_rows[i].clone();
                        key_0[fk] = base_lv;
                        if let (Ok(cv), Ok(c0)) = (cell_keys.binary_search(&key_v), cell_keys.binary_search(&key_0)) {
                            let src_off = obs_cell[i] * m_spl;
                            let off_v = cv * m_spl;
                            let off_0 = c0 * m_spl;
                            for j in 0..m_spl {
                                let bj = z_mat[i][src_off + j];
                                g[off_v + j] += bj;
                                g[off_0 + j] -= bj;
                            }
                            count_valid += 1;
                        }
                    }
                    if count_valid == 0 {
                        continue;
                    }
                    let denom = count_valid as f64;
                    for gj in &mut g {
                        *gj /= denom;
                    }
                    let est: f64 = g.iter().zip(&beta).map(|(a, b)| a * b).sum();
                    let mut var_e = 0.0;
                    for a in 0..nb {
                        if g[a] == 0.0 {
                            continue;
                        }
                        for b in 0..nb {
                            if g[b] != 0.0 {
                                var_e += g[a] * v_beta[a][b] * g[b];
                            }
                        }
                    }
                    let se_e = var_e.max(0.0).sqrt();
                    let z_e = if se_e > 0.0 { est / se_e } else { 0.0 };
                    let pv_e = 2.0 * (1.0 - normal_cdf(z_e.abs()));
                    let lv_lbl = trunc_label(&lbl_for(lv), 10);
                    let line1 = format!("({lv_lbl} vs ");
                    let line2 = format!("{base_lbl})");
                    println!("{line1:>12} |");
                    println!(
                        "{line2:>12}   {} {} {:>7.2} {:>8.3}   {} {}",
                        ee_fmt_num_col(est, 11),
                        ee_fmt_num_col(se_e, 10),
                        z_e,
                        pv_e,
                        ee_fmt_num_col(est - zcrit * se_e, 10),
                        ee_fmt_num_col(est + zcrit * se_e, 10)
                    );
                }
            }
            println!("{}", "-".repeat(78));
        }

        let names = vec![format!("Effect:{x_name}")];
        let coefs = vec![ame];
        let vcov = vec![vec![se_ame * se_ame]];
        let mut eres = HashMap::new();
        eres.insert("cmd".to_string(), Cell::String("npregress".to_string()));
        eres.insert("subcmd".to_string(), Cell::String("series".to_string()));
        eres.insert("cmdline".to_string(), Cell::String(format!("npregress series {rest}")));
        eres.insert("depvar".to_string(), Cell::String(depvar_name));
        eres.insert("indepvars".to_string(), Cell::String(x_name));
        eres.insert("N".to_string(), Cell::Number(n_obs as f64));
        eres.insert("knots".to_string(), Cell::Number(best_k as f64));
        eres.insert("series_degree".to_string(), Cell::Number(degree as f64));
        eres.insert("series_xmin".to_string(), Cell::Number(xmin));
        eres.insert("series_xmax".to_string(), Cell::Number(xmax));
        eres.insert("series_ncells".to_string(), Cell::Number(n_cells as f64));
        eres.insert("series_facvars".to_string(), Cell::String(fac_names.join(" ")));
        let cell_counts_mat = {
            let mut counts = vec![0.0_f64; n_cells];
            for &ci in &obs_cell {
                counts[ci] += 1.0;
            }
            StataMatrix {
                rows: 1,
                cols: n_cells,
                data: counts,
                row_names: vec!["w".to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: (1..=n_cells).map(|i| format!("c{i}")).collect(),
                col_eqs: vec!["_".to_string(); n_cells],
            }
        };
        let k_len = knots.len();
        let k_mat = StataMatrix {
            rows: 1,
            cols: k_len,
            data: knots,
            row_names: vec!["knots".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: (1..=k_len).map(|i| format!("k{i}")).collect(),
            col_eqs: vec!["_".to_string(); k_len],
        };
        let b_spl = StataMatrix {
            rows: 1,
            cols: nb,
            data: beta,
            row_names: vec!["b".to_string()],
            row_eqs: vec!["_".to_string()],
            col_names: (1..=nb).map(|i| format!("b{i}")).collect(),
            col_eqs: vec!["_".to_string(); nb],
        };
        let mut v_data = Vec::with_capacity(nb * nb);
        for row in &v_beta {
            v_data.extend_from_slice(row);
        }
        let v_spl = StataMatrix {
            rows: nb,
            cols: nb,
            data: v_data,
            row_names: (1..=nb).map(|i| format!("b{i}")).collect(),
            row_eqs: vec!["_".to_string(); nb],
            col_names: (1..=nb).map(|i| format!("b{i}")).collect(),
            col_eqs: vec!["_".to_string(); nb],
        };
        ee_commit_eclass_only(
            self,
            &names,
            &coefs,
            &vcov,
            sample_mask,
            None,
            eres,
            vec![
                ("knots_vec".to_string(), k_mat),
                ("b_series".to_string(), b_spl),
                ("V_series".to_string(), v_spl),
                ("series_cell_counts".to_string(), cell_counts_mat),
            ],
        );
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// 19. mfp (Multivariable fractional polynomial model selection)
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_mfp(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some((prefix_raw, cmd_raw)) = find_top_level_char(rest, ':').map(|i| (&rest[..i], &rest[i + 1..])) else {
            return Err(rc_err(198, "mfp requires ':' followed by an estimation command"));
        };
        let (_, mfp_opts) = split_comma(prefix_raw);
        let mut alpha = 0.05_f64;
        let mut select_default = 1.0_f64;
        let mut select_map: HashMap<String, f64> = HashMap::new();
        let mut df_map: HashMap<String, usize> = HashMap::new();
        let mut df_default: usize = 4;
        let mut xpowers_map: HashMap<String, Vec<f64>> = HashMap::new();
        let mut default_powers: Vec<f64> = vec![-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 3.0];
        let mut zero_vars: Vec<String> = Vec::new();
        let mut catzero_vars: Vec<String> = Vec::new();
        let mut max_cycles = 5usize;

        for opt in split_option_tokens(mfp_opts) {
            if let Some(inner) = parse_paren_option(&opt, &["alpha"]) {
                alpha = inner.trim().parse::<f64>().unwrap_or(0.05);
            } else if let Some(inner) = parse_paren_option(&opt, &["select", "sel"]) {
                for tok in inner.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()) {
                    if let Some((v, p_s)) = tok.split_once(':') {
                        if let Ok(pv) = p_s.trim().parse::<f64>() {
                            select_map.insert(v.trim().to_ascii_lowercase(), pv);
                        }
                    } else if let Ok(pv) = tok.parse::<f64>() {
                        select_default = pv;
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                for tok in inner.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()) {
                    if let Some((v, d_s)) = tok.split_once(':') {
                        if let Ok(dv) = d_s.trim().parse::<usize>() {
                            df_map.insert(v.trim().to_ascii_lowercase(), dv);
                        }
                    } else if let Ok(dv) = tok.parse::<usize>() {
                        df_default = dv;
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["xpowers", "xp"]) {
                // e.g. `x5e:0.5 1 2 3`
                if let Some((v, ps)) = inner.split_once(':') {
                    let pvals: Vec<f64> = ps
                        .split_whitespace()
                        .filter_map(|s| s.parse::<f64>().ok())
                        .collect();
                    if !pvals.is_empty() {
                        xpowers_map.insert(v.trim().to_ascii_lowercase(), pvals);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["powers"]) {
                let pvals: Vec<f64> = inner
                    .split_whitespace()
                    .filter_map(|s| s.parse::<f64>().ok())
                    .collect();
                if !pvals.is_empty() {
                    default_powers = pvals;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["zero"]) {
                for tok in inner.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()) {
                    zero_vars.push(tok.trim().to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["catzero"]) {
                for tok in inner.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()) {
                    catzero_vars.push(tok.trim().to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cycles"]) {
                max_cycles = inner.trim().parse::<usize>().unwrap_or(5).max(1);
            }
        }

        let (subcmd_raw, sub_after) = split_word(cmd_raw.trim());
        let subcmd = subcmd_raw.to_ascii_lowercase();
        let (sub_main, sub_opts) = split_comma(sub_after);
        let (varlist_s, qualifiers) = split_qualifiers(sub_main)?;
        let tokens = split_names(&varlist_s);
        if tokens.is_empty() {
            return Err(rc_err(100, "mfp subcommand requires variables"));
        }
        let is_stcox = subcmd == "stcox";
        let (depvar_opt, rhs_vars): (Option<String>, Vec<String>) = if is_stcox {
            (None, tokens)
        } else {
            (Some(tokens[0].clone()), tokens[1..].to_vec())
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let st_t_col = if is_stcox { ds.variable_index("_t") } else { None };
        let st_d_col = if is_stcox { ds.variable_index("_d") } else { None };
        let st_t0_col = if is_stcox { ds.variable_index("_t0") } else { None };
        let st_st_col = if is_stcox { ds.variable_index("_st") } else { None };
        let dep_col = match &depvar_opt {
            Some(dv) => Some(ds.column_index(dv)?),
            None => None,
        };

        // Resolve zero() / catzero() variable lists canonically and verify membership in varlist
        let mut zero_set: std::collections::HashSet<String> = std::collections::HashSet::new();
        for tok in &zero_vars {
            let c = ds.column_index(tok)?;
            zero_set.insert(ds.variables[c].name.to_ascii_lowercase());
        }
        let mut catzero_set: std::collections::HashSet<String> = std::collections::HashSet::new();
        for tok in &catzero_vars {
            let c = ds.column_index(tok)?;
            let low = ds.variables[c].name.to_ascii_lowercase();
            zero_set.insert(low.clone());
            catzero_set.insert(low);
        }
        if !zero_set.is_empty() {
            let rhs_lows: std::collections::HashSet<String> = rhs_vars
                .iter()
                .filter_map(|vn| ds.column_index(vn).ok())
                .map(|c| ds.variables[c].name.to_ascii_lowercase())
                .collect();
            for vn in &zero_set {
                if !rhs_lows.contains(vn) {
                    return Err(rc_err(
                        198,
                        format!("variable {vn} in zero()/catzero() not found in varlist"),
                    ));
                }
            }
        }

        // Determine variable scaling, shifts, df, select_p, and allowed power sets
        #[derive(Clone)]
        struct FpVar {
            name: String,
            col: usize,
            df: usize,
            sel_p: f64,
            powers: Vec<f64>,
            shift: f64,
            scale: f64,
            mean_scaled: f64,
            zero: bool,
            catzero: bool,
            active: bool,
            chosen_powers: Vec<f64>, // empty = omitted, [1.0] = linear, [p] = FP1, [p1, p2] = FP2
        }

        let mut vars = Vec::new();
        for vn in &rhs_vars {
            let col = ds.column_index(vn)?;
            let canon = ds.variables[col].name.clone();
            let low = canon.to_ascii_lowercase();
            let is_catzero = catzero_set.contains(&low);
            let is_zero = is_catzero || zero_set.contains(&low);
            let mut vals: Vec<f64> = row_indices
                .iter()
                .filter_map(|&r| ds.rows[r][col].as_number())
                .collect();
            let mut uniq = vals.clone();
            uniq.sort_by(f64::total_cmp);
            uniq.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
            let default_v_df = if uniq.len() <= 5 { 1 } else { df_default };
            let df = df_map.get(&low).copied().unwrap_or(default_v_df);
            let sel_p = select_map.get(&low).copied().unwrap_or(select_default);
            let powers = xpowers_map
                .get(&low)
                .cloned()
                .unwrap_or_else(|| default_powers.clone());
            let (shift, scale, mean_s) = if is_zero {
                let mut pos_vals: Vec<f64> = vals.iter().copied().filter(|&v| v > 0.0).collect();
                pos_vals.sort_by(f64::total_cmp);
                let min_p = pos_vals.first().copied().unwrap_or(1.0);
                let max_p = pos_vals.last().copied().unwrap_or(1.0);
                let range = (max_p - min_p).max(1.0);
                let scale = 10_f64.powi(range.log10().floor() as i32).max(1e-6);
                let mean_s = if pos_vals.is_empty() {
                    1.0
                } else {
                    pos_vals.iter().map(|&v| v / scale).sum::<f64>() / pos_vals.len() as f64
                };
                (0.0, scale, mean_s)
            } else {
                vals.sort_by(f64::total_cmp);
                let min_v = vals.first().copied().unwrap_or(1.0);
                let max_v = vals.last().copied().unwrap_or(1.0);
                let shift = if min_v <= 0.0 { 1.0 - min_v } else { 0.0 };
                let range = (max_v - min_v).max(1.0);
                let scale = 10_f64.powi(range.log10().floor() as i32).max(1e-6);
                let mean_s = vals.iter().map(|&v| (v + shift) / scale).sum::<f64>()
                    / vals.len().max(1) as f64;
                (shift, scale, mean_s)
            };
            vars.push(FpVar {
                name: canon,
                col,
                df,
                sel_p,
                powers,
                shift,
                scale,
                mean_scaled: mean_s.max(1e-12),
                zero: is_zero,
                catzero: is_catzero,
                active: true,
                chosen_powers: vec![1.0],
            });
        }

        // Helper to compute deviance = -2 * ll for a given vector of (var, powers)
        let eval_fp_col = |fv: &FpVar, r: usize, p: f64, is_repeat: bool| -> Option<f64> {
            let x = ds.rows[r][fv.col].as_number()?;
            if fv.zero && x <= 0.0 {
                return Some(0.0);
            }
            let xs = ((x + fv.shift) / fv.scale).max(1e-12);
            let xm = fv.mean_scaled;
            let base = if p == 0.0 {
                xs.ln() - xm.ln()
            } else {
                xs.powf(p) - xm.powf(p)
            };
            if is_repeat {
                if p == 0.0 {
                    Some(xs.ln() * xs.ln() - xm.ln() * xm.ln())
                } else {
                    Some(xs.powf(p) * xs.ln() - xm.powf(p) * xm.ln())
                }
            } else {
                Some(base)
            }
        };

        // Temporarily construct augmented columns for any candidate model and compute deviance
        let fit_deviance = |spec: &[FpVar]| -> Option<f64> {
            let mut work_ds = ds.clone();
            let mut rhs_names = Vec::new();
            let nr = work_ds.row_count();
            for fv in spec {
                if !fv.active || fv.chosen_powers.is_empty() {
                    continue;
                }
                if fv.catzero {
                    let zname = format!("__mfp_{}_z", fv.name);
                    let mut zvals = vec![Cell::Missing; nr];
                    for &r in &row_indices {
                        if let Some(x) = ds.rows[r][fv.col].as_number() {
                            zvals[r] = Cell::Number(if x <= 0.0 { 1.0 } else { 0.0 });
                        }
                    }
                    let _ = work_ds.add_variable(zname.clone(), VariableType::Byte, zvals);
                    rhs_names.push(zname);
                }
                if !fv.zero && fv.chosen_powers.len() == 1 && (fv.chosen_powers[0] - 1.0).abs() < 1e-12 {
                    rhs_names.push(fv.name.clone());
                } else {
                    for (pi, &pw) in fv.chosen_powers.iter().enumerate() {
                        let is_rep = pi == 1 && (pw - fv.chosen_powers[0]).abs() < 1e-12;
                        let cname = format!("__mfp_{}_{}", fv.name, pi + 1);
                        let mut cvals = vec![Cell::Missing; nr];
                        for &r in &row_indices {
                            if let Some(v) = eval_fp_col(fv, r, pw, is_rep) {
                                cvals[r] = Cell::Number(v);
                            }
                        }
                        let _ = work_ds.add_variable(cname.clone(), VariableType::Double, cvals);
                        rhs_names.push(cname);
                    }
                }
            }
            if rhs_names.is_empty() {
                return None;
            }
            let (tnames, terms) = expand_rhs_design(&work_ds, &rhs_names, &row_indices).ok()?;
            let fitted = if is_stcox {
                crate::regression::fit_stcox(
                    &work_ds,
                    st_t_col?,
                    st_t0_col,
                    st_d_col?,
                    st_st_col,
                    tnames,
                    terms,
                    &row_indices,
                    false,
                    VceMode::Oim,
                )
                .ok()?
            } else {
                let dc = dep_col?;
                let dname = work_ds.variables[dc].name.clone();
                match subcmd.as_str() {
                    "logit" | "logistic" => crate::regression::fit_binary_mle(
                        &work_ds,
                        &dname,
                        &rhs_names,
                        &mask,
                        false,
                        VceMode::Oim,
                        ModelKind::Logit,
                        None,
                    )
                    .ok()?,
                    "probit" => crate::regression::fit_binary_mle(
                        &work_ds,
                        &dname,
                        &rhs_names,
                        &mask,
                        false,
                        VceMode::Oim,
                        ModelKind::Probit,
                        None,
                    )
                    .ok()?,
                    "poisson" => crate::regression::fit_poisson_mle(
                        &work_ds,
                        dc,
                        dname,
                        tnames,
                        terms,
                        &row_indices,
                        false,
                        VceMode::Oim,
                        None,
                        None,
                        false,
                    )
                    .ok()?,
                    _ => crate::regression::fit_ols(
                        &work_ds,
                        &dname,
                        &rhs_names,
                        &mask,
                        false,
                        VceMode::Ols,
                        None,
                    )
                    .ok()?,
                }
            };
            fitted.ll.map(|l| -2.0 * l).or_else(|| {
                if fitted.rss > 0.0 && fitted.n_obs > 0 {
                    Some(fitted.n_obs as f64 * (fitted.rss / fitted.n_obs as f64).ln())
                } else {
                    None
                }
            })
        };

        let fp_df = |active: bool, pws: &[f64], is_catzero: bool| -> usize {
            if !active || pws.is_empty() {
                0
            } else {
                let base = if pws.len() == 1 && (pws[0] - 1.0).abs() < 1e-12 {
                    1
                } else {
                    pws.len() * 2
                };
                base + if is_catzero { 1 } else { 0 }
            }
        };
        let fmt_pow = |p: f64| -> String { coef_table::fmt_g(p, 6) };
        let fmt_pow_list = |pws: &[f64]| -> String {
            pws.iter().map(|&p| fmt_pow(p)).collect::<Vec<_>>().join(" ")
        };

        // Determine xorder(+) processing order: most significant linear term first
        // using LR deviance difference against the full linear model.
        let mut proc_order: Vec<usize> = (0..vars.len()).collect();
        let dev_init = fit_deviance(&vars);
        if let Some(dev_full) = dev_init {
            let mut pvals: Vec<(usize, f64)> = Vec::with_capacity(vars.len());
            for vi in 0..vars.len() {
                let mut sp_drop = vars.clone();
                sp_drop[vi].active = false;
                let df_drop = if vars[vi].catzero { 2.0 } else { 1.0 };
                let pv = fit_deviance(&sp_drop)
                    .map(|d| chi2_sf((d - dev_full).max(0.0), df_drop))
                    .unwrap_or(1.0);
                pvals.push((vi, pv));
            }
            pvals.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
            proc_order = pvals.into_iter().map(|(vi, _)| vi).collect();
        }

        if !quiet {
            if let Some(d0) = dev_init {
                println!(
                    "Deviance for model with all terms untransformed = {d0:.3}, {} observations",
                    row_indices.len()
                );
            }
            println!("Variable    Model (vs.)      Deviance    Dev diff.    P       Powers   (vs.)");
            println!();
        }

        // Royston-Altman / closed-test cycle selection algorithm
        let mut converged_cycle = 1usize;
        let mut prev_cycle_dev: Option<f64> = None;
        for cycle in 1..=max_cycles {
            converged_cycle = cycle;
            let mut pws_changed = false;
            let mut df_changed = false;
            for &vi in &proc_order {
                let prev_active = vars[vi].active;
                let prev_pws = vars[vi].chosen_powers.clone();
                let prev_df = fp_df(prev_active, &prev_pws, vars[vi].catzero);
                let extra_df = if vars[vi].catzero { 1.0 } else { 0.0 };

                if vars[vi].df <= 1 {
                    if vars[vi].sel_p >= 1.0 {
                        if !quiet {
                            println!(
                                "[{} included with {} df in model]",
                                vars[vi].name, vars[vi].df
                            );
                        }
                        continue;
                    }
                    let mut sp_in = vars.clone();
                    sp_in[vi].active = true;
                    sp_in[vi].chosen_powers = vec![1.0];
                    let mut sp_out = vars.clone();
                    sp_out[vi].active = false;
                    if let (Some(d_in), Some(d_out)) = (fit_deviance(&sp_in), fit_deviance(&sp_out)) {
                        let diff = (d_out - d_in).max(0.0);
                        let pv = chi2_sf(diff, 1.0 + extra_df);
                        let keep = pv <= vars[vi].sel_p;
                        vars[vi].active = keep;
                        vars[vi].chosen_powers = if keep { vec![1.0] } else { Vec::new() };
                        if !quiet {
                            let star = if keep { "*" } else { " " };
                            println!(
                                "{:<11} null    Lin.     {:>8.3}  {:>8.3}  {:>5.3}{}   .        1",
                                vars[vi].name, d_out, diff, pv, star
                            );
                            let (fdev, fpstr) = if keep { (d_in, "1") } else { (d_out, ".") };
                            println!(
                                "{:<11} Final            {:>8.3}                         {fpstr}",
                                "", fdev
                            );
                        }
                    }
                    if vars[vi].active != prev_active || vars[vi].chosen_powers != prev_pws {
                        pws_changed = true;
                    }
                    if fp_df(vars[vi].active, &vars[vi].chosen_powers, vars[vi].catzero) != prev_df {
                        df_changed = true;
                    }
                    continue;
                }

                // Candidate: null (omitted)
                let mut sp_null = vars.clone();
                sp_null[vi].active = false;
                let dev_null = fit_deviance(&sp_null).unwrap_or(f64::INFINITY);

                // Candidate: linear
                let mut sp_lin = vars.clone();
                sp_lin[vi].active = true;
                sp_lin[vi].chosen_powers = vec![1.0];
                let dev_lin = fit_deviance(&sp_lin).unwrap_or(f64::INFINITY);

                // Candidate: best FP1
                let mut best_fp1 = (f64::INFINITY, 1.0_f64);
                for &pw in &vars[vi].powers {
                    let mut sp = vars.clone();
                    sp[vi].active = true;
                    sp[vi].chosen_powers = vec![pw];
                    if let Some(d) = fit_deviance(&sp) {
                        if d < best_fp1.0 {
                            best_fp1 = (d, pw);
                        }
                    }
                }

                // Candidate: best FP2 (if df >= 4)
                let mut best_fp2 = (f64::INFINITY, vec![1.0, 1.0]);
                if vars[vi].df >= 4 {
                    let pws = vars[vi].powers.clone();
                    for a in 0..pws.len() {
                        for b in a..pws.len() {
                            let mut sp = vars.clone();
                            sp[vi].active = true;
                            sp[vi].chosen_powers = vec![pws[a], pws[b]];
                            if let Some(d) = fit_deviance(&sp) {
                                if d < best_fp2.0 {
                                    best_fp2 = (d, vec![pws[a], pws[b]]);
                                }
                            }
                        }
                    }
                }

                // Closed-test procedure (RA2)
                if vars[vi].df >= 4 && best_fp2.0.is_finite() {
                    let d_vs_null = (dev_null - best_fp2.0).max(0.0);
                    let p_null = chi2_sf(d_vs_null, 4.0 + extra_df);
                    let d_vs_lin = (dev_lin - best_fp2.0).max(0.0);
                    let p_lin = chi2_sf(d_vs_lin, 3.0);
                    let d_vs_fp1 = (best_fp1.0 - best_fp2.0).max(0.0);
                    let p_fp1 = chi2_sf(d_vs_fp1, 2.0);
                    if !quiet {
                        let star = if p_null <= vars[vi].sel_p { "*" } else { " " };
                        println!(
                            "{:<11} null    FP2      {:>8.3}  {:>8.3}  {:>5.3}{}   .        {}",
                            vars[vi].name,
                            dev_null,
                            d_vs_null,
                            p_null,
                            star,
                            fmt_pow_list(&best_fp2.1)
                        );
                        if p_null <= vars[vi].sel_p {
                            println!(
                                "{:<11} Lin.             {:>8.3}  {:>8.3}  {:>5.3}{}   1",
                                "",
                                dev_lin,
                                d_vs_lin,
                                p_lin,
                                if p_lin <= alpha { "+" } else { " " }
                            );
                            println!(
                                "{:<11} FP1              {:>8.3}  {:>8.3}  {:>5.3}{}   {}",
                                "",
                                best_fp1.0,
                                d_vs_fp1,
                                p_fp1,
                                if p_fp1 <= alpha { "+" } else { " " },
                                fmt_pow(best_fp1.1)
                            );
                        }
                    }
                    if p_null > vars[vi].sel_p {
                        vars[vi].active = false;
                        vars[vi].chosen_powers.clear();
                    } else if p_lin > alpha {
                        vars[vi].active = true;
                        vars[vi].chosen_powers = vec![1.0];
                    } else if p_fp1 > alpha {
                        vars[vi].active = true;
                        vars[vi].chosen_powers = vec![best_fp1.1];
                    } else {
                        vars[vi].active = true;
                        vars[vi].chosen_powers = best_fp2.1.clone();
                    }
                } else {
                    // df == 2: FP1 vs linear vs null
                    let d_vs_null = (dev_null - best_fp1.0).max(0.0);
                    let p_null = chi2_sf(d_vs_null, 2.0 + extra_df);
                    let d_vs_lin = (dev_lin - best_fp1.0).max(0.0);
                    let p_lin = chi2_sf(d_vs_lin, 1.0);
                    if !quiet {
                        let star = if p_null <= vars[vi].sel_p { "*" } else { " " };
                        println!(
                            "{:<11} null    FP1      {:>8.3}  {:>8.3}  {:>5.3}{}   .        {}",
                            vars[vi].name,
                            dev_null,
                            d_vs_null,
                            p_null,
                            star,
                            fmt_pow(best_fp1.1)
                        );
                        if p_null <= vars[vi].sel_p {
                            println!(
                                "{:<11} Lin.             {:>8.3}  {:>8.3}  {:>5.3}{}   1",
                                "",
                                dev_lin,
                                d_vs_lin,
                                p_lin,
                                if p_lin <= alpha { "+" } else { " " }
                            );
                        }
                    }
                    if p_null > vars[vi].sel_p {
                        vars[vi].active = false;
                        vars[vi].chosen_powers.clear();
                    } else if p_lin > alpha {
                        vars[vi].active = true;
                        vars[vi].chosen_powers = vec![1.0];
                    } else {
                        vars[vi].active = true;
                        vars[vi].chosen_powers = vec![best_fp1.1];
                    }
                }
                if !quiet {
                    if vars[vi].active {
                        let final_dev = match vars[vi].chosen_powers.len() {
                            2 => best_fp2.0,
                            1 if (vars[vi].chosen_powers[0] - 1.0).abs() > 1e-12 => best_fp1.0,
                            _ => dev_lin,
                        };
                        let pstr = fmt_pow_list(&vars[vi].chosen_powers);
                        println!(
                            "{:<11} Final            {:>8.3}                         {pstr}",
                            "", final_dev
                        );
                    } else {
                        println!(
                            "{:<11} Final            {:>8.3}                         .",
                            "", dev_null
                        );
                    }
                }
                if vars[vi].active != prev_active || vars[vi].chosen_powers != prev_pws {
                    pws_changed = true;
                }
                if fp_df(vars[vi].active, &vars[vi].chosen_powers, vars[vi].catzero) != prev_df {
                    df_changed = true;
                }
            }
            let end_dev = fit_deviance(&vars);
            let dev_close = match (prev_cycle_dev, end_dev) {
                (Some(pd), Some(cd)) => (pd - cd).abs() < 1.0,
                _ => false,
            };
            // Match Stata mfp convergence: stop when powers are unchanged, or when
            // inclusion status / FP degrees are unchanged and deviance stabilized.
            if !pws_changed || (!df_changed && dev_close) {
                break;
            }
            if !quiet {
                if let Some(ed) = end_dev {
                    println!();
                    println!("End of Cycle {cycle}: Deviance = {ed:>10.3}");
                    println!();
                }
            }
            prev_cycle_dev = end_dev;
        }

        // Generate final `I{first4}__1`, `I{first4}__2` variables in dataset
        let mut final_rhs = Vec::new();
        let mut gen_vars = Vec::new();
        let mut transform_lines: Vec<String> = Vec::new();
        let nr = ds.row_count();
        let mut to_add: Vec<(String, VariableType, Vec<Cell>)> = Vec::new();
        for fv in &vars {
            if !fv.active || fv.chosen_powers.is_empty() {
                continue;
            }
            let short: String = fv.name.chars().take(4).collect();
            if fv.catzero {
                let zname = format!("I{short}__0");
                let mut zvals = vec![Cell::Missing; nr];
                for &r in &row_indices {
                    if let Some(x) = ds.rows[r][fv.col].as_number() {
                        zvals[r] = Cell::Number(if x <= 0.0 { 1.0 } else { 0.0 });
                    }
                }
                transform_lines.push(format!(
                    "-> gen byte {zname} = ({}<=0) if e(sample)",
                    fv.name
                ));
                to_add.push((zname.clone(), VariableType::Byte, zvals));
                final_rhs.push(zname.clone());
                gen_vars.push(zname);
            }
            if !fv.zero
                && fv.chosen_powers.len() == 1
                && (fv.chosen_powers[0] - 1.0).abs() < 1e-12
                && fv.df <= 1
            {
                final_rhs.push(fv.name.clone());
            } else {
                let xm = fv.mean_scaled;
                for (pi, &pw) in fv.chosen_powers.iter().enumerate() {
                    let is_rep = pi == 1 && (pw - fv.chosen_powers[0]).abs() < 1e-12;
                    let gname = format!("I{short}__{}", pi + 1);
                    let mut cvals = vec![Cell::Missing; nr];
                    for &r in &row_indices {
                        if let Some(v) = eval_fp_col(fv, r, pw, is_rep) {
                            cvals[r] = Cell::Number(v);
                        }
                    }
                    let (term_expr, center_val) = if is_rep {
                        if pw == 0.0 {
                            ("ln(X)^2".to_string(), xm.ln() * xm.ln())
                        } else {
                            (
                                format!("X^{}*ln(X)", fmt_pow(pw)),
                                xm.powf(pw) * xm.ln(),
                            )
                        }
                    } else if pw == 0.0 {
                        ("ln(X)".to_string(), xm.ln())
                    } else {
                        (format!("X^{}", fmt_pow(pw)), xm.powf(pw))
                    };
                    let c_expr = if center_val >= 0.0 {
                        format!("-{}", coef_table::fmt_g(center_val, 12))
                    } else {
                        format!("+{}", coef_table::fmt_g(-center_val, 12))
                    };
                    if fv.zero {
                        transform_lines.push(format!(
                            "-> gen double {gname} = cond({}<=0, 0, {term_expr}{c_expr}) if e(sample)",
                            fv.name
                        ));
                    } else {
                        transform_lines.push(format!(
                            "-> gen double {gname} = {term_expr}{c_expr} if e(sample)"
                        ));
                    }
                    to_add.push((gname.clone(), VariableType::Double, cvals));
                    final_rhs.push(gname.clone());
                    gen_vars.push(gname);
                }
                let scale_s = coef_table::fmt_g(fv.scale, 12);
                let shift_s = coef_table::fmt_g(fv.shift, 12);
                if fv.shift != 0.0 || (fv.scale - 1.0).abs() > 1e-12 {
                    let where_expr = if fv.shift == 0.0 {
                        format!("{}/{scale_s}", fv.name)
                    } else if (fv.scale - 1.0).abs() <= 1e-12 {
                        format!("{}+{shift_s}", fv.name)
                    } else {
                        format!("({}+{shift_s})/{scale_s}", fv.name)
                    };
                    transform_lines.push(format!("   (where: X = {where_expr})"));
                }
            }
        }

        if let Some(ds_mut) = self.dataset.as_mut() {
            for (gname, vtype, cvals) in to_add {
                let _ = ds_mut.add_variable(gname, vtype, cvals);
            }
        }

        let dep_label = if is_stcox {
            "_t".to_string()
        } else {
            depvar_opt.clone().unwrap_or_default()
        };

        if !quiet {
            println!();
            println!(
                "Fractional polynomial fitting algorithm converged after {converged_cycle} cycles."
            );
            if !transform_lines.is_empty() {
                println!("Transformations of covariates:");
                for line in &transform_lines {
                    println!("{line}");
                }
            }
            println!();
            println!("Final multivariable fractional polynomial model for {dep_label}");
            println!();
            println!("     Variable             Initial                           Final");
            println!("                   df      Select      Alpha     Status       df      Powers");
            println!("{}", "-".repeat(78));
            for fv in &vars {
                let status = if fv.active && !fv.chosen_powers.is_empty() {
                    "in"
                } else {
                    "out"
                };
                let fdf = fp_df(fv.active, &fv.chosen_powers, fv.catzero);
                let pstr = if status == "in" {
                    fmt_pow_list(&fv.chosen_powers)
                } else {
                    String::new()
                };
                println!(
                    "{:>13}  {:>6}  {:>10.4} {:>10.4}  {:>8}   {:>6}      {pstr}",
                    fv.name, fv.df, fv.sel_p, alpha, status, fdf
                );
            }
            println!("{}", "-".repeat(78));
            println!();
        }

        // Fit and display final estimation command with generated FP variables
        let final_cmd = if is_stcox {
            let opt_part = if sub_opts.trim().is_empty() {
                String::new()
            } else {
                format!(", {sub_opts}")
            };
            format!("stcox {}{opt_part}", final_rhs.join(" "))
        } else {
            let opt_part = if sub_opts.trim().is_empty() {
                String::new()
            } else {
                format!(", {sub_opts}")
            };
            format!(
                "{subcmd} {} {}{opt_part}",
                depvar_opt.as_deref().unwrap_or(""),
                final_rhs.join(" ")
            )
        };
        let _ = self.exec_command_line(&final_cmd, quiet)?;

        // Ensure r(table) is 9 x k (e.g., stcox emits a 6 x k table from build_r_table).
        let need_rt_upgrade = self.r_matrices.get("table").is_some_and(|m| m.rows != 9);
        if need_rt_upgrade {
            if let Some(rt) = self.r_matrices.get("table").cloned() {
                let k = rt.cols;
                if rt.rows >= 2 && k > 0 {
                    let b_slice = &rt.data[0..k];
                    let se_slice = &rt.data[k..2 * k];
                    let t_df = self.e_results.get("df_r").and_then(Cell::as_number);
                    let rt9 = ee_build_r_table_custom(
                        &rt.col_names,
                        b_slice,
                        se_slice,
                        t_df,
                        self.level,
                    );
                    self.r_matrices.insert("table".to_string(), rt9);
                }
            }
        }

        if let Some(Cell::Number(ll)) = self.e_results.get("ll").cloned() {
            let dev = -2.0 * ll;
            if !quiet {
                println!("Deviance = {dev:.3}.");
            }
            self.e_results
                .insert("fp_dev".to_string(), Cell::Number(dev));
        }
        self.e_results
            .insert("fp_cmd".to_string(), Cell::String("fracpoly".to_string()));
        self.e_results
            .insert("fp_cmd2".to_string(), Cell::String("mfp".to_string()));
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("mfp {rest}")));
        self.e_results
            .insert("fp_nx".to_string(), Cell::Number(vars.len() as f64));
        self.e_results
            .insert("fp_depv".to_string(), Cell::String(dep_label));
        self.e_results
            .insert("fp_fvl".to_string(), Cell::String(final_rhs.join(" ")));
        self.e_results
            .insert("fp_opts".to_string(), Cell::String(sub_opts.trim().to_string()));
        for (i, fv) in vars.iter().enumerate() {
            let idx = i + 1;
            let k_str = if fv.active && !fv.chosen_powers.is_empty() {
                fmt_pow_list(&fv.chosen_powers)
            } else {
                ".".to_string()
            };
            self.e_results
                .insert(format!("fp_x{idx}"), Cell::String(fv.name.clone()));
            self.e_results
                .insert(format!("fp_k{idx}"), Cell::String(k_str));
            self.e_results
                .insert(format!("Fp_id{idx}"), Cell::Number(fv.df as f64));
            self.e_results.insert(
                format!("Fp_fd{idx}"),
                Cell::Number(fp_df(fv.active, &fv.chosen_powers, fv.catzero) as f64),
            );
            self.e_results
                .insert(format!("Fp_al{idx}"), Cell::Number(alpha));
            self.e_results
                .insert(format!("Fp_se{idx}"), Cell::Number(fv.sel_p));
        }
        self.e_results
            .insert("fp_subcmd".to_string(), Cell::String(subcmd));
        self.e_results
            .insert("fp_genvars".to_string(), Cell::String(gen_vars.join(" ")));
        // Save per-variable FP specs: `name|shift|scale|mean_x|p1,p2;...`
        let fp_meta: String = vars
            .iter()
            .filter(|fv| fv.active && !fv.chosen_powers.is_empty())
            .map(|fv| {
                let p_s = fv
                    .chosen_powers
                    .iter()
                    .map(|p| format!("{p}"))
                    .collect::<Vec<_>>()
                    .join(",");
                let mut sum_x = 0.0;
                let mut cnt_x = 0usize;
                if let Some(ds_cur) = self.dataset.as_ref() {
                    for &r in &row_indices {
                        if let Some(v) = ds_cur.rows[r][fv.col].as_number() {
                            sum_x += v;
                            cnt_x += 1;
                        }
                    }
                }
                let mean_x = if cnt_x > 0 { sum_x / cnt_x as f64 } else { 0.0 };
                format!("{}|{}|{}|{}|{}", fv.name, fv.shift, fv.scale, mean_x, p_s)
            })
            .collect::<Vec<_>>()
            .join(";");
        self.e_results
            .insert("fp_meta".to_string(), Cell::String(fp_meta));
        Ok(())
    }

    pub(super) fn exec_fracplot(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (spec, _qual) = split_qualifiers(main)?;
        let _xvar = split_names(&spec).into_iter().next();
        Ok(())
    }

    pub(super) fn exec_fracpred(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (spec, _qual) = split_qualifiers(main)?;
        let Some(newvar) = split_names(&spec).into_iter().next() else {
            return Err(rc_err(198, "fracpred requires a new variable name"));
        };
        let mut for_var: Option<String> = None;
        let mut want_stdp = false;
        let mut want_dresid = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "stdp" {
                want_stdp = true;
            } else if low == "dresid" {
                want_dresid = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["for"]) {
                for_var = Some(inner.trim().to_string());
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("option {opt} not implemented in fracpred")));
            }
        }
        let _ = want_dresid;
        let fp_meta = match self.e_results.get("fp_meta") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "last mfp estimates not found")),
        };
        let (b_names, b_data, v_cols, v_data): (Vec<String>, Vec<f64>, usize, Vec<f64>) =
            if let (Some(bm), Some(vm)) = (self.e_matrices.get("b"), self.e_matrices.get("V")) {
                (bm.col_names.clone(), bm.data.clone(), vm.cols, vm.data.clone())
            } else if let Some(ref reg) = self.last_regression {
                let mut vd = Vec::with_capacity(reg.coefs.len() * reg.coefs.len());
                for row in &reg.vcov {
                    vd.extend_from_slice(row);
                }
                (reg.param_names(), reg.coefs.clone(), reg.coefs.len(), vd)
            } else {
                return Err(rc_err(301, "last estimates not found"));
            };

        // Parse matching fp_meta entry for `for_var` (or first active var if omitted)
        let entry = fp_meta
            .split(';')
            .filter(|s| !s.is_empty())
            .find(|s| match &for_var {
                Some(fv) => s.split('|').next().is_some_and(|n| n.eq_ignore_ascii_case(fv)),
                None => true,
            })
            .ok_or_else(|| rc_err(198, "variable not found in mfp model"))?;
        let parts: Vec<&str> = entry.split('|').collect();
        if parts.len() != 5 {
            return Err(rc_err(301, "corrupt fp_meta in e(fp_meta)"));
        }
        let vname = parts[0];
        let shift: f64 = parts[1].parse().unwrap_or(0.0);
        let scale: f64 = parts[2].parse().unwrap_or(1.0);
        let mean_x: f64 = parts[3].parse().unwrap_or(0.0);
        let powers: Vec<f64> = parts[4]
            .split(',')
            .filter_map(|s| s.parse::<f64>().ok())
            .collect();
        let short: String = vname.chars().take(4).collect();
        let col_names: Vec<String> = if powers.len() == 1 && (powers[0] - 1.0).abs() < 1e-12 {
            vec![vname.to_string()]
        } else {
            (1..=powers.len()).map(|k| format!("I{short}__{k}")).collect()
        };
        let p_idxs: Vec<usize> = col_names
            .iter()
            .filter_map(|cn| b_names.iter().position(|n| n.eq_ignore_ascii_case(cn)))
            .collect();
        if p_idxs.len() != powers.len() {
            return Err(rc_err(301, format!("FP terms for {vname} not found in e(b)")));
        }

        let eval_fp_basis = |x: f64, pw: f64, is_rep: bool| -> f64 {
            let xs = ((x + shift) / scale).max(1e-12);
            let b = if pw.abs() < 1e-12 { xs.ln() } else { xs.powf(pw) };
            if is_rep { b * xs.ln() } else { b }
        };

        let vals: Vec<Cell> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let x_col = ds.column_index(vname)?;
            let mut z_mean = Vec::with_capacity(powers.len());
            for (pi, &pw) in powers.iter().enumerate() {
                let is_rep = pi == 1 && (pw - powers[0]).abs() < 1e-12;
                z_mean.push(eval_fp_basis(mean_x, pw, is_rep));
            }
            (0..ds.row_count())
                .map(|r| {
                    let Some(xv) = ds.rows[r][x_col].as_number() else {
                        return Cell::Missing;
                    };
                    let mut z = Vec::with_capacity(powers.len());
                    for (pi, &pw) in powers.iter().enumerate() {
                        let is_rep = pi == 1 && (pw - powers[0]).abs() < 1e-12;
                        z.push(eval_fp_basis(xv, pw, is_rep) - z_mean[pi]);
                    }
                    if want_stdp {
                        let mut var = 0.0_f64;
                        for a in 0..p_idxs.len() {
                            for b in 0..p_idxs.len() {
                                var += z[a] * v_data[p_idxs[a] * v_cols + p_idxs[b]] * z[b];
                            }
                        }
                        Cell::Number(var.max(0.0).sqrt())
                    } else {
                        let mut pred = 0.0_f64;
                        for a in 0..p_idxs.len() {
                            pred += z[a] * b_data[p_idxs[a]];
                        }
                        Cell::Number(pred)
                    }
                })
                .collect()
        };
        let n_miss = vals.iter().filter(|c| c.is_missing()).count();
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        ds_mut.add_variable(newvar, VariableType::Float, vals)?;
        if n_miss > 0 && !quiet {
            println!("({n_miss} missing values generated)");
        }
        Ok(())
    }
}
