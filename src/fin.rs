#![allow(clippy::needless_range_loop, clippy::too_many_arguments, dead_code)]

//! Core numerical engines for Stata 19 Financial Statistics commands:
//! `finreturns`, `finportfolio`, `finsummarize`, `finregress capm`,
//! `estat grstest`, `finregress fmb`, and `finvalrisk` (historical/normal).

use crate::regression::{
    chi2_sf, f_sf, invert_matrix, normal_inv_cdf, solve_linear_system, t_inv_cdf,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReturnKind {
    Simple,
    Ratio,
    Fdiff,
    Log,
    Annual,
    LogAnnual,
}

impl ReturnKind {
    pub fn key(self) -> &'static str {
        match self {
            Self::Simple => "simple",
            Self::Ratio => "ratio",
            Self::Fdiff => "fdiff",
            Self::Log => "log",
            Self::Annual => "annual",
            Self::LogAnnual => "logannual",
        }
    }

    pub fn default_stub(self) -> &'static str {
        match self {
            Self::Simple => "_simple_",
            Self::Ratio => "_ratio_",
            Self::Fdiff => "_fdiff_",
            Self::Log => "_log_",
            Self::Annual => "_annual_",
            Self::LogAnnual => "_logannual_",
        }
    }

    pub fn title_noun(self) -> &'static str {
        match self {
            Self::Simple => "simple",
            Self::Ratio => "ratio",
            Self::Fdiff => "first-difference",
            Self::Log => "log",
            Self::Annual => "annual",
            Self::LogAnnual => "log annual",
        }
    }

    pub fn stlabel(self, varname: &str) -> String {
        match self {
            Self::Simple => format!("Simple returns for {varname}"),
            Self::Ratio => format!("Ratio returns for {varname}"),
            Self::Fdiff => format!("First-difference returns for {varname}"),
            Self::Log => format!("Log returns for {varname}"),
            Self::Annual => format!("Annual returns for {varname}"),
            Self::LogAnnual => format!("Log annual returns for {varname}"),
        }
    }
}

/// Compute a single return value from `(prev, curr)` and optional annualization factor `m`.
pub fn compute_return_value(
    kind: ReturnKind,
    prev: f64,
    curr: f64,
    m: f64,
    mult: Option<f64>,
    add: Option<f64>,
) -> Option<f64> {
    if !prev.is_finite() || !curr.is_finite() {
        return None;
    }
    let raw = match kind {
        ReturnKind::Fdiff => curr - prev,
        ReturnKind::Ratio => {
            if prev == 0.0 {
                return None;
            }
            curr / prev
        }
        ReturnKind::Simple => {
            if prev == 0.0 {
                return None;
            }
            (curr - prev) / prev
        }
        ReturnKind::Log => {
            if prev <= 0.0 || curr <= 0.0 {
                return None;
            }
            (curr / prev).ln()
        }
        ReturnKind::Annual => {
            if prev <= 0.0 || curr < 0.0 {
                return None;
            }
            if curr == 0.0 {
                -1.0
            } else {
                (curr / prev).powf(m) - 1.0
            }
        }
        ReturnKind::LogAnnual => {
            if prev <= 0.0 || curr <= 0.0 {
                return None;
            }
            (curr / prev).ln() * m
        }
    };
    let adj = if let Some(c) = mult {
        raw * c
    } else if let Some(a) = add {
        raw + a
    } else {
        raw
    };
    adj.is_finite().then_some(adj)
}

/// Derive default annualization frequency from Stata time variable display format and delta.
pub fn default_annual_freq(tvar_fmt: &str, delta: f64, ceiling: bool) -> f64 {
    let low = tvar_fmt.trim().to_ascii_lowercase();
    let base = if low.starts_with("%td") || low.starts_with("%-td") || low.starts_with("%tb") || low.starts_with("%-tb") || low == "%d" {
        365.0
    } else if low.starts_with("%tw") || low.starts_with("%-tw") {
        52.0
    } else if low.starts_with("%tm") || low.starts_with("%-tm") {
        12.0
    } else if low.starts_with("%tq") || low.starts_with("%-tq") {
        4.0
    } else if low.starts_with("%th") || low.starts_with("%-th") {
        2.0
    } else {
        1.0
    };
    let d = if delta.is_finite() && delta > 0.0 { delta } else { 1.0 };
    let ratio = base / d;
    if ceiling {
        ratio.ceil().max(1.0)
    } else {
        ratio.floor().max(1.0)
    }
}

// ---------------------------------------------------------------------------
// Shared linear algebra helpers
// ---------------------------------------------------------------------------

pub(crate) fn mat_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter()
        .map(|row| row.iter().zip(x.iter()).map(|(ai, xi)| ai * xi).sum())
        .collect()
}

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

pub(crate) fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let k = if m == 0 { 0 } else { a[0].len() };
    let n = if b.is_empty() { 0 } else { b[0].len() };
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for p in 0..k {
            let aip = a[i][p];
            if aip == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += aip * b[p][j];
            }
        }
    }
    out
}

pub(crate) fn mat_transpose(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let n = if m == 0 { 0 } else { a[0].len() };
    let mut out = vec![vec![0.0; m]; n];
    for i in 0..m {
        for j in 0..n {
            out[j][i] = a[i][j];
        }
    }
    out
}

pub(crate) fn quad_form(x: &[f64], a: &[Vec<f64>]) -> f64 {
    let ax = mat_vec(a, x);
    dot(x, &ax)
}

pub(crate) fn sample_mean_cov(rows: &[Vec<f64>], ddof: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = rows.len();
    let k = rows[0].len();
    let nf = n as f64;
    let mut mu = vec![0.0; k];
    for r in rows {
        for j in 0..k {
            mu[j] += r[j];
        }
    }
    for v in &mut mu {
        *v /= nf;
    }
    let denom = ((n.saturating_sub(ddof)).max(1)) as f64;
    let mut cov = vec![vec![0.0; k]; k];
    for r in rows {
        for i in 0..k {
            let di = r[i] - mu[i];
            for j in i..k {
                cov[i][j] += di * (r[j] - mu[j]);
            }
        }
    }
    for i in 0..k {
        for j in i..k {
            let val = cov[i][j] / denom;
            cov[i][j] = val;
            cov[j][i] = val;
        }
    }
    (mu, cov)
}

/// BFGS unconstrained minimizer with Armijo backtracking line search.
/// Shared by `finportfolio` and `ts_models`.
pub(crate) fn bfgs_minimize<F, G>(
    x0: &[f64],
    f: F,
    g: G,
    max_iter: usize,
    tol: f64,
) -> (Vec<f64>, f64, bool)
where
    F: FnMut(&[f64]) -> f64,
    G: FnMut(&[f64]) -> Vec<f64>,
{
    bfgs_minimize_logged(x0, f, g, max_iter, tol, None)
}

pub(crate) fn bfgs_minimize_logged<F, G>(
    x0: &[f64],
    mut f: F,
    mut g: G,
    max_iter: usize,
    tol: f64,
    mut trace: Option<&mut Vec<f64>>,
) -> (Vec<f64>, f64, bool)
where
    F: FnMut(&[f64]) -> f64,
    G: FnMut(&[f64]) -> Vec<f64>,
{
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    let mut gx = g(&x);
    if let Some(ref mut tr) = trace {
        tr.push(fx);
    }
    if n == 0 {
        return (x, fx, true);
    }
    let mut h_inv = vec![vec![0.0; n]; n];
    for i in 0..n {
        h_inv[i][i] = 1.0;
    }
    let mut converged = false;
    for _ in 0..max_iter {
        let gnorm = gx.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm <= tol * (1.0 + fx.abs()) {
            converged = true;
            break;
        }
        let mut p: Vec<f64> = mat_vec(&h_inv, &gx).into_iter().map(|v| -v).collect();
        let mut dg = dot(&p, &gx);
        if !dg.is_finite() || dg >= 0.0 {
            // Reset inverse Hessian to identity on non-descent direction.
            for i in 0..n {
                for j in 0..n {
                    h_inv[i][j] = if i == j { 1.0 } else { 0.0 };
                }
            }
            p = gx.iter().map(|v| -v).collect();
            dg = dot(&p, &gx);
            if !dg.is_finite() || dg >= 0.0 {
                break;
            }
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..60 {
            for i in 0..n {
                x_new[i] = x[i] + alpha * p[i];
            }
            f_new = f(&x_new);
            if f_new.is_finite() && f_new <= fx + 1e-4 * alpha * dg {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Try steepest descent fallback once
            let p_sd: Vec<f64> = gx.iter().map(|v| -v).collect();
            let dg_sd = dot(&p_sd, &gx);
            let mut a2 = 1.0;
            for _ in 0..60 {
                for i in 0..n {
                    x_new[i] = x[i] + a2 * p_sd[i];
                }
                f_new = f(&x_new);
                if f_new.is_finite() && f_new <= fx + 1e-4 * a2 * dg_sd {
                    accepted = true;
                    break;
                }
                a2 *= 0.5;
            }
            if !accepted {
                converged = gnorm <= tol * 100.0 * (1.0 + fx.abs());
                break;
            }
        }
        let s: Vec<f64> = x_new.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let g_new = g(&x_new);
        let y: Vec<f64> = g_new.iter().zip(gx.iter()).map(|(a, b)| a - b).collect();
        let sy = dot(&s, &y);
        let rel_step = (fx - f_new).abs() / (1.0 + fx.abs());
        let x_step = s.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        x = x_new;
        fx = f_new;
        gx = g_new;
        if let Some(ref mut tr) = trace {
            tr.push(fx);
        }
        if sy > 1e-14 && sy.is_finite() {
            let rho = 1.0 / sy;
            let hy = mat_vec(&h_inv, &y);
            let yhy = dot(&y, &hy);
            let coef = (sy + yhy) * rho * rho;
            for i in 0..n {
                for j in 0..n {
                    h_inv[i][j] += coef * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
        if (rel_step < tol * 1e-2 && x_step < tol.sqrt() * 1e-2) || x_step == 0.0 {
            converged = true;
            break;
        }
    }
    (x, fx, converged)
}

// ---------------------------------------------------------------------------
// finportfolio
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PortfolioMethod {
    MinVariance,
    MaxSharpe,
    Equal,
    Fixed,
}

impl PortfolioMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::MinVariance => "minvariance",
            Self::MaxSharpe => "maxsharpe",
            Self::Equal => "equal",
            Self::Fixed => "fixed",
        }
    }
}

#[derive(Debug, Clone)]
pub struct PortfolioResult {
    pub weights: Vec<f64>,
    pub portfolio_return: f64,
    pub portfolio_var: f64,
    pub portfolio_sd: f64,
    pub rf_mean: f64,
    pub sharpe: f64,
    pub gamma: Option<f64>,
    pub converged: bool,
    pub iter_log: Vec<String>,
}

pub fn compute_portfolio(
    method: PortfolioMethod,
    rows: &[Vec<f64>],
    rf: Option<&[f64]>,
    target: Option<f64>,
    noshort: bool,
    gamma_override: Option<f64>,
    fixed_weights: Option<&[f64]>,
    max_iter: usize,
    tol: f64,
) -> Result<PortfolioResult, String> {
    if rows.len() < 2 {
        return Err("insufficient observations".to_string());
    }
    let k = rows[0].len();
    if k == 0 {
        return Err("finportfolio requires at least one variable".to_string());
    }
    let (mu, sigma) = sample_mean_cov(rows, 1);
    let (rf_mean, mu_e, sigma_e) = if let Some(rf_vals) = rf {
        let rfm = rf_vals.iter().sum::<f64>() / (rf_vals.len() as f64);
        let exc_rows: Vec<Vec<f64>> = rows
            .iter()
            .zip(rf_vals.iter())
            .map(|(r, &rfv)| r.iter().map(|&v| v - rfv).collect())
            .collect();
        let (me, se) = sample_mean_cov(&exc_rows, 1);
        (rfm, me, se)
    } else {
        (0.0, mu.clone(), sigma.clone())
    };

    let mut iter_log = Vec::new();
    let mut gamma_used = None;
    let mut converged = true;

    let weights = match method {
        PortfolioMethod::Equal => vec![1.0 / (k as f64); k],
        PortfolioMethod::Fixed => {
            let fw = fixed_weights.ok_or("option at() required for finportfolio fixed")?;
            if fw.len() != k {
                return Err("at() weights length does not match varlist".to_string());
            }
            let sum: f64 = fw.iter().sum();
            if (sum - 1.0).abs() > 1e-6 {
                return Err(format!("weights must sum to 1 (got {sum:.6})"));
            }
            fw.to_vec()
        }
        PortfolioMethod::MinVariance => {
            if !noshort {
                match target {
                    None => {
                        let mut a = vec![vec![0.0; k + 1]; k + 1];
                        for i in 0..k {
                            for j in 0..k {
                                a[i][j] = sigma[i][j];
                            }
                            a[i][k] = 1.0;
                            a[k][i] = 1.0;
                        }
                        let mut rhs = vec![0.0; k + 1];
                        rhs[k] = 1.0;
                        let sol = solve_linear_system(&a, &rhs)?;
                        sol[..k].to_vec()
                    }
                    Some(r_star) => {
                        let mut a = vec![vec![0.0; k + 2]; k + 2];
                        for i in 0..k {
                            for j in 0..k {
                                a[i][j] = sigma[i][j];
                            }
                            a[i][k] = mu[i];
                            a[k][i] = mu[i];
                            a[i][k + 1] = 1.0;
                            a[k + 1][i] = 1.0;
                        }
                        let mut rhs = vec![0.0; k + 2];
                        rhs[k] = r_star;
                        rhs[k + 1] = 1.0;
                        let sol = solve_linear_system(&a, &rhs)?;
                        sol[..k].to_vec()
                    }
                }
            } else {
                let mu_min = mu.iter().copied().fold(f64::INFINITY, f64::min);
                let mu_max = mu.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let g = match gamma_override {
                    Some(gv) => {
                        if gv <= 0.0 || !gv.is_finite() {
                            return Err("gamma() must be positive".to_string());
                        }
                        gv
                    }
                    None => {
                        let scale = if let Some(rt) = target {
                            rt
                        } else {
                            0.5 * (mu_min + mu_max)
                        };
                        (0.0001 * scale.abs()).max(1e-10)
                    }
                };
                gamma_used = Some(g);

                // Strictly interior feasible starting weights
                let mut w = if let Some(rt) = target {
                    if rt <= mu_min || rt >= mu_max {
                        return Err(format!(
                            "target return {rt} is outside the feasible range ({mu_min:.6}, {mu_max:.6}) without short selling"
                        ));
                    }
                    let lo: Vec<usize> = (0..k).filter(|&i| mu[i] < rt).collect();
                    let hi: Vec<usize> = (0..k).filter(|&i| mu[i] > rt).collect();
                    let m_lo = lo.iter().map(|&i| mu[i]).sum::<f64>() / (lo.len() as f64);
                    let m_hi = hi.iter().map(|&i| mu[i]).sum::<f64>() / (hi.len() as f64);
                    let alpha = ((m_hi - rt) / (m_hi - m_lo)).clamp(1e-4, 1.0 - 1e-4);
                    let mut init = vec![0.0; k];
                    let eq_idx: Vec<usize> = (0..k).filter(|&i| mu[i] == rt).collect();
                    let rem = if eq_idx.is_empty() { 1.0 } else { 0.9 };
                    for &i in &lo {
                        init[i] = rem * alpha / (lo.len() as f64);
                    }
                    for &i in &hi {
                        init[i] = rem * (1.0 - alpha) / (hi.len() as f64);
                    }
                    for &i in &eq_idx {
                        init[i] = (1.0 - rem) / (eq_idx.len() as f64);
                    }
                    init
                } else {
                    vec![1.0 / (k as f64); k]
                };

                let obj = |wv: &[f64]| -> f64 {
                    quad_form(wv, &sigma) - g * wv.iter().map(|&wi| wi.ln()).sum::<f64>()
                };
                let n_con = if target.is_some() { 2 } else { 1 };
                converged = false;
                let mut f_cur = obj(&w);
                iter_log.push(format!("Iteration 0: Penalized variance = {}", fmt_iter_num(f_cur)));
                for iter in 1..=max_iter {
                    let sw = mat_vec(&sigma, &w);
                    let grad: Vec<f64> = (0..k).map(|i| 2.0 * sw[i] - g / w[i]).collect();
                    let dim = k + n_con;
                    let mut kkt = vec![vec![0.0; dim]; dim];
                    for i in 0..k {
                        for j in 0..k {
                            kkt[i][j] = 2.0 * sigma[i][j];
                        }
                        kkt[i][i] += g / (w[i] * w[i]);
                        kkt[i][k] = 1.0;
                        kkt[k][i] = 1.0;
                        if n_con == 2 {
                            kkt[i][k + 1] = mu[i];
                            kkt[k + 1][i] = mu[i];
                        }
                    }
                    let mut rhs = vec![0.0; dim];
                    for i in 0..k {
                        rhs[i] = -grad[i];
                    }
                    rhs[k] = -(w.iter().sum::<f64>() - 1.0);
                    if let Some(rt) = target {
                        rhs[k + 1] = -(dot(&mu, &w) - rt);
                    }
                    let sol = solve_linear_system(&kkt, &rhs)?;
                    let step = &sol[..k];
                    let dir_deriv = dot(&grad, step);
                    let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                    if max_step < tol * 1e-3 {
                        converged = true;
                        break;
                    }
                    let mut alpha = 1.0;
                    for i in 0..k {
                        if step[i] < 0.0 {
                            let lim = -0.99 * w[i] / step[i];
                            if lim < alpha {
                                alpha = lim;
                            }
                        }
                    }
                    let mut backed = false;
                    let mut f_new = f_cur;
                    let mut w_new = w.clone();
                    for ls in 0..50 {
                        for i in 0..k {
                            w_new[i] = w[i] + alpha * step[i];
                        }
                        f_new = obj(&w_new);
                        if f_new.is_finite()
                            && w_new.iter().all(|&wi| wi > 0.0)
                            && (f_new <= f_cur + 1e-4 * alpha * dir_deriv || f_new <= f_cur + 1e-12)
                        {
                            break;
                        }
                        backed = ls > 0;
                        alpha *= 0.5;
                    }
                    let df = (f_cur - f_new).abs();
                    w = w_new;
                    f_cur = f_new;
                    let suf = if backed { " (backed up)" } else { "" };
                    iter_log.push(format!(
                        "Iteration {iter}: Penalized variance = {}{suf}",
                        fmt_iter_num(f_cur)
                    ));
                    if df <= tol * (1.0 + f_cur.abs()) * 1e-4 && max_step * alpha <= tol {
                        converged = true;
                        break;
                    }
                }
                w
            }
        }
        PortfolioMethod::MaxSharpe => {
            if !noshort {
                let z = solve_linear_system(&sigma_e, &mu_e)?;
                let sum: f64 = z.iter().sum();
                if !sum.is_finite() || sum.abs() < 1e-12 {
                    return Err("maximum Sharpe ratio portfolio is undefined (weights sum to zero)".to_string());
                }
                z.into_iter().map(|v| v / sum).collect()
            } else {
                let mu_min = mu_e.iter().copied().fold(f64::INFINITY, f64::min);
                let mu_max = mu_e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let g = match gamma_override {
                    Some(gv) => {
                        if gv <= 0.0 || !gv.is_finite() {
                            return Err("gamma() must be positive".to_string());
                        }
                        gv
                    }
                    None => (0.0001 * (0.5 * (mu_min + mu_max)).abs()).max(1e-10),
                };
                gamma_used = Some(g);

                // Optimize via unconstrained softmax u (k-1 free params, u_0 = 0).
                let softmax = |u: &[f64]| -> Vec<f64> {
                    let mut full = Vec::with_capacity(k);
                    full.push(0.0);
                    full.extend_from_slice(u);
                    let m = full.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    let exps: Vec<f64> = full.iter().map(|&v| (v - m).exp()).collect();
                    let s: f64 = exps.iter().sum();
                    exps.into_iter().map(|e| e / s).collect()
                };
                let neg_obj = |u: &[f64]| -> f64 {
                    let w = softmax(u);
                    let num = dot(&w, &mu_e);
                    let var = quad_form(&w, &sigma_e);
                    if var <= 0.0 || w.iter().any(|&wi| wi <= 1e-300) {
                        return 1e12;
                    }
                    let sd = var.sqrt();
                    let pen = g * w.iter().map(|&wi| wi.ln()).sum::<f64>();
                    -(num / sd + pen)
                };
                let neg_grad = |u: &[f64]| -> Vec<f64> {
                    let w = softmax(u);
                    let num = dot(&w, &mu_e);
                    let sw = mat_vec(&sigma_e, &w);
                    let var = dot(&w, &sw);
                    let sd = var.sqrt().max(1e-30);
                    // d(S_pen)/dw_i = (mu_e[i]*sd - num*sw[i]/sd) / var + g / w_i
                    let gw: Vec<f64> = (0..k)
                        .map(|i| (mu_e[i] - num * sw[i] / var) / sd + g / w[i].max(1e-300))
                        .collect();
                    // Softmax Jacobian transpose: d(-S_pen)/du_j = -w_j * (gw_j - sum_i w_i * gw_i)
                    let avg = dot(&w, &gw);
                    (1..k).map(|j| -w[j] * (gw[j] - avg)).collect()
                };
                let u0 = vec![0.0; k.saturating_sub(1)];
                let mut trace = Vec::new();
                let (u_opt, _f_min, conv) =
                    bfgs_minimize_logged(&u0, neg_obj, neg_grad, max_iter, tol, Some(&mut trace));
                converged = conv;
                for (it, &fv) in trace.iter().enumerate() {
                    iter_log.push(format!(
                        "Iteration {it}: Penalized Sharpe ratio = {}",
                        fmt_iter_num(-fv)
                    ));
                }
                softmax(&u_opt)
            }
        }
    };

    let portfolio_return = dot(&weights, &mu);
    let portfolio_var = quad_form(&weights, &sigma).max(0.0);
    let portfolio_sd = portfolio_var.sqrt();
    let excess_ret = dot(&weights, &mu_e);
    let excess_sd = quad_form(&weights, &sigma_e).max(0.0).sqrt();
    let sharpe = if excess_sd > 0.0 {
        excess_ret / excess_sd
    } else {
        f64::NAN
    };

    Ok(PortfolioResult {
        weights,
        portfolio_return,
        portfolio_var,
        portfolio_sd,
        rf_mean,
        sharpe,
        gamma: gamma_used,
        converged,
        iter_log,
    })
}

fn fmt_iter_num(v: f64) -> String {
    let s = format!("{v:.7}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

// ---------------------------------------------------------------------------
// HAC covariance helper (Bartlett/Newey-West, Parzen/Gallant, Quadratic Spectral/Andrews)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HacKernel {
    Bartlett,
    Parzen,
    QuadraticSpectral,
}

impl HacKernel {
    pub fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "bartlett" | "nwest" | "nw" => Ok(Self::Bartlett),
            "parzen" | "gallant" => Ok(Self::Parzen),
            "quadraticspectral" | "qs" | "andrews" => Ok(Self::QuadraticSpectral),
            other => Err(format!("unknown HAC kernel '{other}'")),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Bartlett => "bartlett",
            Self::Parzen => "parzen",
            Self::QuadraticSpectral => "quadraticspectral",
        }
    }

    pub fn weight(self, lag: usize, bw: f64) -> f64 {
        let x = (lag as f64) / bw;
        match self {
            Self::Bartlett => (1.0 - x).max(0.0),
            Self::Parzen => {
                if x <= 0.5 {
                    1.0 - 6.0 * x * x + 6.0 * x * x * x
                } else if x <= 1.0 {
                    2.0 * (1.0 - x).powi(3)
                } else {
                    0.0
                }
            }
            Self::QuadraticSpectral => {
                if x == 0.0 {
                    1.0
                } else {
                    let y = 6.0 * std::f64::consts::PI * x / 5.0;
                    3.0 * (y.sin() / y - y.cos()) / (y * y)
                }
            }
        }
    }
}

/// Compute `sum_{l=-L}^{L} w(l) Gamma_l` where `scores` is `T x P`.
/// Caller applies `1 / T^2` or `bread` scaling as needed.
pub fn compute_hac_meat(
    scores: &[Vec<f64>],
    kernel: HacKernel,
    lag_opt: Option<usize>,
    opt_nw: bool,
    opt_tune: Option<f64>,
) -> (Vec<Vec<f64>>, usize) {
    if scores.is_empty() {
        return (Vec::new(), 0);
    }
    let t = scores.len();
    let p = scores[0].len();
    let lag = if opt_nw {
        if t <= 2 {
            0
        } else {
            let tune = opt_tune.unwrap_or(1.0);
            let q = match kernel {
                HacKernel::Bartlett => 1.0,
                HacKernel::Parzen | HacKernel::QuadraticSpectral => 2.0,
            };
            let n_base = match kernel {
                HacKernel::Bartlett => (4.0 * (t as f64 / 100.0).powf(2.0 / 9.0)).floor() as usize,
                HacKernel::Parzen => (4.0 * (t as f64 / 100.0).powf(4.0 / 25.0)).floor() as usize,
                HacKernel::QuadraticSpectral => (4.0 * (t as f64 / 100.0).powf(2.0 / 25.0)).floor() as usize,
            }
            .clamp(1, t - 2);
            // Newey-West (1994) automatic lag selection using summed score vector h_t.
            let h: Vec<f64> = scores.iter().map(|r| r.iter().sum()).collect();
            let mut s_0 = 0.0;
            let mut s_q = 0.0;
            for l in 0..=n_base {
                let mut g_l = 0.0;
                for i in l..t {
                    g_l += h[i] * h[i - l];
                }
                g_l /= t as f64;
                if l == 0 {
                    s_0 += g_l;
                } else {
                    s_0 += 2.0 * g_l;
                    s_q += 2.0 * (l as f64).powf(q) * g_l;
                }
            }
            let gamma_hat = if s_0.abs() > 1e-30 {
                let c_k = match kernel {
                    HacKernel::Bartlett => 1.1447,
                    HacKernel::Parzen => 2.6614,
                    HacKernel::QuadraticSpectral => 1.3221,
                };
                c_k * ((s_q / s_0).powi(2)).powf(1.0 / (2.0 * q + 1.0))
            } else {
                0.0
            };
            let m_star = (tune * gamma_hat * (t as f64).powf(1.0 / (2.0 * q + 1.0))).floor() as usize;
            m_star.min(t - 2)
        }
    } else {
        lag_opt.unwrap_or_else(|| t.saturating_sub(2)).min(t.saturating_sub(1))
    };

    let mut meat = vec![vec![0.0; p]; p];
    // l = 0
    for row in scores {
        for a in 0..p {
            let ra = row[a];
            for b in 0..p {
                meat[a][b] += ra * row[b];
            }
        }
    }
    let bw = (lag + 1) as f64;
    let max_l = match kernel {
        HacKernel::QuadraticSpectral => t.saturating_sub(1),
        _ => lag,
    };
    for l in 1..=max_l {
        let w = kernel.weight(l, bw);
        if w.abs() < 1e-15 {
            continue;
        }
        for i in l..t {
            let ri = &scores[i];
            let rl = &scores[i - l];
            for a in 0..p {
                for b in 0..p {
                    meat[a][b] += w * (ri[a] * rl[b] + rl[a] * ri[b]);
                }
            }
        }
    }
    (meat, lag)
}

// ---------------------------------------------------------------------------
// finsummarize
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct FinSummAssetStats {
    pub mean: f64,
    pub sd: f64,
    pub sharpe: f64,
    pub treynor: Option<f64>,
    pub alpha: Option<f64>,
    pub beta: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FinWeightKind {
    None,
    Aweight,
    Fweight,
}

#[derive(Debug, Clone)]
pub struct FinSummDetailResult {
    pub stats_per_asset: Vec<FinSummAssetStats>,
    /// Stacked parameter vector in order `(asset, stat)`
    pub b: Vec<f64>,
    pub v: Vec<Vec<f64>>,
    pub labels: Vec<(String, String)>, // (eqname=varname, stat_name)
    pub n_obs: f64,
    pub n_clust: Option<usize>,
    pub hac_lag: Option<usize>,
}

#[derive(Debug, Clone)]
pub enum FinVceSpec {
    Robust,
    Unadjusted,
    Cluster(String),
    Hac {
        kernel: HacKernel,
        lag: Option<usize>,
        opt_nw: bool,
        opt_tune: Option<f64>,
    },
}

#[allow(clippy::too_many_arguments)]
pub fn compute_finsummarize(
    var_names: &[String],
    rows: &[Vec<f64>],
    rf: Option<&[f64]>,
    bench: Option<&[f64]>,
    adjust_bench: bool,
    weights: Option<&[f64]>,
    weight_kind: FinWeightKind,
    nodfk: bool,
    stat_flags: &[&str], // subset of ["sharpe", "treynor", "jensen", "beta"]
    vce: &FinVceSpec,
    cluster_ids: Option<&[String]>,
) -> Result<FinSummDetailResult, String> {
    let n = rows.len();
    if n < 2 {
        return Err("insufficient observations".to_string());
    }
    let k = var_names.len();
    let w_raw: Vec<f64> = match (weight_kind, weights) {
        (FinWeightKind::None, _) | (_, None) => vec![1.0; n],
        (_, Some(ws)) => ws.to_vec(),
    };
    let w_sum: f64 = w_raw.iter().sum();
    if w_sum <= 0.0 || !w_sum.is_finite() {
        return Err("weights must sum to a positive value".to_string());
    }
    let nf = n as f64;
    let (n_eff, w_scale): (f64, Vec<f64>) = match weight_kind {
        FinWeightKind::None => (nf, vec![1.0; n]),
        FinWeightKind::Aweight => (nf, w_raw.iter().map(|&wt| wt * nf / w_sum).collect()),
        FinWeightKind::Fweight => {
            if w_sum < 2.0 {
                return Err("insufficient observations".to_string());
            }
            (w_sum, vec![1.0; n])
        }
    };
    let c_df = if nodfk || n_eff <= 1.0 {
        1.0
    } else {
        n_eff / (n_eff - 1.0)
    };
    // Weighted mean and weighted variance matching summarize / detail
    let wmean = |v: &[f64]| -> f64 {
        v.iter().zip(w_raw.iter()).map(|(x, w)| x * w).sum::<f64>() / w_sum
    };
    let has_bench = bench.is_some();
    let want_sharpe = stat_flags.contains(&"sharpe");
    let want_treynor = has_bench && stat_flags.contains(&"treynor");
    let want_jensen = has_bench && stat_flags.contains(&"jensen");
    let want_beta = has_bench && stat_flags.contains(&"beta");

    let x_bench: Option<Vec<f64>> = bench.map(|b| {
        b.iter()
            .enumerate()
            .map(|(t, &bt)| {
                if adjust_bench {
                    bt - rf.map(|r| r[t]).unwrap_or(0.0)
                } else {
                    bt
                }
            })
            .collect()
    });
    let g_inv_bench: Option<Vec<Vec<f64>>> = if let Some(ref xb) = x_bench {
        let mut g00 = 0.0;
        let mut g01 = 0.0;
        let mut g11 = 0.0;
        for (t, &xt) in xb.iter().enumerate() {
            let wt = w_raw[t];
            g00 += wt;
            g01 += wt * xt;
            g11 += wt * xt * xt;
        }
        g00 /= w_sum;
        g01 /= w_sum;
        g11 /= w_sum;
        let det = g00 * g11 - g01 * g01;
        if det.abs() < 1e-18 {
            return Err("benchmark variable has zero variance".to_string());
        }
        Some(vec![vec![g11 / det, -g01 / det], vec![-g01 / det, g00 / det]])
    } else {
        None
    };

    let mut stats_per_asset = Vec::with_capacity(k);
    let mut b_vec = Vec::new();
    let mut labels = Vec::new();
    let mut psi_cols: Vec<Vec<f64>> = Vec::new();

    for (j, vname) in var_names.iter().enumerate() {
        let y: Vec<f64> = rows.iter().map(|r| r[j]).collect();
        let re: Vec<f64> = (0..n)
            .map(|t| y[t] - rf.map(|r| r[t]).unwrap_or(0.0))
            .collect();
        let mu = wmean(&y);
        let var_y = c_df
            * y.iter()
                .zip(w_raw.iter())
                .map(|(&yt, &wt)| wt * (yt - mu).powi(2))
                .sum::<f64>()
            / w_sum;
        let sd_y = var_y.max(0.0).sqrt();

        let mu_e = wmean(&re);
        let var_e = c_df
            * re.iter()
                .zip(w_raw.iter())
                .map(|(&rt, &wt)| wt * (rt - mu_e).powi(2))
                .sum::<f64>()
            / w_sum;
        let sd_e = var_e.max(0.0).sqrt();
        let sharpe = if sd_e > 0.0 { mu_e / sd_e } else { f64::NAN };

        let psi_mu: Vec<f64> = (0..n).map(|t| w_scale[t] * (y[t] - mu)).collect();
        let psi_sd: Vec<f64> = (0..n)
            .map(|t| {
                if sd_y > 0.0 {
                    w_scale[t] * (c_df * (y[t] - mu).powi(2) - sd_y * sd_y) / (2.0 * sd_y)
                } else {
                    0.0
                }
            })
            .collect();
        let psi_mu_e: Vec<f64> = (0..n).map(|t| w_scale[t] * (re[t] - mu_e)).collect();
        let psi_sd_e: Vec<f64> = (0..n)
            .map(|t| {
                if sd_e > 0.0 {
                    w_scale[t] * (c_df * (re[t] - mu_e).powi(2) - sd_e * sd_e) / (2.0 * sd_e)
                } else {
                    0.0
                }
            })
            .collect();
        let psi_sharpe: Vec<f64> = (0..n)
            .map(|t| {
                if sd_e > 0.0 {
                    (psi_mu_e[t] - sharpe * psi_sd_e[t]) / sd_e
                } else {
                    0.0
                }
            })
            .collect();

        let (alpha_opt, beta_opt, treynor_opt, psi_alpha, psi_beta, psi_treynor) =
            if let (Some(ref xb), Some(ref gi)) = (&x_bench, &g_inv_bench) {
                let mut xty0 = 0.0;
                let mut xty1 = 0.0;
                for t in 0..n {
                    let wt = w_raw[t] / w_sum;
                    xty0 += wt * re[t];
                    xty1 += wt * xb[t] * re[t];
                }
                let alpha = gi[0][0] * xty0 + gi[0][1] * xty1;
                let beta = gi[1][0] * xty0 + gi[1][1] * xty1;
                let treynor = if beta.abs() > 1e-18 { mu_e / beta } else { f64::NAN };
                let mut pa = vec![0.0; n];
                let mut pb = vec![0.0; n];
                let mut pt = vec![0.0; n];
                for t in 0..n {
                    let e = re[t] - alpha - beta * xb[t];
                    let s0 = w_scale[t] * e;
                    let s1 = w_scale[t] * xb[t] * e;
                    pa[t] = gi[0][0] * s0 + gi[0][1] * s1;
                    pb[t] = gi[1][0] * s0 + gi[1][1] * s1;
                    pt[t] = if beta.abs() > 1e-18 {
                        (psi_mu_e[t] - treynor * pb[t]) / beta
                    } else {
                        0.0
                    };
                }
                (Some(alpha), Some(beta), Some(treynor), pa, pb, pt)
            } else {
                (None, None, None, Vec::new(), Vec::new(), Vec::new())
            };

        stats_per_asset.push(FinSummAssetStats {
            mean: mu,
            sd: sd_y,
            sharpe,
            treynor: treynor_opt,
            alpha: alpha_opt,
            beta: beta_opt,
        });

        // Push in Stata detail order: mean, sd, sharpe, treynor, alpha, beta
        b_vec.push(mu);
        labels.push((vname.clone(), "mean".to_string()));
        psi_cols.push(psi_mu);

        b_vec.push(sd_y);
        labels.push((vname.clone(), "sd".to_string()));
        psi_cols.push(psi_sd);

        if want_sharpe {
            b_vec.push(sharpe);
            labels.push((vname.clone(), "sharpe".to_string()));
            psi_cols.push(psi_sharpe);
        }
        if want_treynor {
            b_vec.push(treynor_opt.unwrap_or(f64::NAN));
            labels.push((vname.clone(), "treynor".to_string()));
            psi_cols.push(psi_treynor);
        }
        if want_jensen {
            b_vec.push(alpha_opt.unwrap_or(f64::NAN));
            labels.push((vname.clone(), "alpha".to_string()));
            psi_cols.push(psi_alpha);
        }
        if want_beta {
            b_vec.push(beta_opt.unwrap_or(f64::NAN));
            labels.push((vname.clone(), "beta".to_string()));
            psi_cols.push(psi_beta);
        }
    }

    let p_dim = psi_cols.len();
    let mut scores = vec![vec![0.0; p_dim]; n];
    for c in 0..p_dim {
        for t in 0..n {
            scores[t][c] = psi_cols[c][t];
        }
    }

    let scale = 1.0 / (n_eff * n_eff);
    let mut n_clust = None;
    let mut hac_lag = None;
    let mut v_mat = vec![vec![0.0; p_dim]; p_dim];
    let is_fw = matches!(weight_kind, FinWeightKind::Fweight);
    match vce {
        FinVceSpec::Cluster(_) => {
            let cids = cluster_ids.ok_or("cluster variable missing")?;
            let mut groups: std::collections::BTreeMap<&str, Vec<f64>> = std::collections::BTreeMap::new();
            for (t, cid) in cids.iter().enumerate() {
                let wt = if is_fw { w_raw[t] } else { 1.0 };
                let entry = groups.entry(cid.as_str()).or_insert_with(|| vec![0.0; p_dim]);
                for a in 0..p_dim {
                    entry[a] += wt * scores[t][a];
                }
            }
            n_clust = Some(groups.len());
            for gvec in groups.values() {
                for a in 0..p_dim {
                    for b in 0..p_dim {
                        v_mat[a][b] += gvec[a] * gvec[b];
                    }
                }
            }
            for row in &mut v_mat {
                for v in row.iter_mut() {
                    *v *= scale;
                }
            }
        }
        FinVceSpec::Hac { kernel, lag, opt_nw, opt_tune } => {
            if is_fw {
                return Err("fweights not allowed with vce(hac)".to_string());
            }
            let (meat, used_lag) = compute_hac_meat(&scores, *kernel, *lag, *opt_nw, *opt_tune);
            hac_lag = Some(used_lag);
            for a in 0..p_dim {
                for b in 0..p_dim {
                    v_mat[a][b] = meat[a][b] * scale;
                }
            }
        }
        FinVceSpec::Robust | FinVceSpec::Unadjusted => {
            for (t, row) in scores.iter().enumerate() {
                let wt = if is_fw { w_raw[t] } else { 1.0 };
                for a in 0..p_dim {
                    let ra = wt * row[a];
                    for b in 0..p_dim {
                        v_mat[a][b] += ra * row[b];
                    }
                }
            }
            for row in &mut v_mat {
                for v in row.iter_mut() {
                    *v *= scale;
                }
            }
        }
    }

    Ok(FinSummDetailResult {
        stats_per_asset,
        b: b_vec,
        v: v_mat,
        labels,
        n_obs: n_eff,
        n_clust,
        hac_lag,
    })
}

// ---------------------------------------------------------------------------
// finregress capm & estat grstest
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct CapmResult {
    pub k_dv: usize,
    pub p_cols: usize,
    pub m_indep: usize,
    pub has_const: bool,
    pub n_obs: usize,
    /// `K x P` coefficients (row k = equation k)
    pub betas: Vec<Vec<f64>>,
    /// Stacked `(K*P)` coefficient vector
    pub b: Vec<f64>,
    /// Joint `(K*P) x (K*P)` covariance matrix
    pub v: Vec<Vec<f64>>,
    /// `K` intercepts (zeros when noconstant)
    pub alphas: Vec<f64>,
    /// `T x K` residuals
    pub resids: Vec<Vec<f64>>,
    /// `T x M` adjusted factor matrix (without constant)
    pub factors: Vec<Vec<f64>>,
    /// Per-row frequency weights (populated only for `FinWeightKind::Fweight`).
    pub row_weights: Option<Vec<f64>>,
    pub n_clust: Option<usize>,
    pub hac_lag: Option<usize>,
}

#[allow(clippy::too_many_arguments)]
pub fn compute_capm(
    y_mat: &[Vec<f64>],       // T x K (already adjusted for rf)
    x_mat: &[Vec<f64>],       // T x P (already adjusted for rf, includes 1 col if has_const)
    factors: &[Vec<f64>],     // T x M (without constant)
    weights: Option<&[f64]>,
    weight_kind: FinWeightKind,
    has_const: bool,
    vce: &FinVceSpec,
    cluster_ids: Option<&[String]>,
) -> Result<CapmResult, String> {
    let t_obs = y_mat.len();
    if t_obs < 2 {
        return Err("insufficient observations".to_string());
    }
    let k_dv = y_mat[0].len();
    let p_cols = x_mat[0].len();
    let m_indep = factors.first().map(|r| r.len()).unwrap_or(0);
    if t_obs <= p_cols {
        return Err("insufficient observations".to_string());
    }
    let is_fw = matches!(weight_kind, FinWeightKind::Fweight);
    let (n_obs_eff, w_vec): (usize, Vec<f64>) = match (weight_kind, weights) {
        (FinWeightKind::None, _) | (_, None) => (t_obs, vec![1.0; t_obs]),
        (FinWeightKind::Aweight, Some(ws)) => {
            let s: f64 = ws.iter().sum();
            if s <= 0.0 || !s.is_finite() {
                return Err("weights must sum to a positive value".to_string());
            }
            let scale = (t_obs as f64) / s;
            (t_obs, ws.iter().map(|&w| w * scale).collect())
        }
        (FinWeightKind::Fweight, Some(ws)) => {
            let s: f64 = ws.iter().sum();
            if s <= 0.0 || !s.is_finite() {
                return Err("weights must sum to a positive value".to_string());
            }
            let w_int = s.round() as usize;
            if w_int <= p_cols {
                return Err("insufficient observations".to_string());
            }
            (w_int, ws.to_vec())
        }
    };

    let mut xtx = vec![vec![0.0; p_cols]; p_cols];
    for t in 0..t_obs {
        let wt = w_vec[t];
        let xt = &x_mat[t];
        for a in 0..p_cols {
            for b in 0..p_cols {
                xtx[a][b] += wt * xt[a] * xt[b];
            }
        }
    }
    let xtx_inv = invert_matrix(&xtx)?;

    let mut betas = vec![vec![0.0; p_cols]; k_dv];
    let mut b_flat = Vec::with_capacity(k_dv * p_cols);
    let mut alphas = Vec::with_capacity(k_dv);
    let mut resids = vec![vec![0.0; k_dv]; t_obs];

    for eq in 0..k_dv {
        let mut xty = vec![0.0; p_cols];
        for t in 0..t_obs {
            let wt = w_vec[t];
            let yt = y_mat[t][eq];
            for a in 0..p_cols {
                xty[a] += wt * x_mat[t][a] * yt;
            }
        }
        let beta = mat_vec(&xtx_inv, &xty);
        for t in 0..t_obs {
            resids[t][eq] = y_mat[t][eq] - dot(&x_mat[t], &beta);
        }
        if has_const {
            alphas.push(beta[p_cols - 1]);
        } else {
            alphas.push(0.0);
        }
        b_flat.extend_from_slice(&beta);
        betas[eq] = beta;
    }

    let dim = k_dv * p_cols;
    let mut v = vec![vec![0.0; dim]; dim];
    let mut n_clust = None;
    let mut hac_lag = None;

    match vce {
        FinVceSpec::Unadjusted => {
            let tf = n_obs_eff as f64;
            let mut sig = vec![vec![0.0; k_dv]; k_dv];
            for t in 0..t_obs {
                let wt = w_vec[t];
                for j in 0..k_dv {
                    for k in 0..k_dv {
                        sig[j][k] += wt * resids[t][j] * resids[t][k];
                    }
                }
            }
            for row in &mut sig {
                for val in row.iter_mut() {
                    *val /= tf;
                }
            }
            for j in 0..k_dv {
                for k in 0..k_dv {
                    for a in 0..p_cols {
                        for b in 0..p_cols {
                            v[j * p_cols + a][k * p_cols + b] = sig[j][k] * xtx_inv[a][b];
                        }
                    }
                }
            }
        }
        _ => {
            if is_fw && matches!(vce, FinVceSpec::Hac { .. }) {
                return Err("fweights not allowed with vce(hac)".to_string());
            }
            // For fweight, compute unweighted per-unit influence scores and apply w_t linearly in meat.
            // For unweighted/aweight, absorb w_vec[t] into scores (yielding HC0 sandwich).
            let mut scores = vec![vec![0.0; dim]; t_obs];
            for t in 0..t_obs {
                let wx: Vec<f64> = if is_fw {
                    x_mat[t].clone()
                } else {
                    x_mat[t].iter().map(|&xv| w_vec[t] * xv).collect()
                };
                let bx = mat_vec(&xtx_inv, &wx);
                for eq in 0..k_dv {
                    let e = resids[t][eq];
                    let off = eq * p_cols;
                    for a in 0..p_cols {
                        scores[t][off + a] = bx[a] * e;
                    }
                }
            }
            match vce {
                FinVceSpec::Cluster(_) => {
                    let cids = cluster_ids.ok_or("cluster variable missing")?;
                    let mut groups: std::collections::BTreeMap<&str, Vec<f64>> = std::collections::BTreeMap::new();
                    for (t, cid) in cids.iter().enumerate() {
                        let wt = if is_fw { w_vec[t] } else { 1.0 };
                        let entry = groups.entry(cid.as_str()).or_insert_with(|| vec![0.0; dim]);
                        for a in 0..dim {
                            entry[a] += wt * scores[t][a];
                        }
                    }
                    n_clust = Some(groups.len());
                    for gvec in groups.values() {
                        for a in 0..dim {
                            for b in 0..dim {
                                v[a][b] += gvec[a] * gvec[b];
                            }
                        }
                    }
                }
                FinVceSpec::Hac { kernel, lag, opt_nw, opt_tune } => {
                    let (meat, used_lag) = compute_hac_meat(&scores, *kernel, *lag, *opt_nw, *opt_tune);
                    hac_lag = Some(used_lag);
                    v = meat;
                }
                _ => {
                    // HC0 GMM sandwich (matches Stata finregress capm default exactly).
                    for (t, row) in scores.iter().enumerate() {
                        let wt = if is_fw { w_vec[t] } else { 1.0 };
                        for a in 0..dim {
                            let ra = wt * row[a];
                            for b in 0..dim {
                                v[a][b] += ra * row[b];
                            }
                        }
                    }
                }
            }
        }
    }

    Ok(CapmResult {
        k_dv,
        p_cols,
        m_indep,
        has_const,
        n_obs: n_obs_eff,
        betas,
        b: b_flat,
        v,
        alphas,
        resids,
        factors: factors.to_vec(),
        row_weights: is_fw.then_some(w_vec),
        n_clust,
        hac_lag,
    })
}

#[derive(Debug, Clone)]
pub struct GrsResult {
    pub n_obs: usize,
    pub k_dv: usize,
    pub k_indep: usize,
    pub finite: bool,
    pub stat: f64,
    pub df_num: usize,
    pub df_den: Option<usize>,
    pub p: f64,
}

pub fn compute_grstest(capm: &CapmResult, finite: bool) -> Result<GrsResult, String> {
    if !capm.has_const {
        return Err("estat grstest requires a constant term in the CAPM regression".to_string());
    }
    let k = capm.k_dv;
    let p = capm.p_cols;
    let m = capm.m_indep;
    let t = capm.n_obs;
    let a = &capm.alphas;
    if !finite {
        let mut v_aa = vec![vec![0.0; k]; k];
        for i in 0..k {
            for j in 0..k {
                v_aa[i][j] = capm.v[i * p + (p - 1)][j * p + (p - 1)];
            }
        }
        let v_inv = invert_matrix(&v_aa)?;
        let chi2 = quad_form(a, &v_inv);
        let pval = chi2_sf(chi2, k as f64);
        Ok(GrsResult {
            n_obs: t,
            k_dv: k,
            k_indep: m,
            finite: false,
            stat: chi2,
            df_num: k,
            df_den: None,
            p: pval,
        })
    } else {
        if t <= k + m {
            return Err("insufficient degrees of freedom for finite-sample GRS test".to_string());
        }
        let tf = t as f64;
        let factor_term = if m == 0 {
            1.0
        } else {
            // Factor mean and population covariance Omega = (1/T) sum (x_t - xbar)(x_t - xbar)'
            let (xbar, omega) = if let Some(ref rw) = capm.row_weights {
                let mut mu = vec![0.0; m];
                for (row, &wt) in capm.factors.iter().zip(rw.iter()) {
                    for j in 0..m {
                        mu[j] += wt * row[j];
                    }
                }
                for v in &mut mu {
                    *v /= tf;
                }
                let mut cov = vec![vec![0.0; m]; m];
                for (row, &wt) in capm.factors.iter().zip(rw.iter()) {
                    for a in 0..m {
                        let da = row[a] - mu[a];
                        for b in 0..m {
                            cov[a][b] += wt * da * (row[b] - mu[b]);
                        }
                    }
                }
                for row in &mut cov {
                    for v in row.iter_mut() {
                        *v /= tf;
                    }
                }
                (mu, cov)
            } else {
                sample_mean_cov(&capm.factors, 0)
            };
            let om_inv = invert_matrix(&omega)?;
            1.0 + quad_form(&xbar, &om_inv)
        };
        // Verified against Stata 19 output: Sigma_hat divisor is (T - M - 1), NOT (T - K - 1).
        let denom_sig = (t - m - 1) as f64;
        let mut sig = vec![vec![0.0; k]; k];
        for (idx, row) in capm.resids.iter().enumerate() {
            let wt = capm.row_weights.as_ref().map(|rw| rw[idx]).unwrap_or(1.0);
            for i in 0..k {
                for j in 0..k {
                    sig[i][j] += wt * row[i] * row[j];
                }
            }
        }
        for row in &mut sig {
            for v in row.iter_mut() {
                *v /= denom_sig;
            }
        }
        let sig_inv = invert_matrix(&sig)?;
        let f_stat = (tf * ((t - k - m) as f64) / ((k as f64) * denom_sig))
            * (1.0 / factor_term)
            * quad_form(a, &sig_inv);
        let pval = f_sf(f_stat, k as f64, (t - k - m) as f64);
        Ok(GrsResult {
            n_obs: t,
            k_dv: k,
            k_indep: m,
            finite: true,
            stat: f_stat,
            df_num: k,
            df_den: Some(t - k - m),
            p: pval,
        })
    }
}

// ---------------------------------------------------------------------------
// finregress fmb
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct FmbResult {
    pub n_obs: usize,
    pub k_dv: usize,
    pub m_indep: usize,
    pub b: Vec<f64>,               // M + 1 (factors..., _cons)
    pub v: Vec<Vec<f64>>,          // (M + 1) x (M + 1)
    pub betas: Vec<Vec<f64>>,      // K x M (first-stage loadings)
    pub sigma_e: Vec<Vec<f64>>,    // K x K (first-stage residual cov, /T)
    pub theta_t: Vec<Vec<f64>>,    // T x (M + 1) period-by-period estimates
    pub df_m: usize,
    pub df_r: usize,
}

pub fn compute_fmb(
    y_mat: &[Vec<f64>],    // T x K (excess returns)
    factors: &[Vec<f64>],  // T x M (adjusted factors, no constant)
    first_stage_const: bool,
    gls: bool,
    dfk: bool,
    shanken: bool,
) -> Result<FmbResult, String> {
    let t_obs = y_mat.len();
    if t_obs < 2 {
        return Err("insufficient observations".to_string());
    }
    let k_dv = y_mat[0].len();
    let m_indep = factors[0].len();
    let p1 = m_indep + usize::from(first_stage_const);
    if t_obs <= p1 {
        return Err("insufficient time-series observations for first stage".to_string());
    }
    if k_dv <= m_indep + 1 {
        return Err("number of dependent variables must exceed number of factors plus 1".to_string());
    }

    // First stage: time-series OLS of each asset on factors (+ const if enabled)
    let mut x1 = vec![vec![0.0; p1]; t_obs];
    for t in 0..t_obs {
        for j in 0..m_indep {
            x1[t][j] = factors[t][j];
        }
        if first_stage_const {
            x1[t][m_indep] = 1.0;
        }
    }
    let mut xtx = vec![vec![0.0; p1]; p1];
    for t in 0..t_obs {
        for a in 0..p1 {
            for b in 0..p1 {
                xtx[a][b] += x1[t][a] * x1[t][b];
            }
        }
    }
    let xtx_inv = invert_matrix(&xtx)?;

    let mut betas = vec![vec![0.0; m_indep]; k_dv];
    let mut resids = vec![vec![0.0; k_dv]; t_obs];
    for eq in 0..k_dv {
        let mut xty = vec![0.0; p1];
        for t in 0..t_obs {
            let yt = y_mat[t][eq];
            for a in 0..p1 {
                xty[a] += x1[t][a] * yt;
            }
        }
        let b1 = mat_vec(&xtx_inv, &xty);
        betas[eq].copy_from_slice(&b1[..m_indep]);
        for t in 0..t_obs {
            resids[t][eq] = y_mat[t][eq] - dot(&x1[t], &b1);
        }
    }

    let tf = t_obs as f64;
    let mut sigma_e = vec![vec![0.0; k_dv]; k_dv];
    for row in &resids {
        for i in 0..k_dv {
            for j in 0..k_dv {
                sigma_e[i][j] += row[i] * row[j];
            }
        }
    }
    for row in &mut sigma_e {
        for v in row.iter_mut() {
            *v /= tf;
        }
    }

    // Second stage design Z = [B, 1_K] (K x (M + 1))
    let q = m_indep + 1;
    let mut z = vec![vec![0.0; q]; k_dv];
    for i in 0..k_dv {
        for j in 0..m_indep {
            z[i][j] = betas[i][j];
        }
        z[i][m_indep] = 1.0;
    }
    let zt = mat_transpose(&z);
    let w_proj = if !gls {
        let ztz = mat_mul(&zt, &z);
        let ztz_inv = invert_matrix(&ztz)?;
        mat_mul(&ztz_inv, &zt)
    } else {
        let s_inv = invert_matrix(&sigma_e)?;
        let zts = mat_mul(&zt, &s_inv);
        let ztsz = mat_mul(&zts, &z);
        let ztsz_inv = invert_matrix(&ztsz)?;
        mat_mul(&ztsz_inv, &zts)
    };

    let mut theta_t = Vec::with_capacity(t_obs);
    let mut theta_bar = vec![0.0; q];
    for t in 0..t_obs {
        let th = mat_vec(&w_proj, &y_mat[t]);
        for j in 0..q {
            theta_bar[j] += th[j];
        }
        theta_t.push(th);
    }
    for v in &mut theta_bar {
        *v /= tf;
    }

    let denom = if dfk { tf * (tf - 1.0) } else { tf * tf };
    let mut v = vec![vec![0.0; q]; q];
    for th in &theta_t {
        for i in 0..q {
            let di = th[i] - theta_bar[i];
            for j in 0..q {
                v[i][j] += di * (th[j] - theta_bar[j]);
            }
        }
    }
    for row in &mut v {
        for val in row.iter_mut() {
            *val /= denom;
        }
    }

    if shanken {
        let (_xbar, sig_x) = sample_mean_cov(factors, 0);
        let sig_x_inv = invert_matrix(&sig_x)?;
        let c_sh = quad_form(&theta_bar[..m_indep], &sig_x_inv);
        let mut sig_pad = vec![vec![0.0; q]; q];
        for i in 0..m_indep {
            for j in 0..m_indep {
                sig_pad[i][j] = sig_x[i][j];
            }
        }
        for i in 0..q {
            for j in 0..q {
                v[i][j] = (1.0 / tf) * ((1.0 + c_sh) * (tf * v[i][j] - sig_pad[i][j]) + sig_pad[i][j]);
            }
        }
    }

    Ok(FmbResult {
        n_obs: t_obs,
        k_dv,
        m_indep,
        b: theta_bar,
        v,
        betas,
        sigma_e,
        theta_t,
        df_m: m_indep,
        df_r: t_obs - 1,
    })
}

// ---------------------------------------------------------------------------
// finvalrisk helpers (historical & normal)
// ---------------------------------------------------------------------------

pub fn stata_pctile(vals: &[f64], p_pct: f64, altdef: bool) -> f64 {
    let mut xs: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    if xs.is_empty() {
        return f64::NAN;
    }
    xs.sort_by(|a, b| a.total_cmp(b));
    let n = xs.len();
    let nf = n as f64;
    if !altdef {
        let p_pos = nf * p_pct / 100.0;
        let i = p_pos.floor() as usize;
        if (i as f64 - p_pos).abs() < 1e-12 && i >= 1 && i < n {
            0.5 * (xs[i - 1] + xs[i])
        } else {
            let idx = (i).min(n - 1);
            xs[idx]
        }
    } else {
        let u = (nf + 1.0) * p_pct / 100.0;
        let i = u.floor() as isize;
        let h = u - (i as f64);
        let lo = if i <= 0 { xs[0] } else { xs[(i as usize).min(n) - 1] };
        let hi = if i + 1 > (n as isize) {
            xs[n - 1]
        } else {
            xs[((i + 1).max(1) as usize) - 1]
        };
        (1.0 - h) * lo + h * hi
    }
}

pub fn normal_var_quantile(vals: &[f64], p_pct: f64) -> f64 {
    let n = vals.len();
    if n < 2 {
        return f64::NAN;
    }
    let nf = n as f64;
    let mu = vals.iter().sum::<f64>() / nf;
    let var = vals.iter().map(|&v| (v - mu).powi(2)).sum::<f64>() / (nf - 1.0);
    mu + var.sqrt() * normal_inv_cdf(p_pct / 100.0)
}

/// Standardized Student-t quantile with unit variance (df > 2).
pub fn std_t_quantile(p: f64, df: f64) -> f64 {
    t_inv_cdf(p, df) * ((df - 2.0) / df).sqrt()
}

/// Standardized GED quantile with unit variance (shape nu > 0).
pub fn std_ged_quantile(p: f64, nu: f64) -> f64 {
    use crate::regression::ln_gamma;
    let log_lam = -2.0_f64.ln() / nu + 0.5 * (ln_gamma(1.0 / nu) - ln_gamma(3.0 / nu));
    let lam = log_lam.exp();
    let a = 1.0 / nu;
    if p < 0.5 {
        let q = crate::distributions::inv_gammap(a, 1.0 - 2.0 * p).unwrap_or(f64::NAN);
        -lam * (2.0 * q).powf(1.0 / nu)
    } else if p > 0.5 {
        let q = crate::distributions::inv_gammap(a, 2.0 * p - 1.0).unwrap_or(f64::NAN);
        lam * (2.0 * q).powf(1.0 / nu)
    } else {
        0.0
    }
}
