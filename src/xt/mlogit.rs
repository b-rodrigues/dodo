#![allow(clippy::needless_range_loop)]
//! Pure numerical engines for Stata 19 `[XT] xtmlogit`:
//! - Random-effects multinomial logistic regression (`re`, all 5 `covariance()`
//!   structures, multi-dimensional Naylor-Smith `mvaghermite` and nonadaptive
//!   `ghermite` quadrature, exact analytical gradient, delta-method natural
//!   variance/covariance reporting, EB posterior means for `pcr`/`xb`).
//! - Conditional fixed-effects multinomial logistic regression (`fe`, exact
//!   Chamberlain 1980 permutation likelihood and `rsample(pct[, rseed(seed)])`
//!   sampled conditional pseudolikelihood with cluster-robust sandwich VCE).

use crate::regression::{chi2_sf, invert_matrix, sandwich_matrix, solve_linear_system};
use crate::rng::Mt64;
use crate::xt::{log_sum_exp, GhRule, IntMethod};

/// Random-effects covariance structure for `xtmlogit, re`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum XtmlogitCov {
    Independent,
    Unstructured,
    Shared,
    Identity,
    Exchangeable,
}

impl XtmlogitCov {
    pub fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "independent" | "ind" | "indep" => Ok(Self::Independent),
            "unstructured" | "uns" | "unstruct" | "unstruc" => Ok(Self::Unstructured),
            "shared" | "sha" => Ok(Self::Shared),
            "identity" | "id" | "iden" => Ok(Self::Identity),
            "exchangeable" | "exc" | "exch" => Ok(Self::Exchangeable),
            other => Err(crate::errors::rc_err(198, format!("invalid covariance({other})"))),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Independent => "independent",
            Self::Unstructured => "unstructured",
            Self::Shared => "shared",
            Self::Identity => "identity",
            Self::Exchangeable => "exchangeable",
        }
    }

    /// Number of unconstrained variance/covariance parameters for `r = k_out - 1` nonbase equations.
    pub fn n_var_params(self, r: usize) -> usize {
        match self {
            Self::Independent => r,
            Self::Unstructured => r * (r + 1) / 2,
            Self::Shared => 1,
            Self::Identity => 1,
            Self::Exchangeable => if r > 1 { 2 } else { 1 },
        }
    }

    /// Number of latent random-effect dimensions integrated by Gauss-Hermite quadrature.
    pub fn n_re_dims(self, r: usize) -> usize {
        match self {
            Self::Shared => 1,
            _ => r,
        }
    }
}

/// Input specification for `fit_xtmlogit_re`.
pub struct XtmlogitReInput<'a> {
    pub panels: &'a [Vec<usize>],
    pub y_idx: &'a [usize], // outcome index in 0..k_out (base_idx mapped as given)
    pub x_mat: &'a [Vec<f64>], // row-major for kept rows (indexed 0..n_obs)
    pub k_out: usize,
    pub base_idx: usize,
    pub n_obs: usize,
    pub p_x: usize, // includes constant if present
    pub has_cons: bool,
    pub cov: XtmlogitCov,
    pub intmethod: IntMethod,
    pub n_quad: usize,
    pub robust_clusters: Option<&'a [usize]>, // cluster id per panel (0..n_clust) if robust/cluster
    pub n_clust: usize,
}

/// Output from `fit_xtmlogit_re`.
#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtmlogitReResult {
    pub beta: Vec<Vec<f64>>,            // [r][p_x]
    pub var_theta: Vec<f64>,            // unconstrained variance params
    pub var_nat_names: Vec<String>,     // e.g. "var(u1)", "var(u2)", "cov(u1,u2)"
    pub var_nat_vals: Vec<f64>,         // natural-scale variance/covariance estimates
    pub var_nat_is_var: Vec<bool>,      // true for variance (log-scale CI), false for covariance (Wald CI)
    pub theta_full: Vec<f64>,           // [beta..., var_nat...]
    pub vcov_full: Vec<Vec<f64>>,       // natural-scale VCE matching theta_full
    pub ses_full: Vec<f64>,
    pub raw_theta: Vec<f64>,            // [beta..., var_theta...]
    pub raw_vcov: Vec<Vec<f64>>,
    pub sigma_u: Vec<Vec<f64>>,         // r x r covariance matrix of random effects
    pub chol_l: Vec<Vec<f64>>,          // n_re_dims x n_re_dims (or r x n_re_dims) mapping psi -> u
    pub eb_u: Vec<Vec<f64>>,            // [n_panels][r] empirical Bayes posterior mean u_hat_i
    pub obs_scores: Vec<Vec<f64>>,      // [n_obs][r] equation-level scores d ll_i / d eta_{it}^{(k)}
    pub ll: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub df_c: usize,
    pub p_c: f64,
    pub converged: bool,
    pub n_iter: usize,
}

/// Input specification for `fit_xtmlogit_fe`.
pub struct XtmlogitFeInput<'a> {
    pub panels: &'a [Vec<usize>], // kept panels only (outcome varies within panel)
    pub y_idx: &'a [usize],       // outcome index in 0..k_out
    pub x_mat: &'a [Vec<f64>],    // [n_obs][p_x] (NO constant column)
    pub k_out: usize,
    pub base_idx: usize,
    pub p_x: usize,
    pub rsample_pct: Option<f64>,
    pub rseed: Option<u64>,
    pub force_robust: bool,
}

/// Output from `fit_xtmlogit_fe`.
#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtmlogitFeResult {
    pub beta: Vec<Vec<f64>>,       // [r][p_x]
    pub theta: Vec<f64>,           // flattened [beta_0..., beta_{r-1}...]
    pub vcov: Vec<Vec<f64>>,
    pub ses: Vec<f64>,
    pub obs_scores: Vec<Vec<f64>>, // [n_obs][r] equation-level scores d ll_i / d eta_{it}^{(k)}
    pub ll: f64,
    pub ll_0: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub n_perm_total: u64,
    pub n_perm_sampled: u64,
    pub is_robust: bool,
    pub converged: bool,
    pub n_iter: usize,
}

// ---------------------------------------------------------------------------
// Linear algebra & Cholesky helpers
// ---------------------------------------------------------------------------

fn cholesky_lower(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let d = a.len();
    let mut l = vec![vec![0.0; d]; d];
    for i in 0..d {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if !s.is_finite() || s <= 0.0 {
                    return None;
                }
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some(l)
}

fn cholesky_lower_pd(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let d = a.len();
    let mut sym = a.to_vec();
    for i in 0..d {
        for j in (i + 1)..d {
            let avg = 0.5 * (sym[i][j] + sym[j][i]);
            sym[i][j] = avg;
            sym[j][i] = avg;
        }
    }
    if let Some(l) = cholesky_lower(&sym) {
        return l;
    }
    let max_d = (0..d).map(|i| sym[i][i].abs()).fold(1.0_f64, f64::max);
    let mut ridge = 1e-10 * max_d;
    for _ in 0..12 {
        let mut s = sym.clone();
        for (i, row) in s.iter_mut().enumerate().take(d) {
            row[i] = row[i].max(0.0) + ridge;
        }
        if let Some(l) = cholesky_lower(&s) {
            return l;
        }
        ridge *= 10.0;
    }
    let mut eye = vec![vec![0.0; d]; d];
    for (i, row) in eye.iter_mut().enumerate().take(d) {
        row[i] = 1.0;
    }
    eye
}

fn log_det_lower(l: &[Vec<f64>]) -> f64 {
    l.iter().enumerate().map(|(i, row)| row[i].max(1e-300).ln()).sum()
}

fn safe_invert_sym(m: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    if let Ok(inv) = invert_matrix(m) {
        return Ok(inv);
    }
    let p = m.len();
    let base = (0..p).map(|i| m[i][i].abs()).fold(1.0_f64, f64::max);
    let mut lam = 1e-10 * base;
    for _ in 0..10 {
        let mut mr = m.to_vec();
        for (i, row) in mr.iter_mut().enumerate().take(p) {
            row[i] += lam;
        }
        if let Ok(inv) = invert_matrix(&mr) {
            return Ok(inv);
        }
        lam *= 10.0;
    }
    Err("singular information matrix".to_string())
}

fn wald_chi2_subset(beta: &[f64], vcov: &[Vec<f64>], idxs: &[usize]) -> (f64, usize) {
    let df = idxs.len();
    if df == 0 {
        return (0.0, 0);
    }
    let mut vsub = vec![vec![0.0; df]; df];
    let mut bsub = Vec::with_capacity(df);
    for (a, &ia) in idxs.iter().enumerate() {
        bsub.push(beta[ia]);
        for (b, &ib) in idxs.iter().enumerate() {
            vsub[a][b] = vcov[ia][ib];
        }
    }
    let Ok(vinv) = invert_matrix(&vsub) else {
        return (0.0, df);
    };
    let mut q = 0.0;
    for a in 0..df {
        for b in 0..df {
            q += bsub[a] * vinv[a][b] * bsub[b];
        }
    }
    (q.max(0.0), df)
}

pub type NdGhGrid = (Vec<Vec<f64>>, Vec<f64>, Vec<f64>);

/// Build tensor-product standard-normal Gauss-Hermite nodes `a_m` (`dim`-vec),
/// `log_w_m`, and `0.5 * ||a_m||^2`, rejecting grids that overflow or exceed
/// `MAX_ND_GH_NODES`.
pub fn try_build_nd_gh_grid(rule: &GhRule, dim: usize) -> Result<NdGhGrid, String> {
    const MAX_ND_GH_NODES: usize = 250_000;
    let q = rule.z.len();
    let total = q
        .checked_pow(dim as u32)
        .filter(|&t| t <= MAX_ND_GH_NODES)
        .ok_or_else(|| {
            crate::errors::rc_err(
                498,
                format!(
                    "quadrature grid too large ({q}^{dim} exceeds {MAX_ND_GH_NODES} nodes); reduce intpoints() or outcome categories"
                ),
            )
        })?;
    let mut nodes = Vec::with_capacity(total);
    let mut log_w = Vec::with_capacity(total);
    let mut half_norm2 = Vec::with_capacity(total);
    for m in 0..total {
        let mut idx = m;
        let mut node = Vec::with_capacity(dim);
        let mut lw = 0.0;
        let mut n2 = 0.0;
        for _ in 0..dim {
            let k = idx % q;
            idx /= q;
            let zk = rule.z[k];
            node.push(zk);
            lw += rule.log_w[k];
            n2 += zk * zk;
        }
        nodes.push(node);
        log_w.push(lw);
        half_norm2.push(0.5 * n2);
    }
    Ok((nodes, log_w, half_norm2))
}

/// Build mapping matrix `L` of shape `[r][dim]` from unconstrained `var_theta`
/// where `u = L * psi`, `psi ~ N(0, I_dim)`, and `Sigma_u = L * L'`.
fn build_loading_matrix(cov: XtmlogitCov, r: usize, var_theta: &[f64]) -> Vec<Vec<f64>> {
    let dim = cov.n_re_dims(r);
    let mut l = vec![vec![0.0; dim]; r];
    match cov {
        XtmlogitCov::Independent => {
            for k in 0..r {
                l[k][k] = (0.5 * var_theta[k].clamp(-25.0, 20.0)).exp();
            }
        }
        XtmlogitCov::Unstructured => {
            let mut pos = 0usize;
            for i in 0..r {
                for j in 0..=i {
                    if i == j {
                        l[i][j] = var_theta[pos].clamp(-12.5, 10.0).exp();
                    } else {
                        l[i][j] = var_theta[pos].clamp(-100.0, 100.0);
                    }
                    pos += 1;
                }
            }
        }
        XtmlogitCov::Shared => {
            let sd = (0.5 * var_theta[0].clamp(-25.0, 20.0)).exp();
            for row in l.iter_mut().take(r) {
                row[0] = sd;
            }
        }
        XtmlogitCov::Identity => {
            let sd = (0.5 * var_theta[0].clamp(-25.0, 20.0)).exp();
            for k in 0..r {
                l[k][k] = sd;
            }
        }
        XtmlogitCov::Exchangeable => {
            let v = var_theta[0].clamp(-25.0, 20.0).exp();
            let rho = if r > 1 {
                let lo = -1.0 / ((r - 1) as f64) + 1e-6;
                let hi = 1.0 - 1e-6;
                let t = var_theta[1].clamp(-15.0, 15.0);
                let s = 1.0 / (1.0 + (-t).exp());
                lo + (hi - lo) * s
            } else {
                0.0
            };
            let mut sig = vec![vec![v * rho; r]; r];
            for (k, row) in sig.iter_mut().enumerate().take(r) {
                row[k] = v;
            }
            l = cholesky_lower_pd(&sig);
        }
    }
    l
}

fn sigma_from_loading(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let r = l.len();
    let dim = l[0].len();
    let mut s = vec![vec![0.0; r]; r];
    for i in 0..r {
        for j in 0..r {
            let mut acc = 0.0;
            for k in 0..dim {
                acc += l[i][k] * l[j][k];
            }
            s[i][j] = acc;
        }
    }
    s
}

/// Natural variance/covariance parameter names, values, and `is_var` flags.
fn natural_var_params(cov: XtmlogitCov, r: usize, var_theta: &[f64]) -> (Vec<String>, Vec<f64>, Vec<bool>) {
    let l = build_loading_matrix(cov, r, var_theta);
    let sig = sigma_from_loading(&l);
    match cov {
        XtmlogitCov::Independent => {
            let names = (0..r).map(|k| format!("var(u{})", k + 1)).collect();
            let vals = (0..r).map(|k| sig[k][k]).collect();
            let is_var = vec![true; r];
            (names, vals, is_var)
        }
        XtmlogitCov::Unstructured => {
            let mut names = Vec::new();
            let mut vals = Vec::new();
            let mut is_var = Vec::new();
            for k in 0..r {
                names.push(format!("var(u{})", k + 1));
                vals.push(sig[k][k]);
                is_var.push(true);
            }
            for i in 0..r {
                for j in (i + 1)..r {
                    names.push(format!("cov(u{},u{})", i + 1, j + 1));
                    vals.push(sig[i][j]);
                    is_var.push(false);
                }
            }
            (names, vals, is_var)
        }
        XtmlogitCov::Shared => {
            (vec!["var(u1)".to_string()], vec![sig[0][0]], vec![true])
        }
        XtmlogitCov::Identity => {
            (vec!["var(u1)".to_string()], vec![sig[0][0]], vec![true])
        }
        XtmlogitCov::Exchangeable => {
            if r > 1 {
                (
                    vec!["var(u1)".to_string(), "cov(u1,u2)".to_string()],
                    vec![sig[0][0], sig[0][1]],
                    vec![true, false],
                )
            } else {
                (vec!["var(u1)".to_string()], vec![sig[0][0]], vec![true])
            }
        }
    }
}

/// Evaluate log softmax `sum_t [eta_{y_t} - log(1 + sum_{k=0}^{r-1} exp(eta_k))]`
/// for a panel given `eta0[local_t][k]` and random effect `u[k]`, using `nonbase_map`.
#[inline]
fn panel_loglik_at_u(
    rows: &[usize],
    y_idx: &[usize],
    nonbase_of: &[Option<usize>],
    eta0: &[Vec<f64>], // [row][r]
    u: &[f64],
    r: usize,
) -> f64 {
    let mut ll = 0.0_f64;
    for &row in rows {
        let eb = &eta0[row];
        let mut mx = 0.0_f64;
        for k in 0..r {
            let ek = eb[k] + u[k];
            if ek > mx {
                mx = ek;
            }
        }
        let mut sum_e = (-mx).exp();
        for k in 0..r {
            sum_e += (eb[k] + u[k] - mx).exp();
        }
        let lse = mx + sum_e.ln();
        if let Some(yk) = nonbase_of[y_idx[row]] {
            ll += (eb[yk] + u[yk]) - lse;
        } else {
            ll -= lse;
        }
    }
    ll
}

/// Map outcome index `0..k_out` to `Option<0..r>` (None for `base_idx`).
fn make_nonbase_map(k_out: usize, base_idx: usize) -> Vec<Option<usize>> {
    let mut out = vec![None; k_out];
    let mut next = 0usize;
    for (k, slot) in out.iter_mut().enumerate().take(k_out) {
        if k != base_idx {
            *slot = Some(next);
            next += 1;
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Pooled multinomial logit (comparison model & warm start)
// ---------------------------------------------------------------------------

fn fit_pooled_mnl(
    panels: &[Vec<usize>],
    y_idx: &[usize],
    nonbase_of: &[Option<usize>],
    x_mat: &[Vec<f64>],
    r: usize,
    p_x: usize,
) -> (Vec<f64>, f64) {
    let dim = r * p_x;
    let mut theta = vec![0.0_f64; dim];
    let eval_fg = |th: &[f64], need_h: bool| -> (f64, Vec<f64>, Vec<Vec<f64>>) {
        let mut ll = 0.0_f64;
        let mut grad = vec![0.0_f64; dim];
        let mut neg_h = if need_h { vec![vec![0.0_f64; dim]; dim] } else { Vec::new() };
        let mut probs = vec![0.0_f64; r];
        let mut etas = vec![0.0_f64; r];
        for grp in panels {
            for &row in grp {
                let x = &x_mat[row];
                let mut mx = 0.0_f64;
                for k in 0..r {
                    let off = k * p_x;
                    let mut e = 0.0;
                    for j in 0..p_x {
                        e += x[j] * th[off + j];
                    }
                    etas[k] = e;
                    if e > mx {
                        mx = e;
                    }
                }
                let mut sum_e = (-mx).exp();
                for k in 0..r {
                    sum_e += (etas[k] - mx).exp();
                }
                let lse = mx + sum_e.ln();
                for k in 0..r {
                    probs[k] = (etas[k] - lse).exp();
                }
                let yk_opt = nonbase_of[y_idx[row]];
                if let Some(yk) = yk_opt {
                    ll += etas[yk] - lse;
                } else {
                    ll -= lse;
                }
                for k in 0..r {
                    let diff = if yk_opt == Some(k) { 1.0 - probs[k] } else { -probs[k] };
                    let off = k * p_x;
                    for j in 0..p_x {
                        grad[off + j] += diff * x[j];
                    }
                }
                if need_h {
                    for k1 in 0..r {
                        let o1 = k1 * p_x;
                        let p1 = probs[k1];
                        for k2 in k1..r {
                            let o2 = k2 * p_x;
                            let w = if k1 == k2 { p1 * (1.0 - p1) } else { -p1 * probs[k2] };
                            for j1 in 0..p_x {
                                let wx1 = w * x[j1];
                                for j2 in 0..p_x {
                                    neg_h[o1 + j1][o2 + j2] += wx1 * x[j2];
                                }
                            }
                        }
                    }
                }
            }
        }
        if need_h {
            for i in 0..dim {
                for j in (i + 1)..dim {
                    neg_h[j][i] = neg_h[i][j];
                }
            }
        }
        (ll, grad, neg_h)
    };
    for _ in 0..40 {
        let (ll, grad, neg_h) = eval_fg(&theta, true);
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-9 {
            return (theta, ll);
        }
        let step = match solve_linear_system(&neg_h, &grad) {
            Ok(s) if s.iter().all(|v| v.is_finite()) => s,
            _ => {
                let mut a = neg_h;
                let max_d = (0..dim).map(|i| a[i][i].abs()).fold(1.0_f64, f64::max);
                for (i, row) in a.iter_mut().enumerate().take(dim) {
                    row[i] += 1e-6 * max_d;
                }
                solve_linear_system(&a, &grad).unwrap_or_else(|_| grad.clone())
            }
        };
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        while alpha > 1e-8 {
            let cand: Vec<f64> = theta.iter().zip(step.iter()).map(|(t, s)| t + alpha * s).collect();
            let (cll, _, _) = eval_fg(&cand, false);
            if cll.is_finite() && cll >= ll - 1e-12 {
                theta = cand;
                accepted = true;
                if (cll - ll).abs() < 1e-12 && step.iter().all(|s| (alpha * s).abs() < 1e-9) {
                    return (theta, cll);
                }
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            return (theta, ll);
        }
    }
    let (ll, _, _) = eval_fg(&theta, false);
    (theta, ll)
}

// ---------------------------------------------------------------------------
// 1. Random-effects multinomial logit (`xtmlogit, re`)
// ---------------------------------------------------------------------------

#[derive(Clone)]
struct PanelAdapt {
    mu: Vec<f64>,      // dim
    chol: Vec<Vec<f64>>, // dim x dim lower-triangular
}

/// Perform Naylor-Smith adaptation for all panels at fixed `(eta0, L)`.
#[allow(clippy::too_many_arguments)]
fn adapt_all_panels_nd(
    panels: &[Vec<usize>],
    y_idx: &[usize],
    nonbase_of: &[Option<usize>],
    eta0: &[Vec<f64>],
    l_mat: &[Vec<f64>],
    dim: usize,
    r: usize,
    nodes: &[Vec<f64>],
    log_w: &[f64],
    half_n2: &[f64],
    adapts: &mut [PanelAdapt],
    max_iter: usize,
    adapt_scale: bool,
) {
    let m_tot = nodes.len();
    let mut psi = vec![0.0_f64; dim];
    let mut u = vec![0.0_f64; r];
    let mut psi_all = vec![vec![0.0_f64; dim]; m_tot];
    let mut lterms = vec![0.0_f64; m_tot];
    let mut wts = vec![0.0_f64; m_tot];
    let mut mu_new = vec![0.0_f64; dim];
    let mut v_new = vec![vec![0.0_f64; dim]; dim];

    for (pi, rows) in panels.iter().enumerate() {
        let ad = &mut adapts[pi];
        for _ in 0..max_iter {
            let ldet = log_det_lower(&ad.chol);
            for m in 0..m_tot {
                let am = &nodes[m];
                let mut psi_n2 = 0.0;
                for d in 0..dim {
                    let mut v = ad.mu[d];
                    for j in 0..=d {
                        v += ad.chol[d][j] * am[j];
                    }
                    psi[d] = v;
                    psi_all[m][d] = v;
                    psi_n2 += v * v;
                }
                for k in 0..r {
                    let mut uk = 0.0;
                    for d in 0..dim {
                        uk += l_mat[k][d] * psi[d];
                    }
                    u[k] = uk;
                }
                let ll_im = panel_loglik_at_u(rows, y_idx, nonbase_of, eta0, &u, r);
                lterms[m] = ldet + log_w[m] + half_n2[m] - 0.5 * psi_n2 + ll_im;
            }
            let ll_i = log_sum_exp(&lterms);
            if !ll_i.is_finite() {
                break;
            }
            for d in 0..dim {
                mu_new[d] = 0.0;
            }
            for m in 0..m_tot {
                let pm = (lterms[m] - ll_i).exp();
                wts[m] = pm;
                for d in 0..dim {
                    mu_new[d] += pm * psi_all[m][d];
                }
            }
            let mut max_chg = 0.0_f64;
            for d in 0..dim {
                max_chg = max_chg.max((mu_new[d] - ad.mu[d]).abs());
            }
            ad.mu.copy_from_slice(&mu_new);
            if adapt_scale {
                for d1 in 0..dim {
                    for d2 in 0..dim {
                        v_new[d1][d2] = 0.0;
                    }
                }
                for m in 0..m_tot {
                    let pm = wts[m];
                    for d1 in 0..dim {
                        let d_a = psi_all[m][d1] - mu_new[d1];
                        for d2 in d1..dim {
                            v_new[d1][d2] += pm * d_a * (psi_all[m][d2] - mu_new[d2]);
                        }
                    }
                }
                for d1 in 0..dim {
                    for d2 in (d1 + 1)..dim {
                        v_new[d2][d1] = v_new[d1][d2];
                    }
                    v_new[d1][d1] = v_new[d1][d1].clamp(1e-6, 25.0);
                }
                let chol_new = cholesky_lower_pd(&v_new);
                for d1 in 0..dim {
                    for d2 in 0..=d1 {
                        max_chg = max_chg.max((chol_new[d1][d2] - ad.chol[d1][d2]).abs());
                    }
                }
                ad.chol = chol_new;
            }
            if max_chg < 1e-6 {
                break;
            }
        }
    }
}

/// Evaluate total log-likelihood, analytical gradient wrt `raw_theta`, and optional
/// per-observation scores (for robust VCE / `predict, scores`).
#[allow(clippy::too_many_arguments)]
fn eval_xtmlogit_re_lg(
    inp: &XtmlogitReInput<'_>,
    nonbase_of: &[Option<usize>],
    nodes: &[Vec<f64>],
    log_w: &[f64],
    half_n2: &[f64],
    adapts: &[PanelAdapt],
    theta: &[f64],
    need_grad: bool,
    need_panel_scores: bool,
) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    let r = inp.k_out - 1;
    let p_x = inp.p_x;
    let p_beta = r * p_x;
    let k_var = inp.cov.n_var_params(r);
    let total_p = p_beta + k_var;
    let dim = inp.cov.n_re_dims(r);
    let m_tot = nodes.len();

    let var_theta = &theta[p_beta..total_p];
    let l_mat = build_loading_matrix(inp.cov, r, var_theta);

    // Precompute dL / d(var_theta[s]) via exact formula (or tiny central diff for exchangeable)
    let mut dl_dv: Vec<Vec<Vec<f64>>> = Vec::new();
    if need_grad || need_panel_scores {
        dl_dv = Vec::with_capacity(k_var);
        for s in 0..k_var {
            let h = 1e-7 * (1.0 + var_theta[s].abs());
            let mut tp = var_theta.to_vec();
            let mut tm = var_theta.to_vec();
            tp[s] += h;
            tm[s] -= h;
            let lp = build_loading_matrix(inp.cov, r, &tp);
            let lm = build_loading_matrix(inp.cov, r, &tm);
            let mut d = vec![vec![0.0; dim]; r];
            for i in 0..r {
                for j in 0..dim {
                    d[i][j] = (lp[i][j] - lm[i][j]) / (2.0 * h);
                }
            }
            dl_dv.push(d);
        }
    }

    let mut total_ll = 0.0_f64;
    let mut grad = if need_grad { vec![0.0_f64; total_p] } else { Vec::new() };
    let mut panel_scores = if need_panel_scores {
        vec![vec![0.0_f64; total_p]; inp.panels.len()]
    } else {
        Vec::new()
    };

    let mut psi_all = vec![vec![0.0_f64; dim]; m_tot];
    let mut u_all = vec![vec![0.0_f64; r]; m_tot];
    let mut lterms = vec![0.0_f64; m_tot];
    let mut etas = vec![0.0_f64; r];
    let mut probs = vec![0.0_f64; r];
    let mut g_l = vec![vec![0.0_f64; dim]; r];
    let mut g_panel = vec![0.0_f64; total_p];
    let mut row_eta0: Vec<Vec<f64>> = Vec::new();

    for (pi, rows) in inp.panels.iter().enumerate() {
        let t_len = rows.len();
        row_eta0.resize(t_len, vec![0.0; r]);
        for (li, &row) in rows.iter().enumerate() {
            let x = &inp.x_mat[row];
            for k in 0..r {
                let off = k * p_x;
                let mut e = 0.0;
                for j in 0..p_x {
                    e += x[j] * theta[off + j];
                }
                row_eta0[li][k] = e;
            }
        }
        let ad = &adapts[pi];
        let is_adapt = matches!(inp.intmethod, IntMethod::Mvaghermite | IntMethod::Aghermite);
        let ldet = if is_adapt { log_det_lower(&ad.chol) } else { 0.0 };

        for m in 0..m_tot {
            let am = &nodes[m];
            let mut psi_n2 = 0.0;
            if is_adapt {
                for d in 0..dim {
                    let mut v = ad.mu[d];
                    for j in 0..=d {
                        v += ad.chol[d][j] * am[j];
                    }
                    psi_all[m][d] = v;
                    psi_n2 += v * v;
                }
            } else {
                psi_all[m].copy_from_slice(am);
            }
            for k in 0..r {
                let mut uk = 0.0;
                for d in 0..dim {
                    uk += l_mat[k][d] * psi_all[m][d];
                }
                u_all[m][k] = uk;
            }
            let mut ll_im = 0.0_f64;
            for (li, &row) in rows.iter().enumerate() {
                let eb = &row_eta0[li];
                let um = &u_all[m];
                let mut mx = 0.0_f64;
                for k in 0..r {
                    let ek = eb[k] + um[k];
                    if ek > mx {
                        mx = ek;
                    }
                }
                let mut sum_e = (-mx).exp();
                for k in 0..r {
                    sum_e += (eb[k] + um[k] - mx).exp();
                }
                let lse = mx + sum_e.ln();
                if let Some(yk) = nonbase_of[inp.y_idx[row]] {
                    ll_im += (eb[yk] + um[yk]) - lse;
                } else {
                    ll_im -= lse;
                }
            }
            lterms[m] = if is_adapt {
                ldet + log_w[m] + half_n2[m] - 0.5 * psi_n2 + ll_im
            } else {
                log_w[m] + ll_im
            };
        }
        let ll_i = log_sum_exp(&lterms);
        total_ll += ll_i;

        if need_grad || need_panel_scores {
            g_panel.fill(0.0);
            for row_gl in &mut g_l {
                row_gl.fill(0.0);
            }
            for m in 0..m_tot {
                let pm = (lterms[m] - ll_i).exp();
                if pm < 1e-30 {
                    continue;
                }
                let um = &u_all[m];
                let psim = &psi_all[m];
                for (li, &row) in rows.iter().enumerate() {
                    let x = &inp.x_mat[row];
                    let eb = &row_eta0[li];
                    let mut mx = 0.0_f64;
                    for k in 0..r {
                        let ek = eb[k] + um[k];
                        etas[k] = ek;
                        if ek > mx {
                            mx = ek;
                        }
                    }
                    let mut sum_e = (-mx).exp();
                    for k in 0..r {
                        sum_e += (etas[k] - mx).exp();
                    }
                    let lse = mx + sum_e.ln();
                    let yk_opt = nonbase_of[inp.y_idx[row]];
                    for k in 0..r {
                        probs[k] = (etas[k] - lse).exp();
                        let diff = if yk_opt == Some(k) { 1.0 - probs[k] } else { -probs[k] };
                        let pd = pm * diff;
                        let off = k * p_x;
                        for j in 0..p_x {
                            g_panel[off + j] += pd * x[j];
                        }
                        for d in 0..dim {
                            g_l[k][d] += pd * psim[d];
                        }
                    }
                }
            }
            for s in 0..k_var {
                let mut acc = 0.0;
                for k in 0..r {
                    for d in 0..dim {
                        acc += g_l[k][d] * dl_dv[s][k][d];
                    }
                }
                g_panel[p_beta + s] = acc;
            }
            if need_grad {
                for j in 0..total_p {
                    grad[j] += g_panel[j];
                }
            }
            if need_panel_scores {
                panel_scores[pi].copy_from_slice(&g_panel);
            }
        }
    }
    (total_ll, grad, panel_scores)
}

/// Fit random-effects multinomial logistic regression (`xtmlogit, re`).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub fn fit_xtmlogit_re(inp: &XtmlogitReInput<'_>) -> Result<XtmlogitReResult, String> {
    let r = inp.k_out - 1;
    let p_x = inp.p_x;
    let p_beta = r * p_x;
    let k_var = inp.cov.n_var_params(r);
    let total_p = p_beta + k_var;
    let dim = inp.cov.n_re_dims(r);
    let nonbase_of = make_nonbase_map(inp.k_out, inp.base_idx);

    // 1. Pooled MNL comparison model (warm start + ll_c)
    let (beta_init, ll_c) = fit_pooled_mnl(inp.panels, inp.y_idx, &nonbase_of, inp.x_mat, r, p_x);

    // 2. Build tensor-product Gauss-Hermite rule
    let rule = crate::xt::gh_rule(inp.n_quad);
    let (nodes, log_w, half_n2) = try_build_nd_gh_grid(&rule, dim)?;

    // 3. Initial parameter vector: pooled beta + mild initial variance
    let mut theta = Vec::with_capacity(total_p);
    theta.extend_from_slice(&beta_init);
    match inp.cov {
        XtmlogitCov::Independent => {
            for _ in 0..r {
                theta.push((-0.5_f64).exp().ln()); // var ~ 0.61
            }
        }
        XtmlogitCov::Unstructured => {
            for i in 0..r {
                for j in 0..=i {
                    if i == j {
                        theta.push(-0.2_f64); // sd ~ 0.82
                    } else {
                        theta.push(0.2_f64);
                    }
                }
            }
        }
        XtmlogitCov::Shared | XtmlogitCov::Identity => {
            theta.push(-0.5_f64);
        }
        XtmlogitCov::Exchangeable => {
            theta.push(-0.5_f64);
            if r > 1 {
                theta.push(0.0_f64);
            }
        }
    }

    let mut adapts: Vec<PanelAdapt> = (0..inp.panels.len())
        .map(|_| {
            let mut chol = vec![vec![0.0; dim]; dim];
            for d in 0..dim {
                chol[d][d] = 1.0;
            }
            PanelAdapt {
                mu: vec![0.0; dim],
                chol,
            }
        })
        .collect();

    let is_adapt = matches!(inp.intmethod, IntMethod::Mvaghermite | IntMethod::Aghermite);
    let compute_eta0 = |th: &[f64]| -> Vec<Vec<f64>> {
        let mut eta0 = vec![vec![0.0; r]; inp.n_obs];
        for grp in inp.panels {
            for &row in grp {
                let x = &inp.x_mat[row];
                for k in 0..r {
                    let off = k * p_x;
                    let mut e = 0.0;
                    for j in 0..p_x {
                        e += x[j] * th[off + j];
                    }
                    eta0[row][k] = e;
                }
            }
        }
        eta0
    };

    if is_adapt {
        let eta0 = compute_eta0(&theta);
        let l_mat = build_loading_matrix(inp.cov, r, &theta[p_beta..total_p]);
        adapt_all_panels_nd(
            inp.panels, inp.y_idx, &nonbase_of, &eta0, &l_mat, dim, r,
            &nodes, &log_w, &half_n2, &mut adapts, 20,
            inp.intmethod == IntMethod::Mvaghermite,
        );
    }

    // 4. Optimize using L-BFGS / BFGS with analytical gradient + periodic Naylor-Smith re-adaptation
    let mut inv_h = vec![vec![0.0; total_p]; total_p];
    for i in 0..total_p {
        inv_h[i][i] = 1.0;
    }
    let (mut ll, mut grad, _) =
        eval_xtmlogit_re_lg(inp, &nonbase_of, &nodes, &log_w, &half_n2, &adapts, &theta, true, false);
    let mut fixed = !is_adapt;
    let mut converged = false;
    let mut n_iter = 0usize;

    for it in 0..120 {
        n_iter = it + 1;
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if fixed && gnorm < 1e-6 {
            converged = true;
            break;
        }
        // Compute ascent direction p = H^{-1} * g
        let mut dir = vec![0.0_f64; total_p];
        for i in 0..total_p {
            let mut s = 0.0;
            for j in 0..total_p {
                s += inv_h[i][j] * grad[j];
            }
            dir[i] = s;
        }
        let mut gdot: f64 = dir.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        if !gdot.is_finite() || gdot <= 0.0 {
            for i in 0..total_p {
                for j in 0..total_p {
                    inv_h[i][j] = if i == j { 1.0 } else { 0.0 };
                }
            }
            dir.copy_from_slice(&grad);
            gdot = grad.iter().map(|v| v * v).sum();
        }
        let step_norm = dir.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let init_alpha = if step_norm > 2.0 { 2.0 / step_norm } else { 1.0 };

        let mut alpha = init_alpha;
        let mut next_theta = theta.clone();
        let mut next_ll = ll;
        let mut next_grad = grad.clone();
        let mut accepted = false;
        let mut adapts_cand = adapts.clone();

        for _ in 0..24 {
            for j in 0..total_p {
                next_theta[j] = theta[j] + alpha * dir[j];
            }
            if !fixed {
                let eta0 = compute_eta0(&next_theta);
                let l_mat = build_loading_matrix(inp.cov, r, &next_theta[p_beta..total_p]);
                adapts_cand = adapts.clone();
                adapt_all_panels_nd(
                    inp.panels, inp.y_idx, &nonbase_of, &eta0, &l_mat, dim, r,
                    &nodes, &log_w, &half_n2, &mut adapts_cand, 10,
                    inp.intmethod == IntMethod::Mvaghermite,
                );
            }
            let (cll, cg, _) = eval_xtmlogit_re_lg(
                inp,
                &nonbase_of,
                &nodes,
                &log_w,
                &half_n2,
                if fixed { &adapts } else { &adapts_cand },
                &next_theta,
                true,
                false,
            );
            if cll.is_finite() && cll >= ll - 1e-12 && cg.iter().all(|v| v.is_finite()) {
                next_ll = cll;
                next_grad = cg;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            if !fixed {
                fixed = true;
                continue;
            }
            converged = gnorm < 1e-3;
            break;
        }
        let rel_dl = (next_ll - ll).abs() / (ll.abs() + 1.0);
        let s_vec: Vec<f64> = (0..total_p).map(|j| next_theta[j] - theta[j]).collect();
        let y_vec: Vec<f64> = (0..total_p).map(|j| grad[j] - next_grad[j]).collect(); // -dg for minimization
        let sy: f64 = s_vec.iter().zip(y_vec.iter()).map(|(a, b)| a * b).sum();
        if sy > 1e-14 && sy.is_finite() {
            // BFGS inverse-Hessian update
            let rho_b = 1.0 / sy;
            let mut hy = vec![0.0_f64; total_p];
            for i in 0..total_p {
                for j in 0..total_p {
                    hy[i] += inv_h[i][j] * y_vec[j];
                }
            }
            let yhy: f64 = y_vec.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            let c1 = (sy + yhy) * rho_b * rho_b;
            for i in 0..total_p {
                for j in 0..total_p {
                    inv_h[i][j] += c1 * s_vec[i] * s_vec[j]
                        - rho_b * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                }
            }
        }
        theta = next_theta;
        ll = next_ll;
        grad = next_grad;
        if !fixed {
            adapts = adapts_cand;
            if rel_dl < 1e-6 && it >= 2 {
                // One final high-precision adaptation, then freeze for exact Hessian
                let eta0 = compute_eta0(&theta);
                let l_mat = build_loading_matrix(inp.cov, r, &theta[p_beta..total_p]);
                adapt_all_panels_nd(
                    inp.panels, inp.y_idx, &nonbase_of, &eta0, &l_mat, dim, r,
                    &nodes, &log_w, &half_n2, &mut adapts, 30,
                    inp.intmethod == IntMethod::Mvaghermite,
                );
                fixed = true;
                let (fll, fg, _) = eval_xtmlogit_re_lg(
                    inp, &nonbase_of, &nodes, &log_w, &half_n2, &adapts, &theta, true, false,
                );
                ll = fll;
                grad = fg;
            }
        } else if rel_dl < 1e-11 && gdot.abs() < 1e-8 {
            converged = true;
            break;
        }
    }

    // One-step Newton polish using central-difference Hessian of analytical gradient
    let compute_neg_h = |th: &[f64], ads: &[PanelAdapt]| -> Vec<Vec<f64>> {
        let mut neg_h = vec![vec![0.0_f64; total_p]; total_p];
        let mut t = th.to_vec();
        for j in 0..total_p {
            let hj = 1e-5 * (1.0 + t[j].abs());
            t[j] = th[j] + hj;
            let (_, gp, _) = eval_xtmlogit_re_lg(
                inp, &nonbase_of, &nodes, &log_w, &half_n2, ads, &t, true, false,
            );
            t[j] = th[j] - hj;
            let (_, gm, _) = eval_xtmlogit_re_lg(
                inp, &nonbase_of, &nodes, &log_w, &half_n2, ads, &t, true, false,
            );
            t[j] = th[j];
            for i in 0..total_p {
                neg_h[i][j] = -(gp[i] - gm[i]) / (2.0 * hj);
            }
        }
        for i in 0..total_p {
            for j in (i + 1)..total_p {
                let avg = 0.5 * (neg_h[i][j] + neg_h[j][i]);
                neg_h[i][j] = avg;
                neg_h[j][i] = avg;
            }
        }
        neg_h
    };

    for _ in 0..5 {
        let neg_h = compute_neg_h(&theta, &adapts);
        let (_, g_cur, _) = eval_xtmlogit_re_lg(
            inp, &nonbase_of, &nodes, &log_w, &half_n2, &adapts, &theta, true, false,
        );
        if g_cur.iter().map(|v| v * v).sum::<f64>().sqrt() < 1e-9 {
            converged = true;
            break;
        }
        let Ok(step) = solve_linear_system(&neg_h, &g_cur) else {
            break;
        };
        if !step.iter().all(|v| v.is_finite()) {
            break;
        }
        let cand: Vec<f64> = theta.iter().zip(step.iter()).map(|(a, b)| a + b).collect();
        let (cll, cg, _) = eval_xtmlogit_re_lg(
            inp, &nonbase_of, &nodes, &log_w, &half_n2, &adapts, &cand, true, false,
        );
        if cll.is_finite() && cll >= ll - 1e-12 {
            theta = cand;
            ll = cll;
            grad = cg;
            converged = true;
            if step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max) < 1e-9 {
                break;
            }
        } else {
            break;
        }
    }

    // 5. Final exact negative Hessian, OIM / cluster-robust VCE, and scores
    let neg_h = compute_neg_h(&theta, &adapts);
    let oim_v = safe_invert_sym(&neg_h)?;
    let (final_ll, _, panel_scores) = eval_xtmlogit_re_lg(
        inp, &nonbase_of, &nodes, &log_w, &half_n2, &adapts, &theta, false, inp.robust_clusters.is_some(),
    );
    ll = final_ll;
    let raw_vcov = if let Some(cl_ids) = inp.robust_clusters {
        let mut cl_scores = vec![vec![0.0_f64; total_p]; inp.n_clust];
        for (pi, ps) in panel_scores.iter().enumerate() {
            let cid = cl_ids[pi];
            for j in 0..total_p {
                cl_scores[cid][j] += ps[j];
            }
        }
        let mut meat = vec![vec![0.0_f64; total_p]; total_p];
        for cs in &cl_scores {
            for i in 0..total_p {
                for j in 0..total_p {
                    meat[i][j] += cs[i] * cs[j];
                }
            }
        }
        let scale = if inp.n_clust > 1 {
            inp.n_clust as f64 / (inp.n_clust as f64 - 1.0)
        } else {
            1.0
        };
        sandwich_matrix(&oim_v, &meat, scale)
    } else {
        oim_v
    };

    // 6. Delta-method transformation from unconstrained var_theta -> natural var(u_k)/cov(u_j,u_k)
    let var_theta = theta[p_beta..total_p].to_vec();
    let (var_nat_names, var_nat_vals, var_nat_is_var) = natural_var_params(inp.cov, r, &var_theta);
    let n_nat = var_nat_vals.len();
    let full_dim = p_beta + n_nat;
    let mut jac = vec![vec![0.0_f64; total_p]; full_dim];
    for i in 0..p_beta {
        jac[i][i] = 1.0;
    }
    for s in 0..k_var {
        let h = 1e-6 * (1.0 + var_theta[s].abs());
        let mut tp = var_theta.clone();
        let mut tm = var_theta.clone();
        tp[s] += h;
        tm[s] -= h;
        let (_, vp, _) = natural_var_params(inp.cov, r, &tp);
        let (_, vm, _) = natural_var_params(inp.cov, r, &tm);
        for a in 0..n_nat {
            jac[p_beta + a][p_beta + s] = (vp[a] - vm[a]) / (2.0 * h);
        }
    }
    let mut vcov_full = vec![vec![0.0_f64; full_dim]; full_dim];
    let mut tmp = vec![vec![0.0_f64; total_p]; full_dim];
    for a in 0..full_dim {
        for j in 0..total_p {
            let mut s = 0.0;
            for i in 0..total_p {
                s += jac[a][i] * raw_vcov[i][j];
            }
            tmp[a][j] = s;
        }
    }
    for a in 0..full_dim {
        for b in 0..full_dim {
            let mut s = 0.0;
            for j in 0..total_p {
                s += tmp[a][j] * jac[b][j];
            }
            vcov_full[a][b] = s;
        }
    }
    let mut theta_full = theta[..p_beta].to_vec();
    theta_full.extend_from_slice(&var_nat_vals);
    let ses_full: Vec<f64> = (0..full_dim).map(|i| vcov_full[i][i].max(0.0).sqrt()).collect();

    // 7. Compute EB posterior means E[u_i | y_i] and final obs scores via quadrature
    //    (works identically for mvaghermite, aghermite, and ghermite).
    let l_mat = build_loading_matrix(inp.cov, r, &var_theta);
    let sigma_u = sigma_from_loading(&l_mat);
    let mut eb_u = vec![vec![0.0_f64; r]; inp.panels.len()];
    let m_tot = nodes.len();
    let mut obs_scores = vec![vec![0.0_f64; r]; inp.n_obs];
    let mut psi_all = vec![vec![0.0_f64; dim]; m_tot];
    let mut u_all = vec![vec![0.0_f64; r]; m_tot];
    let mut lterms = vec![0.0_f64; m_tot];
    let mut etas = vec![0.0_f64; r];
    for (pi, rows) in inp.panels.iter().enumerate() {
        let t_len = rows.len();
        let mut row_eta0 = vec![vec![0.0_f64; r]; t_len];
        for (li, &row) in rows.iter().enumerate() {
            let x = &inp.x_mat[row];
            for k in 0..r {
                let off = k * p_x;
                let mut e = 0.0;
                for j in 0..p_x {
                    e += x[j] * theta[off + j];
                }
                row_eta0[li][k] = e;
            }
        }
        let ad = &adapts[pi];
        let ldet = if is_adapt { log_det_lower(&ad.chol) } else { 0.0 };
        for m in 0..m_tot {
            let am = &nodes[m];
            let mut psi_n2 = 0.0;
            if is_adapt {
                for d in 0..dim {
                    let mut v = ad.mu[d];
                    for j in 0..=d {
                        v += ad.chol[d][j] * am[j];
                    }
                    psi_all[m][d] = v;
                    psi_n2 += v * v;
                }
            } else {
                psi_all[m].copy_from_slice(am);
            }
            for k in 0..r {
                let mut uk = 0.0;
                for d in 0..dim {
                    uk += l_mat[k][d] * psi_all[m][d];
                }
                u_all[m][k] = uk;
            }
            let mut ll_im = 0.0_f64;
            for (li, &row) in rows.iter().enumerate() {
                let eb = &row_eta0[li];
                let um = &u_all[m];
                let mut mx = 0.0_f64;
                for k in 0..r {
                    let ek = eb[k] + um[k];
                    if ek > mx {
                        mx = ek;
                    }
                }
                let mut sum_e = (-mx).exp();
                for k in 0..r {
                    sum_e += (eb[k] + um[k] - mx).exp();
                }
                let lse = mx + sum_e.ln();
                if let Some(yk) = nonbase_of[inp.y_idx[row]] {
                    ll_im += (eb[yk] + um[yk]) - lse;
                } else {
                    ll_im -= lse;
                }
            }
            lterms[m] = if is_adapt {
                ldet + log_w[m] + half_n2[m] - 0.5 * psi_n2 + ll_im
            } else {
                log_w[m] + ll_im
            };
        }
        let ll_i = log_sum_exp(&lterms);
        let mut exp_p = vec![vec![0.0_f64; r]; t_len];
        for m in 0..m_tot {
            let pm = (lterms[m] - ll_i).exp();
            if pm < 1e-30 {
                continue;
            }
            let um = &u_all[m];
            for k in 0..r {
                eb_u[pi][k] += pm * um[k];
            }
            for li in 0..t_len {
                let eb = &row_eta0[li];
                let mut mx = 0.0_f64;
                for k in 0..r {
                    let ek = eb[k] + um[k];
                    etas[k] = ek;
                    if ek > mx {
                        mx = ek;
                    }
                }
                let mut sum_e = (-mx).exp();
                for k in 0..r {
                    sum_e += (etas[k] - mx).exp();
                }
                let lse = mx + sum_e.ln();
                for k in 0..r {
                    exp_p[li][k] += pm * (etas[k] - lse).exp();
                }
            }
        }
        for (li, &row) in rows.iter().enumerate() {
            let yk_opt = nonbase_of[inp.y_idx[row]];
            for k in 0..r {
                let ind = if yk_opt == Some(k) { 1.0 } else { 0.0 };
                obs_scores[row][k] = ind - exp_p[li][k];
            }
        }
    }

    // 8. Model Wald chi2 (excluding intercepts) and LR test vs pooled MNL
    let p_slope = if inp.has_cons { p_x.saturating_sub(1) } else { p_x };
    let mut slope_idxs = Vec::with_capacity(r * p_slope);
    for k in 0..r {
        let off = k * p_x;
        for j in 0..p_slope {
            slope_idxs.push(off + j);
        }
    }
    let (chi2, df_m) = wald_chi2_subset(&theta_full, &vcov_full, &slope_idxs);
    let p_val = chi2_sf(chi2, df_m as f64);
    let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
    let df_c = n_nat;
    let p_c = if chi2_c <= 0.0 {
        1.0
    } else if df_c == 1 {
        0.5 * chi2_sf(chi2_c, 1.0)
    } else {
        chi2_sf(chi2_c, df_c as f64)
    };

    let beta: Vec<Vec<f64>> = (0..r).map(|k| theta[k * p_x..(k + 1) * p_x].to_vec()).collect();
    let _ = grad;
    Ok(XtmlogitReResult {
        beta,
        var_theta,
        var_nat_names,
        var_nat_vals,
        var_nat_is_var,
        theta_full,
        vcov_full,
        ses_full,
        raw_theta: theta,
        raw_vcov,
        sigma_u,
        chol_l: l_mat,
        eb_u,
        obs_scores,
        ll,
        ll_c,
        chi2,
        df_m,
        p_val,
        chi2_c,
        df_c,
        p_c,
        converged,
        n_iter,
    })
}

// ---------------------------------------------------------------------------
// 2. Conditional fixed-effects multinomial logit (`xtmlogit, fe`)
// ---------------------------------------------------------------------------

/// Advance slice to next distinct lexicographic permutation; returns false if wrapped.
fn next_permutation(a: &mut [usize]) -> bool {
    if a.len() < 2 {
        return false;
    }
    let mut i = a.len() - 1;
    while i > 0 && a[i - 1] >= a[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = a.len() - 1;
    while a[j] <= a[i - 1] {
        j -= 1;
    }
    a.swap(i - 1, j);
    a[i..].reverse();
    true
}

/// Exact multinomial count `T! / prod_k c_k!`.
fn multinomial_count(ys: &[usize], k_out: usize) -> u64 {
    let mut counts = vec![0usize; k_out];
    for &y in ys {
        counts[y] += 1;
    }
    fn gcd(a: u128, b: u128) -> u128 {
        if b == 0 {
            a
        } else {
            gcd(b, a % b)
        }
    }
    let mut num = 1u128;
    let mut t_cur = 0usize;
    for &c in &counts {
        for j in 1..=c {
            t_cur += 1;
            let mut a = t_cur as u128;
            let mut d = j as u128;
            let g = gcd(a, d);
            a /= g;
            d /= g;
            num /= gcd(num, d);
            num = match num.checked_mul(a) {
                Some(v) if v <= u64::MAX as u128 => v,
                _ => return u64::MAX,
            };
        }
    }
    num as u64
}

/// Fit conditional fixed-effects multinomial logit (`xtmlogit, fe`).
#[allow(clippy::needless_range_loop)]
pub fn fit_xtmlogit_fe(inp: &XtmlogitFeInput<'_>) -> Result<XtmlogitFeResult, String> {
    let r = inp.k_out - 1;
    let p_x = inp.p_x;
    let dim = r * p_x;
    let nonbase_of = make_nonbase_map(inp.k_out, inp.base_idx);
    let n_panels = inp.panels.len();
    if n_panels == 0 || dim == 0 {
        return Err("xtmlogit, fe: no observations or regressors".to_string());
    }

    // Build per-panel permutation sets (observed permutation is always index 0).
    let mut rng = Mt64::new(inp.rseed.unwrap_or(123_456_789));
    let mut n_perm_total = 0u64;
    let mut n_perm_sampled = 0u64;
    let mut panel_perms: Vec<Vec<Vec<Option<usize>>>> = Vec::with_capacity(n_panels);
    let mut ll_0 = 0.0_f64;

    const MAX_ENUM_PERMS: u64 = 2_000_000;
    for rows in inp.panels {
        let obs_y: Vec<usize> = rows.iter().map(|&row| inp.y_idx[row]).collect();
        let k_i = multinomial_count(&obs_y, inp.k_out);
        n_perm_total = n_perm_total.saturating_add(k_i);
        let obs_perm: Vec<Option<usize>> = obs_y.iter().map(|&y| nonbase_of[y]).collect();

        let perms_i = if let Some(pct) = inp.rsample_pct {
            let l_i = ((pct / 100.0) * ((k_i.saturating_sub(1)) as f64)).ceil() as usize;
            let l_i = l_i.min(k_i.saturating_sub(1) as usize);
            if k_i <= 10_000 {
                let mut sorted = obs_y.clone();
                sorted.sort_unstable();
                let mut others: Vec<Vec<Option<usize>>> = Vec::new();
                loop {
                    if sorted != obs_y {
                        others.push(sorted.iter().map(|&y| nonbase_of[y]).collect());
                    }
                    if !next_permutation(&mut sorted) {
                        break;
                    }
                }
                let n_oth = others.len();
                let mut chosen = Vec::with_capacity(l_i + 1);
                chosen.push(obs_perm);
                // Partial Fisher-Yates without replacement using Mt64
                let take = l_i.min(n_oth);
                for a in 0..take {
                    let pick = rng
                        .uniform_int(a as i64, (n_oth - 1) as i64)
                        .unwrap_or(a as f64) as usize;
                    others.swap(a, pick);
                    chosen.push(others[a].clone());
                }
                n_perm_sampled += chosen.len() as u64;
                ll_0 -= (chosen.len() as f64).ln();
                chosen
            } else {
                let take = l_i.min(MAX_ENUM_PERMS as usize);
                let mut seen: std::collections::HashSet<Vec<usize>> =
                    std::collections::HashSet::with_capacity(take + 1);
                seen.insert(obs_y.clone());
                let mut chosen = Vec::with_capacity(take + 1);
                chosen.push(obs_perm);
                let mut cand = obs_y.clone();
                let max_attempts = take.saturating_mul(20).max(10_000);
                let mut attempts = 0usize;
                while chosen.len() <= take && attempts < max_attempts {
                    attempts += 1;
                    for i in (1..cand.len()).rev() {
                        let j = rng
                            .uniform_int(0, i as i64)
                            .unwrap_or(0.0) as usize;
                        cand.swap(i, j);
                    }
                    if seen.insert(cand.clone()) {
                        chosen.push(cand.iter().map(|&y| nonbase_of[y]).collect());
                    }
                }
                n_perm_sampled += chosen.len() as u64;
                ll_0 -= (chosen.len() as f64).ln();
                chosen
            }
        } else {
            if k_i > MAX_ENUM_PERMS {
                return Err(crate::errors::rc_err(
                    498,
                    "too many permutations for exact xtmlogit, fe; specify rsample()",
                ));
            }
            let mut sorted = obs_y.clone();
            sorted.sort_unstable();
            let mut all = Vec::with_capacity(k_i as usize);
            all.push(obs_perm);
            loop {
                if sorted != obs_y {
                    all.push(sorted.iter().map(|&y| nonbase_of[y]).collect());
                }
                if !next_permutation(&mut sorted) {
                    break;
                }
            }
            n_perm_sampled += all.len() as u64;
            ll_0 -= (all.len() as f64).ln();
            all
        };
        panel_perms.push(perms_i);
    }

    // Evaluate exact conditional log-likelihood, gradient, negative Hessian, and panel scores.
    #[allow(clippy::type_complexity)]
    let eval_fgh = |th: &[f64], need_gh: bool| -> (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let mut total_ll = 0.0_f64;
        let mut grad = if need_gh { vec![0.0_f64; dim] } else { Vec::new() };
        let mut neg_h = if need_gh { vec![vec![0.0_f64; dim]; dim] } else { Vec::new() };
        let mut panel_scores = if need_gh {
            vec![vec![0.0_f64; dim]; n_panels]
        } else {
            Vec::new()
        };

        let mut e_s = vec![0.0_f64; dim];
        let mut e_ss = vec![vec![0.0_f64; dim]; dim];
        let mut perm_s = Vec::new();
        let mut perm_d = Vec::new();

        for (pi, rows) in inp.panels.iter().enumerate() {
            let perms = &panel_perms[pi];
            let m_len = perms.len();
            let t_len = rows.len();
            let mut eta = vec![vec![0.0_f64; r]; t_len];
            for (li, &row) in rows.iter().enumerate() {
                let x = &inp.x_mat[row];
                for k in 0..r {
                    let off = k * p_x;
                    let mut e = 0.0;
                    for j in 0..p_x {
                        e += x[j] * th[off + j];
                    }
                    eta[li][k] = e;
                }
            }
            perm_s.clear();
            perm_s.reserve(m_len);
            for pm in perms {
                let mut sc = 0.0;
                for (li, &yk_opt) in pm.iter().enumerate() {
                    if let Some(yk) = yk_opt {
                        sc += eta[li][yk];
                    }
                }
                perm_s.push(sc);
            }
            let lse = log_sum_exp(&perm_s);
            let ll_i = perm_s[0] - lse;
            total_ll += ll_i;

            if need_gh {
                e_s.fill(0.0);
                for row_ess in &mut e_ss {
                    row_ess.fill(0.0);
                }
                perm_d.resize(dim, 0.0);
                let mut obs_s = vec![0.0_f64; dim];
                for (mi, pm) in perms.iter().enumerate() {
                    let w = (perm_s[mi] - lse).exp();
                    perm_d.fill(0.0);
                    for (li, &yk_opt) in pm.iter().enumerate() {
                        if let Some(yk) = yk_opt {
                            let x = &inp.x_mat[rows[li]];
                            let off = yk * p_x;
                            for j in 0..p_x {
                                perm_d[off + j] += x[j];
                            }
                        }
                    }
                    if mi == 0 {
                        obs_s.copy_from_slice(&perm_d);
                    }
                    if w < 1e-30 {
                        continue;
                    }
                    for a in 0..dim {
                        let da = perm_d[a];
                        e_s[a] += w * da;
                        if da != 0.0 {
                            let wda = w * da;
                            for b in a..dim {
                                e_ss[a][b] += wda * perm_d[b];
                            }
                        }
                    }
                }
                for a in 0..dim {
                    let ga = obs_s[a] - e_s[a];
                    panel_scores[pi][a] = ga;
                    grad[a] += ga;
                    for b in a..dim {
                        neg_h[a][b] += e_ss[a][b] - e_s[a] * e_s[b];
                    }
                }
            }
        }
        if need_gh {
            for i in 0..dim {
                for j in (i + 1)..dim {
                    neg_h[j][i] = neg_h[i][j];
                }
            }
        }
        (total_ll, grad, neg_h, panel_scores)
    };

    let mut theta = vec![0.0_f64; dim];
    let mut converged = false;
    let mut n_iter = 0usize;
    for it in 0..50 {
        n_iter = it + 1;
        let (ll, grad, neg_h, _) = eval_fgh(&theta, true);
        let gnorm = grad.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < 1e-9 {
            converged = true;
            break;
        }
        let step = match solve_linear_system(&neg_h, &grad) {
            Ok(s) if s.iter().all(|v| v.is_finite()) => s,
            _ => {
                let mut a = neg_h;
                let max_d = (0..dim).map(|i| a[i][i].abs()).fold(1.0_f64, f64::max);
                for (i, row) in a.iter_mut().enumerate().take(dim) {
                    row[i] += 1e-6 * max_d;
                }
                solve_linear_system(&a, &grad).unwrap_or_else(|_| grad.clone())
            }
        };
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        while alpha > 1e-8 {
            let cand: Vec<f64> = theta.iter().zip(step.iter()).map(|(t, s)| t + alpha * s).collect();
            let (cll, _, _, _) = eval_fgh(&cand, false);
            if cll.is_finite() && cll >= ll - 1e-12 {
                theta = cand;
                accepted = true;
                if (cll - ll).abs() < 1e-12 && step.iter().all(|s| (alpha * s).abs() < 1e-9) {
                    converged = true;
                    break;
                }
                break;
            }
            alpha *= 0.5;
        }
        if converged || !accepted {
            if !accepted {
                converged = gnorm < 1e-4;
            }
            break;
        }
    }

    let (ll, _, neg_h, panel_scores) = eval_fgh(&theta, true);
    let oim_v = safe_invert_sym(&neg_h)?;
    let is_robust = inp.rsample_pct.is_some() || inp.force_robust;
    let vcov = if is_robust {
        let mut meat = vec![vec![0.0_f64; dim]; dim];
        for ps in &panel_scores {
            for i in 0..dim {
                for j in 0..dim {
                    meat[i][j] += ps[i] * ps[j];
                }
            }
        }
        let scale = if n_panels > 1 {
            n_panels as f64 / (n_panels as f64 - 1.0)
        } else {
            1.0
        };
        sandwich_matrix(&oim_v, &meat, scale)
    } else {
        oim_v
    };
    let ses: Vec<f64> = (0..dim).map(|i| vcov[i][i].max(0.0).sqrt()).collect();
    let (chi2, df_m) = if is_robust {
        let all_idx: Vec<usize> = (0..dim).collect();
        wald_chi2_subset(&theta, &vcov, &all_idx)
    } else {
        ((2.0 * (ll - ll_0)).max(0.0), dim)
    };
    let p_val = chi2_sf(chi2, df_m as f64);

    // Exact conditional equation-level scores: 1(y_{it} = k) - sum_{m: pi_m(t)=k} w_{im}
    let n_obs = inp.x_mat.len();
    let mut obs_scores = vec![vec![0.0_f64; r]; n_obs];
    for (pi, rows) in inp.panels.iter().enumerate() {
        let perms = &panel_perms[pi];
        let t_len = rows.len();
        let mut eta = vec![vec![0.0_f64; r]; t_len];
        for (li, &row) in rows.iter().enumerate() {
            let x = &inp.x_mat[row];
            for k in 0..r {
                let off = k * p_x;
                let mut e = 0.0;
                for j in 0..p_x {
                    e += x[j] * theta[off + j];
                }
                eta[li][k] = e;
            }
        }
        let mut perm_s = Vec::with_capacity(perms.len());
        for pm in perms {
            let mut sc = 0.0;
            for (li, &yk_opt) in pm.iter().enumerate() {
                if let Some(yk) = yk_opt {
                    sc += eta[li][yk];
                }
            }
            perm_s.push(sc);
        }
        let lse = log_sum_exp(&perm_s);
        let mut cond_p = vec![vec![0.0_f64; r]; t_len];
        for (mi, pm) in perms.iter().enumerate() {
            let w = (perm_s[mi] - lse).exp();
            if w < 1e-30 {
                continue;
            }
            for (li, &yk_opt) in pm.iter().enumerate() {
                if let Some(yk) = yk_opt {
                    cond_p[li][yk] += w;
                }
            }
        }
        for (li, &row) in rows.iter().enumerate() {
            let yk_opt = nonbase_of[inp.y_idx[row]];
            for k in 0..r {
                let ind = if yk_opt == Some(k) { 1.0 } else { 0.0 };
                obs_scores[row][k] = ind - cond_p[li][k];
            }
        }
    }

    let beta: Vec<Vec<f64>> = (0..r).map(|k| theta[k * p_x..(k + 1) * p_x].to_vec()).collect();
    Ok(XtmlogitFeResult {
        beta,
        theta,
        vcov,
        ses,
        obs_scores,
        ll,
        ll_0,
        chi2,
        df_m,
        p_val,
        n_perm_total,
        n_perm_sampled,
        is_robust,
        converged,
        n_iter,
    })
}
