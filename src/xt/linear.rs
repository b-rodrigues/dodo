#![allow(clippy::needless_range_loop)]
//! Pure numerical engines for linear `[XT]` panel estimators:
//! - `xtreg` (`be`, `fe` incl. `vce(dkraay)` & `absorb()`, `re`, `mle`, `cre`)
//! - `xttest0` (Breusch–Pagan / Baltagi–Li LM test for random effects)
//! - `xtregar` (`fe` and `re` Baltagi–Wu AR(1) with `lbi`)
//! - `xtgls` (`iid`/`het`/`corr` × `ind`/`ar1`/`psar1`/`unstructured`, `igls`, `nmk`)
//! - `xtpcse` (Beck–Katz panel-corrected standard errors)
//! - `xtrc` (Swamy random-coefficients model)

use std::collections::{BTreeMap, HashMap};

use crate::regression::{
    chi2_sf, f_sf, invert_matrix, jacobi_eigen_symmetric, sandwich_matrix, solve_linear_system,
    wald_stat,
};
use crate::xt::{maximize_bfgs, oim_vcov, stata_quantile, PanelKey};

// ---------------------------------------------------------------------------
// Shared linear-algebra and panel helpers
// ---------------------------------------------------------------------------

pub fn corr_sq(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    if n < 2 {
        return 0.0;
    }
    let nf = n as f64;
    let ma = a[..n].iter().sum::<f64>() / nf;
    let mb = b[..n].iter().sum::<f64>() / nf;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let da = a[i] - ma;
        let db = b[i] - mb;
        sxy += da * db;
        sxx += da * da;
        syy += db * db;
    }
    if sxx > 1e-30 && syy > 1e-30 {
        ((sxy * sxy) / (sxx * syy)).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

pub fn corr_signed(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    if n < 2 {
        return 0.0;
    }
    let nf = n as f64;
    let ma = a[..n].iter().sum::<f64>() / nf;
    let mb = b[..n].iter().sum::<f64>() / nf;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let da = a[i] - ma;
        let db = b[i] - mb;
        sxy += da * db;
        sxx += da * da;
        syy += db * db;
    }
    if sxx > 1e-30 && syy > 1e-30 {
        (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0)
    } else {
        0.0
    }
}

pub fn sample_sd(vals: &[f64]) -> f64 {
    if vals.len() < 2 {
        return 0.0;
    }
    let m = vals.iter().sum::<f64>() / (vals.len() as f64);
    let ss: f64 = vals.iter().map(|v| (v - m) * (v - m)).sum();
    (ss / ((vals.len() - 1) as f64)).sqrt()
}

pub fn xtx_matrix(x: &[Vec<f64>], weights: Option<&[f64]>) -> Vec<Vec<f64>> {
    let p = x.first().map_or(0, Vec::len);
    let mut m = vec![vec![0.0; p]; p];
    for (i, row) in x.iter().enumerate() {
        let w = weights.map_or(1.0, |ws| ws[i]);
        for a in 0..p {
            let xa = w * row[a];
            if xa == 0.0 {
                continue;
            }
            for b in a..p {
                m[a][b] += xa * row[b];
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            m[a][b] = m[b][a];
        }
    }
    m
}

pub fn xty_vector(x: &[Vec<f64>], y: &[f64], weights: Option<&[f64]>) -> Vec<f64> {
    let p = x.first().map_or(0, Vec::len);
    let mut out = vec![0.0; p];
    for (i, row) in x.iter().enumerate() {
        let wy = weights.map_or(1.0, |ws| ws[i]) * y[i];
        for a in 0..p {
            out[a] += row[a] * wy;
        }
    }
    out
}

pub fn mat_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter()
        .map(|row| row.iter().zip(x).map(|(aij, xj)| aij * xj).sum())
        .collect()
}

pub fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let k = a.first().map_or(0, Vec::len);
    let n = b.first().map_or(0, Vec::len);
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for r in 0..k {
            let air = a[i][r];
            if air == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += air * b[r][j];
            }
        }
    }
    out
}

pub fn scale_mat(a: &[Vec<f64>], s: f64) -> Vec<Vec<f64>> {
    a.iter()
        .map(|row| row.iter().map(|&v| v * s).collect())
        .collect()
}

pub fn diag_sqrt(a: &[Vec<f64>]) -> Vec<f64> {
    (0..a.len())
        .map(|i| if a[i][i] > 0.0 { a[i][i].sqrt() } else { 0.0 })
        .collect()
}

pub fn symmetrize(a: &mut [Vec<f64>]) {
    let n = a.len();
    for i in 0..n {
        for j in (i + 1)..n {
            let v = 0.5 * (a[i][j] + a[j][i]);
            a[i][j] = v;
            a[j][i] = v;
        }
    }
}

/// Moore–Penrose pseudoinverse of a symmetric matrix via Jacobi eigendecomposition.
pub fn pinv_symmetric(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    let mut sym = a.to_vec();
    symmetrize(&mut sym);
    let (eigvals, eigvecs) = jacobi_eigen_symmetric(&sym);
    let max_abs = eigvals.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
    let tol = (n as f64) * 1e-11 * max_abs;
    let mut out = vec![vec![0.0; n]; n];
    for m in 0..n {
        let lam = eigvals[m];
        if lam.abs() <= tol {
            continue;
        }
        let inv_lam = 1.0 / lam;
        for i in 0..n {
            let vi = eigvecs[i][m] * inv_lam;
            for j in i..n {
                out[i][j] += vi * eigvecs[j][m];
            }
        }
    }
    for i in 0..n {
        for j in 0..i {
            out[i][j] = out[j][i];
        }
    }
    out
}

/// Invert a symmetric matrix, falling back to Moore–Penrose pseudoinverse if singular.
pub fn invert_or_pinv(a: &[Vec<f64>]) -> (Vec<Vec<f64>>, bool) {
    match invert_matrix(a) {
        Ok(inv) => (inv, false),
        Err(_) => (pinv_symmetric(a), true),
    }
}

/// Left-to-right collinearity-aware OLS via pivoted Gram–Schmidt on X columns.
/// Returns `(beta_full, xtx_inv_full, omitted, rank)` where omitted columns have 0 in
/// `beta_full` and 0 rows/cols in `xtx_inv_full`.
pub fn ols_with_omitted(
    x: &[Vec<f64>],
    y: &[f64],
    weights: Option<&[f64]>,
) -> (Vec<f64>, Vec<Vec<f64>>, Vec<bool>, usize) {
    let n = x.len();
    let p = x.first().map_or(0, Vec::len);
    if n == 0 || p == 0 {
        return (vec![0.0; p], vec![vec![0.0; p]; p], vec![true; p], 0);
    }

    // Column-wise norms (for relative collinearity tolerance matching Stata)
    let mut col_ss = vec![0.0; p];
    for (i, row) in x.iter().enumerate() {
        let w = weights.map_or(1.0, |ws| ws[i]);
        for j in 0..p {
            col_ss[j] += w * row[j] * row[j];
        }
    }

    // Check collinearity from left to right (dropping constant last if needed? Stata keeps _cons at end)
    // Using modified Gram–Schmidt on sqrt(w) * X columns in order 0..p.
    let mut omitted = vec![false; p];
    let mut kept_cols: Vec<usize> = Vec::with_capacity(p);
    let mut q_cols: Vec<Vec<f64>> = Vec::with_capacity(p);
    for j in 0..p {
        if col_ss[j] <= 1e-24 {
            omitted[j] = true;
            continue;
        }
        let mut v: Vec<f64> = (0..n)
            .map(|i| {
                let sw = weights.map_or(1.0, |ws| ws[i].max(0.0).sqrt());
                sw * x[i][j]
            })
            .collect();
        // Two passes of MGS for numerical stability
        for _ in 0..2 {
            for q in &q_cols {
                let dot: f64 = v.iter().zip(q).map(|(a, b)| a * b).sum();
                for (vi, &qi) in v.iter_mut().zip(q) {
                    *vi -= dot * qi;
                }
            }
        }
        let norm_sq: f64 = v.iter().map(|&a| a * a).sum();
        if norm_sq <= 1e-12 * col_ss[j] {
            omitted[j] = true;
        } else {
            let inv_n = 1.0 / norm_sq.sqrt();
            for vi in &mut v {
                *vi *= inv_n;
            }
            q_cols.push(v);
            kept_cols.push(j);
        }
    }

    let r = kept_cols.len();
    let mut beta_full = vec![0.0; p];
    let mut inv_full = vec![vec![0.0; p]; p];
    if r == 0 {
        return (beta_full, inv_full, omitted, 0);
    }

    // Build reduced X'WX and X'Wy
    let mut xtx = vec![vec![0.0; r]; r];
    let mut xty = vec![0.0; r];
    for (i, row) in x.iter().enumerate() {
        let w = weights.map_or(1.0, |ws| ws[i]);
        let wy = w * y[i];
        for (a, &ja) in kept_cols.iter().enumerate() {
            let xja = row[ja];
            let wxja = w * xja;
            xty[a] += xja * wy;
            for (b, &jb) in kept_cols.iter().enumerate().skip(a) {
                xtx[a][b] += wxja * row[jb];
            }
        }
    }
    for a in 0..r {
        for b in 0..a {
            xtx[a][b] = xtx[b][a];
        }
    }
    // Scale-invariant symmetric inversion via column diagonal scaling
    let scale_d: Vec<f64> = (0..r)
        .map(|a| if xtx[a][a] > 0.0 { 1.0 / xtx[a][a].sqrt() } else { 1.0 })
        .collect();
    let mut corr = vec![vec![0.0; r]; r];
    let mut rhs_s = vec![0.0; r];
    for a in 0..r {
        rhs_s[a] = xty[a] * scale_d[a];
        for b in 0..r {
            corr[a][b] = xtx[a][b] * scale_d[a] * scale_d[b];
        }
    }
    let (corr_inv, _) = invert_or_pinv(&corr);
    let beta_s = mat_vec(&corr_inv, &rhs_s);
    for (a, &ja) in kept_cols.iter().enumerate() {
        beta_full[ja] = beta_s[a] * scale_d[a];
        for (b, &jb) in kept_cols.iter().enumerate() {
            inv_full[ja][jb] = corr_inv[a][b] * scale_d[a] * scale_d[b];
        }
    }
    (beta_full, inv_full, omitted, r)
}

/// Compute cluster-robust meat matrix `sum_g (s_g s_g')` where `s_g = sum_{i in g} x_i * e_i`.
pub fn cluster_meat(
    x: &[Vec<f64>],
    resids: &[f64],
    cluster_keys: &[PanelKey],
    omitted: &[bool],
) -> (Vec<Vec<f64>>, usize) {
    let p = x.first().map_or(0, Vec::len);
    let mut map: HashMap<&PanelKey, Vec<f64>> = HashMap::new();
    for (i, ck) in cluster_keys.iter().enumerate() {
        let entry = map.entry(ck).or_insert_with(|| vec![0.0; p]);
        let ei = resids[i];
        let row = &x[i];
        for j in 0..p {
            if !omitted[j] {
                entry[j] += row[j] * ei;
            }
        }
    }
    let g = map.len();
    let mut meat = vec![vec![0.0; p]; p];
    for s in map.values() {
        for a in 0..p {
            if omitted[a] || s[a] == 0.0 {
                continue;
            }
            for b in a..p {
                if !omitted[b] {
                    meat[a][b] += s[a] * s[b];
                }
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            meat[a][b] = meat[b][a];
        }
    }
    (meat, g)
}

/// Compute Wald chi2 test of `coefs[idx] == 0` for all non-omitted slope indices `idx`.
pub fn wald_zero_subset(coefs: &[f64], vcov: &[Vec<f64>], idxs: &[usize]) -> (f64, usize, f64) {
    let p = coefs.len();
    let mut r_mat = Vec::new();
    for &j in idxs {
        if j < p && vcov[j][j] > 1e-30 {
            let mut row = vec![0.0; p];
            row[j] = 1.0;
            r_mat.push(row);
        }
    }
    let df = r_mat.len();
    if df == 0 {
        return (0.0, 0, f64::NAN);
    }
    let q = vec![0.0; df];
    let stat = match wald_stat(coefs, vcov, &r_mat, &q) {
        Ok(v) if v.is_finite() && v > 0.0 => v.max(0.0),
        _ => {
            // Singular R V R': use pseudoinverse of the restricted covariance block.
            let valid: Vec<usize> = idxs
                .iter()
                .copied()
                .filter(|&j| j < p && vcov[j][j] > 1e-30)
                .collect();
            let m = valid.len();
            if m == 0 {
                return (0.0, 0, f64::NAN);
            }
            let bsub: Vec<f64> = valid.iter().map(|&j| coefs[j]).collect();
            let vsub: Vec<Vec<f64>> = valid
                .iter()
                .map(|&i| valid.iter().map(|&j| vcov[i][j]).collect())
                .collect();
            let (vinv, _) = invert_or_pinv(&vsub);
            let mut w = 0.0;
            for a in 0..m {
                for b in 0..m {
                    w += bsub[a] * vinv[a][b] * bsub[b];
                }
            }
            w.max(0.0)
        }
    };
    let pval = chi2_sf(stat, df as f64);
    (stat, df, pval)
}

/// Group row indices `0..n` by `PanelKey` preserving sorted key order.
pub fn group_indices(keys: &[PanelKey]) -> Vec<(PanelKey, Vec<usize>)> {
    let mut map: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
    for (i, k) in keys.iter().enumerate() {
        map.entry(k.clone()).or_default().push(i);
    }
    map.into_iter().collect()
}

pub fn group_size_stats(groups: &[(PanelKey, Vec<usize>)]) -> (usize, usize, f64, usize, bool) {
    let n_g = groups.len();
    if n_g == 0 {
        return (0, 0, 0.0, 0, true);
    }
    let mut gmin = usize::MAX;
    let mut gmax = 0usize;
    let mut total = 0usize;
    for (_, g) in groups {
        let l = g.len();
        if l < gmin {
            gmin = l;
        }
        if l > gmax {
            gmax = l;
        }
        total += l;
    }
    let gavg = total as f64 / n_g as f64;
    (n_g, gmin, gavg, gmax, gmin == gmax)
}

/// Compute panel-level `u_i = ybar_i - xbar_i * beta - cons`, panel-level `sigma_u`,
/// and observation-level `corr(u_i, Xb)` matching Stata `[XT] xtreg, fe` / `xtivreg, fe`.
pub fn panel_u_stats(
    y: &[f64],
    x: &[Vec<f64>],
    beta: &[f64],
    cons: f64,
    groups: &[(PanelKey, Vec<usize>)],
) -> (Vec<f64>, f64, f64) {
    let k = x.first().map_or(0, Vec::len);
    let n = y.len();
    let mut u_vals = Vec::with_capacity(groups.len());
    let mut u_obs = Vec::with_capacity(n);
    let mut xb_obs = Vec::with_capacity(n);
    for (_, g) in groups {
        let ti = g.len() as f64;
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut xbb = 0.0;
        for j in 0..k {
            let xmj = g.iter().map(|&i| x[i][j]).sum::<f64>() / ti;
            xbb += xmj * beta[j];
        }
        let ui = yb - xbb - cons;
        u_vals.push(ui);
        for &i in g {
            let xbi: f64 = (0..k).map(|j| x[i][j] * beta[j]).sum();
            u_obs.push(ui);
            xb_obs.push(xbi);
        }
    }
    let sigma_u = sample_sd(&u_vals);
    let corr_ui_xb = corr_signed(&u_obs, &xb_obs);
    (u_vals, sigma_u, corr_ui_xb)
}

pub fn r2_wbo(
    y: &[f64],
    x: &[Vec<f64>],
    beta: &[f64],
    groups: &[(PanelKey, Vec<usize>)],
) -> (f64, f64, f64) {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let mut y_dm = vec![0.0; n];
    let mut xb_dm = vec![0.0; n];
    let mut y_b = Vec::with_capacity(groups.len());
    let mut xb_b = Vec::with_capacity(groups.len());
    let mut xb_o = vec![0.0; n];
    for (_, g) in groups {
        let ti = g.len() as f64;
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut xbar = vec![0.0; k];
        for &i in g {
            for j in 0..k {
                xbar[j] += x[i][j];
            }
        }
        for v in &mut xbar {
            *v /= ti;
        }
        let xbb: f64 = xbar.iter().zip(beta).map(|(a, b)| a * b).sum();
        y_b.push(yb);
        xb_b.push(xbb);
        for &i in g {
            let xbi: f64 = x[i].iter().zip(beta).map(|(a, b)| a * b).sum();
            xb_o[i] = xbi;
            y_dm[i] = y[i] - yb;
            xb_dm[i] = xbi - xbb;
        }
    }
    (corr_sq(&xb_dm, &y_dm), corr_sq(&xb_b, &y_b), corr_sq(&xb_o, y))
}

// ---------------------------------------------------------------------------
// Kernel & Driscoll–Kraay HAC VCE (StataNow)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HacKernel {
    Bartlett,
    Parzen,
    QuadraticSpectral,
}

pub fn hac_kernel_weight(kernel: HacKernel, l: usize, m: f64) -> f64 {
    if l == 0 {
        return 1.0;
    }
    if m <= 0.0 {
        return 0.0;
    }
    match kernel {
        HacKernel::Bartlett => {
            let x = (l as f64) / (m + 1.0);
            if x >= 1.0 { 0.0 } else { 1.0 - x }
        }
        HacKernel::Parzen => {
            let x = (l as f64) / (m + 1.0);
            if x <= 0.5 {
                1.0 - 6.0 * x * x + 6.0 * x * x * x
            } else if x <= 1.0 {
                2.0 * (1.0 - x).powi(3)
            } else {
                0.0
            }
        }
        HacKernel::QuadraticSpectral => {
            let x = (l as f64) / (m + 1.0);
            if x <= 1e-12 {
                1.0
            } else {
                let z = 6.0 * std::f64::consts::PI * x / 5.0;
                3.0 * (z.sin() / z - z.cos()) / (z * z)
            }
        }
    }
}

/// Newey–West (1994) automatic lag selection on cross-sectional score sums `s_grid`
/// following Stata `[R] regress` `vce(hac kernel opt [#])`.
fn newey_west_opt_lag(
    s_grid: &[Vec<f64>],
    kernel: HacKernel,
    include_cols: &[bool],
    opt_tuning: Option<f64>,
) -> usize {
    let t_span = s_grid.len();
    if t_span <= 2 {
        return 0;
    }
    let p = s_grid[0].len();
    let h: Vec<f64> = s_grid
        .iter()
        .map(|gt| {
            let mut s = 0.0;
            for j in 0..p {
                if include_cols[j] {
                    s += gt[j];
                }
            }
            s
        })
        .collect();
    let tf = t_span as f64;
    let tuning = opt_tuning.unwrap_or(20.0);
    let m_star = match kernel {
        HacKernel::Bartlett => (tuning * (tf / 100.0).powf(2.0 / 9.0)).floor() as usize,
        HacKernel::Parzen => (tuning * (tf / 100.0).powf(4.0 / 25.0)).floor() as usize,
        HacKernel::QuadraticSpectral => (tuning * (tf / 100.0).powf(2.0 / 25.0)).floor() as usize,
    }
    .min(t_span.saturating_sub(1));

    let sigma = |k: usize| -> f64 {
        let mut s = 0.0;
        for t in k..t_span {
            s += h[t] * h[t - k];
        }
        s / tf
    };
    let s0 = sigma(0) + 2.0 * (1..=m_star).map(sigma).sum::<f64>();
    if s0.abs() <= 1e-30 {
        return 0;
    }
    let (s_q, q, c_gamma) = match kernel {
        HacKernel::Bartlett => {
            let s1: f64 = 2.0 * (1..=m_star).map(|j| (j as f64) * sigma(j)).sum::<f64>();
            (s1, 1.0_f64, 1.1447_f64)
        }
        HacKernel::Parzen => {
            let s2: f64 = 2.0 * (1..=m_star).map(|j| ((j * j) as f64) * sigma(j)).sum::<f64>();
            (s2, 2.0_f64, 2.6614_f64)
        }
        HacKernel::QuadraticSpectral => {
            let s2: f64 = 2.0 * (1..=m_star).map(|j| ((j * j) as f64) * sigma(j)).sum::<f64>();
            (s2, 2.0_f64, 1.3221_f64)
        }
    };
    let power = 1.0 / (2.0 * q + 1.0);
    let gamma = c_gamma * (s_q / s0).powi(2).powf(power);
    let m = gamma * tf.powf(power);
    let raw = match kernel {
        HacKernel::QuadraticSpectral => m.round() as usize,
        _ => m.floor() as usize,
    };
    raw.min(m_star)
}

/// Driscoll–Kraay (1998) HAC covariance estimator following StataNow `[XT] xtreg`.
#[allow(clippy::too_many_arguments)]
pub fn driscoll_kraay_vcov(
    x: &[Vec<f64>],
    resids: &[f64],
    time_vals: &[f64],
    bread: &[Vec<f64>],
    omitted: &[bool],
    rank: usize,
    kernel: HacKernel,
    lag_opt: Option<usize>,
    use_opt: bool,
    opt_tuning: Option<f64>,
    delta: f64,
) -> (Vec<Vec<f64>>, usize, usize) {
    let n = x.len();
    let p = x.first().map_or(0, Vec::len);
    // Group cross-sectional scores by sorted unique time values
    let mut t_map: BTreeMap<PanelKey, (f64, Vec<f64>)> = BTreeMap::new();
    for i in 0..n {
        let tv = time_vals[i];
        let Some(tk) = PanelKey::from_num(tv) else {
            continue;
        };
        let entry = t_map.entry(tk).or_insert_with(|| (tv, vec![0.0; p]));
        let ei = resids[i];
        let row = &x[i];
        for j in 0..p {
            if !omitted[j] {
                entry.1[j] += row[j] * ei;
            }
        }
    }
    let t_keys: Vec<f64> = t_map.values().map(|(tv, _)| *tv).collect();
    let g_t: Vec<Vec<f64>> = t_map.into_values().map(|(_, v)| v).collect();
    let t_len = g_t.len();
    // Use calendar-time grid stepped by `delta` (zero scores on gap periods) when aligned.
    let step = if delta.is_finite() && delta > 0.0 {
        delta
    } else {
        1.0
    };
    let s_grid: Vec<Vec<f64>> = if !t_keys.is_empty() {
        let t_min = t_keys[0];
        let t_max = t_keys[t_keys.len() - 1];
        let span_f = (t_max - t_min) / step;
        let aligned = span_f.is_finite()
            && (0.0..=100_000.0).contains(&span_f)
            && t_keys.iter().all(|&tv| {
                let q = (tv - t_min) / step;
                (q - q.round()).abs() <= 1e-6
            });
        if aligned {
            let span = (span_f.round() as usize) + 1;
            let mut grid = vec![vec![0.0; p]; span];
            for (&tv, row) in t_keys.iter().zip(g_t) {
                let idx = ((tv - t_min) / step).round() as usize;
                grid[idx] = row;
            }
            grid
        } else {
            g_t
        }
    } else {
        g_t
    };
    let t_span = s_grid.len();
    let lag = if let Some(l) = lag_opt {
        l.min(t_span.saturating_sub(1))
    } else if !use_opt {
        t_len.saturating_sub(2).min(t_span.saturating_sub(1))
    } else {
        let inc: Vec<bool> = (0..p).map(|j| !omitted[j] && j + 1 < p).collect();
        newey_west_opt_lag(&s_grid, kernel, &inc, opt_tuning)
    };

    let mut meat = vec![vec![0.0; p]; p];
    // l = 0
    for gt in &s_grid {
        for a in 0..p {
            if omitted[a] {
                continue;
            }
            for b in a..p {
                if !omitted[b] {
                    meat[a][b] += gt[a] * gt[b];
                }
            }
        }
    }
    // l = 1..=loop_max (Quadratic Spectral does not vanish for l > m)
    let loop_max = if kernel == HacKernel::QuadraticSpectral && lag > 0 {
        t_span.saturating_sub(1)
    } else {
        lag
    };
    for l in 1..=loop_max {
        let w = hac_kernel_weight(kernel, l, lag as f64);
        if w.abs() <= 1e-15 {
            continue;
        }
        for t in l..t_span {
            let gt = &s_grid[t];
            let gtl = &s_grid[t - l];
            for a in 0..p {
                if omitted[a] {
                    continue;
                }
                for b in a..p {
                    if !omitted[b] {
                        meat[a][b] += w * (gt[a] * gtl[b] + gtl[a] * gt[b]);
                    }
                }
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            meat[a][b] = meat[b][a];
        }
    }
    let scale = if n > rank && t_len > 1 {
        ((n.saturating_sub(1) as f64) / ((n - rank) as f64))
            * ((t_len as f64) / ((t_len - 1) as f64))
    } else {
        1.0
    };
    let vcov = sandwich_matrix(bread, &meat, scale);
    (vcov, lag, t_len)
}

// ---------------------------------------------------------------------------
// Halperin Alternating Projection Method (APM) for xtreg, fe absorb()
// ---------------------------------------------------------------------------

fn apm_scaled_tol(vec: &[f64], base_tol: f64) -> f64 {
    let max_abs = vec
        .iter()
        .copied()
        .map(f64::abs)
        .fold(0.0_f64, f64::max);
    (base_tol * max_abs.max(1.0)).max(32.0 * f64::EPSILON * max_abs)
}

/// Compute residual vector `v` after projecting out categorical factor arrays `factors`
/// using Halperin alternating projections (with simple Aitken/Barzilai acceleration fallback).
/// Returns `(residual, iterations, converged)`.
pub fn apm_halperin_residual(
    input: &[f64],
    factors: &[Vec<usize>],
    n_levels: &[usize],
    tol: f64,
    max_iter: usize,
) -> (Vec<f64>, usize, bool) {
    let n = input.len();
    let h = factors.len();
    let mut y = input.to_vec();
    if h == 0 || n == 0 {
        return (y, 0, true);
    }
    let max_l = n_levels.iter().copied().max().unwrap_or(0);
    let mut sums = vec![0.0; max_l];
    let mut cnts = vec![0usize; max_l];

    // Precompute counts once per factor
    let all_cnts: Vec<Vec<usize>> = factors
        .iter()
        .zip(n_levels)
        .map(|(f, &ml)| {
            let mut c = vec![0usize; ml];
            for &lv in f {
                c[lv] += 1;
            }
            c
        })
        .collect();

    let mut converged = false;
    let mut iters = 0usize;
    let mut prev = vec![0.0; n];
    for iter in 1..=max_iter {
        iters = iter;
        prev.copy_from_slice(&y);
        for k in 0..h {
            let ml = n_levels[k];
            let f = &factors[k];
            let c = &all_cnts[k];
            sums[..ml].fill(0.0);
            for i in 0..n {
                sums[f[i]] += y[i];
            }
            for lv in 0..ml {
                if c[lv] > 0 {
                    sums[lv] /= c[lv] as f64;
                }
            }
            for i in 0..n {
                y[i] -= sums[f[i]];
            }
        }
        // Symmetric backward sweep (improves convergence & maintains symmetry)
        for k in (0..h).rev() {
            let ml = n_levels[k];
            let f = &factors[k];
            let c = &all_cnts[k];
            sums[..ml].fill(0.0);
            for i in 0..n {
                sums[f[i]] += y[i];
            }
            for lv in 0..ml {
                if c[lv] > 0 {
                    sums[lv] /= c[lv] as f64;
                }
            }
            for i in 0..n {
                y[i] -= sums[f[i]];
            }
        }
        let mut max_diff = 0.0_f64;
        for i in 0..n {
            let d = (y[i] - prev[i]).abs();
            if d > max_diff {
                max_diff = d;
            }
        }
        if max_diff <= apm_scaled_tol(input, tol) {
            converged = true;
            break;
        }
    }
    let _ = &mut cnts;
    (y, iters, converged)
}

/// Decompose `u_hat = y - X * beta` into `(panel_u, absorbed_d, resid_e)` via APM
/// following `[XT] xtreg postestimation` Methods and formulas.
pub fn apm_decompose_u_d_e(
    u_hat: &[f64],
    panel_factor: &[usize],
    n_panels: usize,
    extra_factors: &[Vec<usize>],
    extra_levels: &[usize],
    tol: f64,
    max_iter: usize,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, usize, bool) {
    let n = u_hat.len();
    let mut iters = 0usize;
    let mut converged = false;
    let mut e = u_hat.to_vec();
    let mut u = vec![0.0; n];
    let mut d = vec![0.0; n];
    let mut p_cnt = vec![0usize; n_panels];
    for &lv in panel_factor {
        p_cnt[lv] += 1;
    }
    let mut p_sum = vec![0.0; n_panels];
    for _ in 0..max_iter {
        // Project e onto panel effects (i1)
        p_sum.fill(0.0);
        for i in 0..n {
            p_sum[panel_factor[i]] += e[i];
        }
        for lv in 0..n_panels {
            if p_cnt[lv] > 0 {
                p_sum[lv] /= p_cnt[lv] as f64;
            }
        }
        let mut max_u = 0.0_f64;
        let mut e1 = vec![0.0; n];
        for i in 0..n {
            let du = p_sum[panel_factor[i]];
            u[i] += du;
            e1[i] = e[i] - du;
            if du.abs() > max_u {
                max_u = du.abs();
            }
        }
        // Project e1 onto extra absorbed vars (i2)
        let (e2, _, _) = apm_halperin_residual(&e1, extra_factors, extra_levels, tol, 200);
        let mut max_d = 0.0_f64;
        for i in 0..n {
            let dd = e1[i] - e2[i];
            d[i] += dd;
            if dd.abs() > max_d {
                max_d = dd.abs();
            }
        }
        e = e2;
        iters += 1;
        if max_u.max(max_d) <= apm_scaled_tol(u_hat, tol) {
            converged = true;
            break;
        }
    }
    (u, d, e, iters, converged)
}

// ---------------------------------------------------------------------------
// Unified output struct for xtreg
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtregOutput {
    pub model: &'static str, // "be", "fe", "re", "ml", "cre"
    pub coefs: Vec<f64>,     // length p = k (+ 1 cons) or 2*k+1 for cre
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub omitted: Vec<bool>,
    pub n_obs: usize,
    pub n_g: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub t_con: bool,
    pub df_m: usize,
    pub df_r: usize,
    pub df_a: usize,
    pub df_u: usize,
    pub rank: usize,
    pub r2: f64,
    pub r2_a: f64,
    pub r2_w: f64,
    pub r2_b: f64,
    pub r2_o: f64,
    pub rmse: f64,
    pub f_stat: Option<f64>,
    pub f_f: Option<f64>,
    pub p_f: Option<f64>,
    pub chi2: Option<f64>,
    pub p: Option<f64>,
    pub ll: Option<f64>,
    pub ll_0: Option<f64>,
    pub chi2_c: Option<f64>,
    pub p_c: Option<f64>,
    pub sigma_u: f64,
    pub sigma_e: f64,
    pub rho: f64,
    pub corr: f64,
    pub se_sigma_u: Option<f64>,
    pub se_sigma_e: Option<f64>,
    pub se_rho: Option<f64>,
    pub theta_quants: Option<[f64; 5]>, // min, 5%, 50%, 95%, max
    pub n_clust: Option<usize>,
    pub hac_lag: Option<usize>,
    pub chi2_mundlak: Option<f64>,
    pub df_mundlak: Option<usize>,
    pub p_mundlak: Option<f64>,
    pub cre_mean_omitted: Vec<bool>, // length k (true if time-invariant / omitted from xt_means)
    pub apm_iters_y: usize,
    pub apm_iters_x: Vec<usize>,
    pub apm_iters_u: usize,
    pub apm_converged: bool,
    pub absorbed_levels: Vec<usize>,
    pub panel_u: Vec<f64>,
    pub absorbed_d: Vec<f64>,
}

// ---------------------------------------------------------------------------
// 1a. xtreg, be
// ---------------------------------------------------------------------------

pub fn fit_xtreg_be_engine(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    wls: bool,
) -> Result<XtregOutput, String> {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let p = k + 1;
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, t_con) = group_size_stats(&groups);
    if n_g <= 1 {
        return Err("insufficient groups for xtreg, be".to_string());
    }

    let mut y_b = Vec::with_capacity(n_g);
    let mut x_b = Vec::with_capacity(n_g);
    let mut w_b = Vec::with_capacity(n_g);
    for (_, g) in &groups {
        let ti = g.len() as f64;
        y_b.push(g.iter().map(|&i| y[i]).sum::<f64>() / ti);
        let mut row = vec![0.0; p];
        for j in 0..k {
            row[j] = g.iter().map(|&i| x[i][j]).sum::<f64>() / ti;
        }
        row[k] = 1.0;
        x_b.push(row);
        w_b.push(ti);
    }
    let w_opt = if wls && !t_con {
        Some(w_b.as_slice())
    } else {
        None
    };
    let (coefs, xtx_inv, omitted, rank) = ols_with_omitted(&x_b, &y_b, w_opt);
    let df_m = rank.saturating_sub(if omitted[k] { 0 } else { 1 });
    let df_r = n_g.saturating_sub(rank);
    if df_r == 0 {
        return Err("insufficient degrees of freedom for xtreg, be".to_string());
    }

    let w_sum: f64 = w_opt.map_or(n_g as f64, |ws| ws.iter().sum());
    let y_mean: f64 = y_b
        .iter()
        .enumerate()
        .map(|(i, &yi)| w_opt.map_or(1.0, |ws| ws[i]) * yi)
        .sum::<f64>()
        / w_sum;
    let mut rss = 0.0;
    let mut tss = 0.0;
    for i in 0..n_g {
        let wi = w_opt.map_or(1.0, |ws| ws[i]);
        let yhat: f64 = x_b[i].iter().zip(&coefs).map(|(a, b)| a * b).sum();
        let e = y_b[i] - yhat;
        rss += wi * e * e;
        tss += wi * (y_b[i] - y_mean).powi(2);
    }
    // Stata weights `aweight=T_i` normalized to sum = n_g for variance scale
    let w_norm = if w_opt.is_some() { (n_g as f64) / w_sum } else { 1.0 };
    let rss_n = rss * w_norm;
    let s2 = rss_n / (df_r as f64);
    let vcov = scale_mat(&xtx_inv, s2 / w_norm);
    let ses = diag_sqrt(&vcov);
    let rmse = s2.sqrt();
    let r2_b = if tss > 0.0 { (1.0 - rss / tss).clamp(0.0, 1.0) } else { 0.0 };
    let (r2_w, _, r2_o) = r2_wbo(y, x, &coefs[..k], &groups);
    let f_stat = if df_m > 0 && rss > 0.0 {
        Some(((tss - rss) / (df_m as f64)) / (rss / (df_r as f64)))
    } else {
        None
    };
    let p_val = f_stat.map(|f| f_sf(f, df_m as f64, df_r as f64));
    let ng_f = n_g as f64;
    let ll = if n_g > 0 && rss > 0.0 {
        Some(-0.5 * ng_f * (1.0 + (2.0 * std::f64::consts::PI).ln() + (rss / ng_f).ln()))
    } else {
        None
    };
    let ll_0 = if n_g > 0 && tss > 0.0 {
        Some(-0.5 * ng_f * (1.0 + (2.0 * std::f64::consts::PI).ln() + (tss / ng_f).ln()))
    } else {
        None
    };

    let r2_a = if df_r > 0 && n_g > 1 {
        1.0 - (1.0 - r2_b) * ((n_g - 1) as f64) / (df_r as f64)
    } else {
        f64::NAN
    };
    Ok(XtregOutput {
        model: "be",
        coefs,
        ses,
        vcov,
        omitted,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        t_con,
        df_m,
        df_r,
        df_a: 0,
        df_u: 0,
        rank,
        r2: r2_b,
        r2_a,
        r2_w,
        r2_b,
        r2_o,
        rmse,
        f_stat,
        f_f: None,
        p_f: None,
        chi2: None,
        p: p_val,
        ll,
        ll_0,
        chi2_c: None,
        p_c: None,
        sigma_u: 0.0,
        sigma_e: 0.0,
        rho: 0.0,
        corr: 0.0,
        se_sigma_u: None,
        se_sigma_e: None,
        se_rho: None,
        theta_quants: None,
        n_clust: None,
        hac_lag: None,
        chi2_mundlak: None,
        df_mundlak: None,
        p_mundlak: None,
        cre_mean_omitted: Vec::new(),
        apm_iters_y: 0,
        apm_iters_x: Vec::new(),
        apm_iters_u: 0,
        apm_converged: true,
        absorbed_levels: Vec::new(),
        panel_u: Vec::new(),
        absorbed_d: Vec::new(),
    })
}

// ---------------------------------------------------------------------------
// 1b. xtreg, fe (including cluster, robust, dkraay, and absorb())
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub enum XtregFeVce<'a> {
    Conventional,
    Cluster {
        keys: &'a [PanelKey],
        panels_nested: bool,
    },
    Dkraay {
        time_vals: &'a [f64],
        kernel: HacKernel,
        lag: Option<usize>,
        use_opt: bool,
        opt_tuning: Option<f64>,
        delta: f64,
    },
}

/// Returns `true` iff every distinct key in `inner` maps to a single key in `outer`.
pub fn are_keys_nested(inner: &[PanelKey], outer: &[PanelKey]) -> bool {
    let mut map: HashMap<&PanelKey, &PanelKey> = HashMap::new();
    for (i_key, o_key) in inner.iter().zip(outer.iter()) {
        if let Some(&prev) = map.get(i_key) {
            if prev != o_key {
                return false;
            }
        } else {
            map.insert(i_key, o_key);
        }
    }
    true
}

/// Returns `true` iff every distinct integer level `0..n_levels` in `factor` maps to a single key in `outer`.
fn are_factor_levels_nested(factor: &[usize], n_levels: usize, outer: &[PanelKey]) -> bool {
    let mut map: Vec<Option<&PanelKey>> = vec![None; n_levels];
    for (&lv, o_key) in factor.iter().zip(outer.iter()) {
        if lv >= n_levels {
            continue;
        }
        if let Some(prev) = map[lv] {
            if prev != o_key {
                return false;
            }
        } else {
            map[lv] = Some(o_key);
        }
    }
    true
}

/// Numerator df for the F test of panel effects given one absorbed factor:
/// n_g minus connected components of the panel-by-level bipartite graph.
fn absorb_panel_df_u(panel_factor: &[usize], n_g: usize, factor: &[usize], levels: usize) -> usize {
    let mut parent: Vec<usize> = (0..n_g + levels).collect();
    fn find(p: &mut Vec<usize>, mut a: usize) -> usize {
        while p[a] != a {
            p[a] = p[p[a]];
            a = p[a];
        }
        a
    }
    for i in 0..panel_factor.len() {
        let a = find(&mut parent, panel_factor[i]);
        let b = find(&mut parent, n_g + factor[i]);
        if a != b {
            parent[a] = b;
        }
    }
    let mut roots = std::collections::HashSet::new();
    let mut used = vec![false; n_g + levels];
    for i in 0..panel_factor.len() {
        used[panel_factor[i]] = true;
        used[n_g + factor[i]] = true;
    }
    for v in 0..n_g + levels {
        if used[v] {
            let r = find(&mut parent, v);
            roots.insert(r);
        }
    }
    n_g.saturating_sub(roots.len())
}

pub fn fit_xtreg_fe_engine(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    vce: XtregFeVce<'_>,
    extra_factors: Option<(&[Vec<usize>], &[usize])>,
    nosigmau: bool,
    nouitest: bool,
) -> Result<XtregOutput, String> {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let p = k + 1;
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, t_con) = group_size_stats(&groups);
    if n <= n_g {
        return Err("insufficient observations for xtreg, fe".to_string());
    }

    // Build panel integer index 0..n_g for fast projection
    let mut panel_factor = vec![0usize; n];
    for (gid, (_, g)) in groups.iter().enumerate() {
        for &i in g {
            panel_factor[i] = gid;
        }
    }

    let y_grand = y.iter().sum::<f64>() / (n as f64);
    let mut x_grand = vec![0.0; k];
    for row in x {
        for j in 0..k {
            x_grand[j] += row[j];
        }
    }
    for v in &mut x_grand {
        *v /= n as f64;
    }

    let mut apm_iters_y = 0usize;
    let mut apm_iters_x = Vec::new();
    let mut apm_iters_u = 0usize;
    let mut apm_converged = true;
    let mut absorbed_levels = Vec::new();

    let (y_tr, x_tr, df_a) = if let Some((ef, el)) = extra_factors {
        let mut all_f = Vec::with_capacity(1 + ef.len());
        let mut all_l = Vec::with_capacity(1 + el.len());
        all_f.push(panel_factor.clone());
        all_l.push(n_g);
        for (f, &lv) in ef.iter().zip(el) {
            all_f.push(f.clone());
            all_l.push(lv);
            absorbed_levels.push(lv);
        }
        let (yr, iy, cy) = apm_halperin_residual(y, &all_f, &all_l, 1e-10, 2000);
        apm_iters_y = iy;
        apm_converged &= cy;
        let y_t: Vec<f64> = yr.into_iter().map(|v| v + y_grand).collect();
        let mut x_t = vec![vec![0.0; p]; n];
        for j in 0..k {
            let col: Vec<f64> = x.iter().map(|r| r[j]).collect();
            let (xr, ix, cx) = apm_halperin_residual(&col, &all_f, &all_l, 1e-10, 2000);
            apm_iters_x.push(ix);
            apm_converged &= cx;
            let xg = x_grand[j];
            for i in 0..n {
                x_t[i][j] = xr[i] + xg;
            }
        }
        for row in &mut x_t {
            row[k] = 1.0;
        }
        // Default Stata `xtreg, fe absorb(...)` df_a = sum(levels - 1) - (wait: check Ex 9!)
        // In Ex 9: n=28093, N_g=4699, county=3200, k=8, df_r=20187 ->
        // 28093 - 9 - 20187 = 7897 = (4699 - 1) + (3200 - 1) = 4698 + 3199!
        let mut df_abs = n_g.saturating_sub(1);
        for &lv in el {
            df_abs += lv.saturating_sub(1);
        }
        (y_t, x_t, df_abs)
    } else {
        let mut y_t = vec![0.0; n];
        let mut x_t = vec![vec![0.0; p]; n];
        for (_, g) in &groups {
            let ti = g.len() as f64;
            let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
            let mut xb = vec![0.0; k];
            for &i in g {
                for j in 0..k {
                    xb[j] += x[i][j];
                }
            }
            for v in &mut xb {
                *v /= ti;
            }
            for &i in g {
                y_t[i] = y[i] - yb + y_grand;
                for j in 0..k {
                    x_t[i][j] = x[i][j] - xb[j] + x_grand[j];
                }
                x_t[i][k] = 1.0;
            }
        }
        (y_t, x_t, n_g.saturating_sub(1))
    };

    // Detect time-invariant (zero within-variance) regressors BEFORE running OLS so they
    // don't get confused with the grand mean added back.
    let mut pre_omitted = vec![false; p];
    for j in 0..k {
        let mut ss = 0.0;
        let xg = x_grand[j];
        for row in &x_tr {
            let d = row[j] - xg;
            ss += d * d;
        }
        let raw_ss: f64 = x.iter().map(|r| (r[j] - xg).powi(2)).sum();
        if ss <= 1e-12 * raw_ss.max(1.0) {
            pre_omitted[j] = true;
        }
    }
    // Fit OLS on non-pre-omitted columns (deviated form for numerical stability)
    let kept_slope: Vec<usize> = (0..k).filter(|&j| !pre_omitted[j]).collect();
    let ks = kept_slope.len();
    let y_dm_only: Vec<f64> = y_tr.iter().map(|&v| v - y_grand).collect();
    let x_dm_only: Vec<Vec<f64>> = (0..n)
        .map(|i| kept_slope.iter().map(|&j| x_tr[i][j] - x_grand[j]).collect())
        .collect();
    let (beta_s, xtx_inv_s, om_s, rank_s) = ols_with_omitted(&x_dm_only, &y_dm_only, None);

    let mut omitted = pre_omitted;
    let mut coefs = vec![0.0; p];
    for (idx, &j) in kept_slope.iter().enumerate() {
        omitted[j] = om_s[idx];
        coefs[j] = beta_s[idx];
    }
    let mut cons = y_grand;
    for j in 0..k {
        cons -= x_grand[j] * coefs[j];
    }
    coefs[k] = cons;

    // Build full (x_tr)' x_tr inverse using block formula (since x_tr has means added back)
    let mut xtx_inv = vec![vec![0.0; p]; p];
    let inv_n = 1.0 / (n as f64);
    for (a, &ja) in kept_slope.iter().enumerate() {
        if omitted[ja] {
            continue;
        }
        for (b, &jb) in kept_slope.iter().enumerate() {
            if !omitted[jb] {
                xtx_inv[ja][jb] = xtx_inv_s[a][b];
            }
        }
    }
    let mut v_xbar = vec![0.0; p];
    for (a, &ja) in kept_slope.iter().enumerate() {
        if omitted[ja] {
            continue;
        }
        let mut s = 0.0;
        for (b, &jb) in kept_slope.iter().enumerate() {
            if !omitted[jb] {
                s += xtx_inv_s[a][b] * x_grand[jb];
            }
        }
        v_xbar[ja] = s;
        xtx_inv[ja][k] = -s;
        xtx_inv[k][ja] = -s;
    }
    let quad_xbar: f64 = kept_slope
        .iter()
        .filter(|&&j| !omitted[j])
        .map(|&j| x_grand[j] * v_xbar[j])
        .sum();
    xtx_inv[k][k] = inv_n + quad_xbar;

    let rank = rank_s + 1; // slope rank + intercept
    let df_m = rank_s;
    let df_r_conv = n.saturating_sub(df_a + rank);
    if df_r_conv == 0 {
        return Err("insufficient degrees of freedom for xtreg, fe".to_string());
    }

    let mut resids = vec![0.0; n];
    let mut rss = 0.0;
    let mut tss_w_dm = 0.0;
    for i in 0..n {
        let yhat: f64 = (0..ks).map(|a| x_dm_only[i][a] * beta_s[a]).sum();
        let e = y_dm_only[i] - yhat;
        resids[i] = e;
        rss += e * e;
        tss_w_dm += y_dm_only[i] * y_dm_only[i];
    }
    // When absorb() is active, R-squared within is relative to panel-within TSS (without extra factors).
    let tss_w = if extra_factors.is_some() {
        let mut s = 0.0;
        for (_, g) in &groups {
            let ti = g.len() as f64;
            let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
            for &i in g {
                s += (y[i] - yb).powi(2);
            }
        }
        s
    } else {
        tss_w_dm
    };
    let s2 = rss / (df_r_conv as f64);
    let sigma_e = s2.sqrt();
    let r2_w = if tss_w > 0.0 {
        (1.0 - rss / tss_w).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (_, r2_b, r2_o) = r2_wbo(y, x, &coefs[..k], &groups);

    // Pooled OLS RSS for F test that all u_i = 0 (only when no absorb or !nouitest)
    let f_u_pair = if !nouitest && extra_factors.is_none() {
        let mut x_pool = Vec::with_capacity(n);
        for i in 0..n {
            let mut row = kept_slope
                .iter()
                .filter(|&&j| !omitted[j])
                .map(|&j| x[i][j])
                .collect::<Vec<_>>();
            row.push(1.0);
            x_pool.push(row);
        }
        let (b_pool, _, _, _) = ols_with_omitted(&x_pool, y, None);
        let rss_pool: f64 = (0..n)
            .map(|i| {
                let yh: f64 = x_pool[i].iter().zip(&b_pool).map(|(a, b)| a * b).sum();
                (y[i] - yh).powi(2)
            })
            .sum();
        let f_f = if df_a > 0 && rss > 0.0 {
            ((rss_pool - rss) / (df_a as f64)) / (rss / (df_r_conv as f64))
        } else {
            0.0
        };
        Some((f_f.max(0.0), f_sf(f_f.max(0.0), df_a as f64, df_r_conv as f64)))
    } else {
        None
    };

    // Panel fixed effects u_i and corr(u_i, Xb)
    let (panel_u, absorbed_d, sigma_u, corr) = if let Some((ef, el)) = extra_factors {
        if nosigmau {
            (vec![0.0; n_g], Vec::new(), 0.0, 0.0)
        } else {
            let u_hat: Vec<f64> = (0..n)
                .map(|i| {
                    let xbi: f64 = (0..k).map(|j| x[i][j] * coefs[j]).sum::<f64>() + cons;
                    y[i] - xbi
                })
                .collect();
            let (u_obs, d_obs, _e_obs, iters_u, conv_u) =
                apm_decompose_u_d_e(&u_hat, &panel_factor, n_g, ef, el, 1e-10, 2000);
            apm_iters_u = iters_u;
            apm_converged &= conv_u;
            let mut u_grp = vec![0.0; n_g];
            let mut u_obs_rep = Vec::with_capacity(n);
            let mut xb_obs_rep = Vec::with_capacity(n);
            for (gid, (_, g)) in groups.iter().enumerate() {
                let ti = g.len() as f64;
                let ug = g.iter().map(|&i| u_obs[i]).sum::<f64>() / ti;
                u_grp[gid] = ug;
                for &i in g {
                    let xbi: f64 = (0..k).map(|j| x[i][j] * coefs[j]).sum();
                    u_obs_rep.push(ug);
                    xb_obs_rep.push(xbi);
                }
            }
            let su = sample_sd(&u_grp);
            let cr = corr_signed(&u_obs_rep, &xb_obs_rep);
            (u_grp, d_obs, su, cr)
        }
    } else {
        if nosigmau {
            (vec![0.0; n_g], Vec::new(), 0.0, 0.0)
        } else {
            let (u_g, su, cr) = panel_u_stats(y, x, &coefs[..k], cons, &groups);
            (u_g, Vec::new(), su, cr)
        }
    };
    // Restricted RSS for F test that all u_i = 0, projecting [y, x] out of absorb() factors under H0.
    let df_u_eff = match extra_factors {
        Some((ef, el)) if ef.len() == 1 => absorb_panel_df_u(&panel_factor, n_g, &ef[0], el[0]),
        _ => n_g.saturating_sub(1),
    };
    let f_u_absorb_fixed = if !nouitest && extra_factors.is_some() {
        let df_u = df_u_eff;
        if df_u > 0 && rss > 0.0 && df_r_conv > 0 {
            let (ef, el) = extra_factors.unwrap();
            let active: Vec<usize> = kept_slope.iter().copied().filter(|&j| !omitted[j]).collect();
            let (y_p, _, _) = apm_halperin_residual(y, ef, el, 1e-10, 2000);
            let cols_p: Vec<Vec<f64>> = active
                .iter()
                .map(|&j| {
                    let col: Vec<f64> = (0..n).map(|i| x[i][j]).collect();
                    apm_halperin_residual(&col, ef, el, 1e-10, 2000).0
                })
                .collect();
            let x_pool: Vec<Vec<f64>> = (0..n)
                .map(|i| cols_p.iter().map(|c| c[i]).collect())
                .collect();
            let rss_pool: f64 = if x_pool.first().is_some_and(|r| !r.is_empty()) {
                let (b_pool, _, _, _) = ols_with_omitted(&x_pool, &y_p, None);
                (0..n)
                    .map(|i| {
                        let yh: f64 = x_pool[i].iter().zip(&b_pool).map(|(a, b)| a * b).sum();
                        (y_p[i] - yh).powi(2)
                    })
                    .sum()
            } else {
                y_p.iter().map(|v| v * v).sum()
            };
            let ff = (((rss_pool - rss).max(0.0)) / (df_u as f64))
                / (rss / (df_r_conv as f64));
            Some((ff.max(0.0), f_sf(ff.max(0.0), df_u as f64, df_r_conv as f64)))
        } else {
            None
        }
    } else {
        None
    };
    let rho = if sigma_u * sigma_u + sigma_e * sigma_e > 0.0 {
        (sigma_u * sigma_u) / (sigma_u * sigma_u + sigma_e * sigma_e)
    } else {
        0.0
    };

    let (vcov, df_r, n_clust, hac_lag, r2_a_denom) = match vce {
        XtregFeVce::Conventional => (scale_mat(&xtx_inv, s2), df_r_conv, None, None, df_r_conv),
        XtregFeVce::Cluster {
            keys: ckeys,
            panels_nested,
        } => {
            let (meat, g) = cluster_meat(&x_tr, &resids, ckeys, &omitted);
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            // Note: `rank` = `rank_s + 1` already includes the intercept `_cons`.
            let panel_absorbed_dof = if !panels_nested {
                n_g.saturating_sub(1)
            } else {
                0
            };
            let non_nested_absorb_dof: usize = if let Some((ef, el)) = extra_factors {
                ef.iter()
                    .zip(el.iter())
                    .filter(|(f, &lv)| !are_factor_levels_nested(f, lv, ckeys))
                    .map(|(_, &lv)| lv.saturating_sub(1))
                    .sum()
            } else {
                0
            };
            let eff_k = rank + panel_absorbed_dof + non_nested_absorb_dof;
            let r2a_df = n.saturating_sub(eff_k);
            let scale = ((n.saturating_sub(1) as f64) / (r2a_df.max(1) as f64))
                * ((g as f64) / ((g - 1) as f64));
            let v = sandwich_matrix(&xtx_inv, &meat, scale);
            (v, g - 1, Some(g), None, r2a_df)
        }
        XtregFeVce::Dkraay {
            time_vals,
            kernel,
            lag,
            use_opt,
            opt_tuning,
            delta,
        } => {
            let (v, chosen_lag, t_len) = driscoll_kraay_vcov(
                &x_tr,
                &resids,
                time_vals,
                &xtx_inv,
                &omitted,
                rank,
                kernel,
                lag,
                use_opt,
                opt_tuning,
                delta,
            );
            (v, t_len.saturating_sub(1).max(1), None, Some(chosen_lag), df_r_conv)
        }
    };
    let r2_a = if r2_a_denom > 0 && n > 1 {
        1.0 - (1.0 - r2_w) * ((n - 1) as f64) / (r2_a_denom as f64)
    } else {
        f64::NAN
    };
    let ses = diag_sqrt(&vcov);

    let (f_stat, p_val) = match vce {
        XtregFeVce::Conventional => {
            if df_m > 0 && rss > 0.0 {
                let f = ((tss_w_dm - rss) / (df_m as f64)) / (rss / (df_r as f64));
                (Some(f.max(0.0)), Some(f_sf(f.max(0.0), df_m as f64, df_r as f64)))
            } else {
                (None, None)
            }
        }
        _ => {
            let slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
            let (w, wdf, _) = wald_zero_subset(&coefs, &vcov, &slopes);
            if wdf > 0 {
                let f = w / (wdf as f64);
                (Some(f), Some(f_sf(f, wdf as f64, df_r as f64)))
            } else {
                (None, None)
            }
        }
    };

    let (f_f, p_f) = match vce {
        XtregFeVce::Conventional if !nouitest => {
            let pair = f_u_pair.or(f_u_absorb_fixed);
            (pair.map(|x| x.0), pair.map(|x| x.1))
        }
        _ => (None, None),
    };

    let nf = n as f64;
    let ll = if n > 0 && rss > 0.0 {
        Some(-0.5 * nf * (1.0 + (2.0 * std::f64::consts::PI).ln() + (rss / nf).ln()))
    } else {
        None
    };
    let ll_0 = if n > 0 && tss_w_dm > 0.0 {
        Some(-0.5 * nf * (1.0 + (2.0 * std::f64::consts::PI).ln() + (tss_w_dm / nf).ln()))
    } else {
        None
    };

    Ok(XtregOutput {
        model: "fe",
        coefs,
        ses,
        vcov,
        omitted,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        t_con,
        df_m,
        df_r,
        df_a,
        df_u: df_u_eff,
        rank,
        r2: r2_w,
        r2_a,
        r2_w,
        r2_b,
        r2_o,
        rmse: sigma_e,
        f_stat,
        f_f,
        p_f,
        chi2: None,
        p: p_val,
        ll,
        ll_0,
        chi2_c: None,
        p_c: None,
        sigma_u,
        sigma_e,
        rho,
        corr,
        se_sigma_u: None,
        se_sigma_e: None,
        se_rho: None,
        theta_quants: None,
        n_clust,
        hac_lag,
        chi2_mundlak: None,
        df_mundlak: None,
        p_mundlak: None,
        cre_mean_omitted: Vec::new(),
        apm_iters_y,
        apm_iters_x,
        apm_iters_u,
        apm_converged,
        absorbed_levels,
        panel_u,
        absorbed_d,
    })
}

// ---------------------------------------------------------------------------
// 1c. xtreg, re (default consistent Swamy–Arora and `sa` Baltagi–Chang)
// ---------------------------------------------------------------------------

fn estimate_re_variance_components(
    y: &[f64],
    x: &[Vec<f64>],
    groups: &[(PanelKey, Vec<usize>)],
    use_sa: bool,
) -> (f64, f64) {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let n_g = groups.len();
    let p = k + 1;

    // 1. Within variance sigma_e^2
    let mut y_dm = vec![0.0; n];
    let mut x_dm = vec![vec![0.0; k]; n];
    let mut y_b = Vec::with_capacity(n_g);
    let mut x_b = Vec::with_capacity(n_g);
    let mut w_b = Vec::with_capacity(n_g);
    let mut sum_inv_t = 0.0;
    for (_, g) in groups {
        let ti = g.len() as f64;
        sum_inv_t += 1.0 / ti;
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut xb = vec![0.0; p];
        for &i in g {
            for j in 0..k {
                xb[j] += x[i][j];
            }
        }
        for j in 0..k {
            xb[j] /= ti;
        }
        xb[k] = 1.0;
        y_b.push(yb);
        x_b.push(xb.clone());
        w_b.push(ti);
        for &i in g {
            y_dm[i] = y[i] - yb;
            for j in 0..k {
                x_dm[i][j] = x[i][j] - xb[j];
            }
        }
    }
    let (beta_w, _, _, rank_w) = ols_with_omitted(&x_dm, &y_dm, None);
    let rss_w: f64 = (0..n)
        .map(|i| {
            let yh: f64 = x_dm[i].iter().zip(&beta_w).map(|(a, b)| a * b).sum();
            (y_dm[i] - yh).powi(2)
        })
        .sum();
    let df_w = n.saturating_sub(n_g + rank_w).max(1) as f64;
    let sigma_e2 = rss_w / df_w;

    // 2. Between regression
    let (beta_b, _, _, rank_b) = ols_with_omitted(&x_b, &y_b, None);
    let sigma_u2 = if !use_sa {
        let t_bar_h = (n_g as f64) / sum_inv_t;
        let rss_b: f64 = (0..n_g)
            .map(|i| {
                let yh: f64 = x_b[i].iter().zip(&beta_b).map(|(a, b)| a * b).sum();
                (y_b[i] - yh).powi(2)
            })
            .sum();
        let df_b = n_g.saturating_sub(rank_b).max(1) as f64;
        (rss_b / df_b - sigma_e2 / t_bar_h).max(0.0)
    } else {
        // Baltagi & Chang (1994) small-sample Swamy–Arora adjustment
        let rss_b_star: f64 = (0..n_g)
            .map(|i| {
                let yh: f64 = x_b[i].iter().zip(&beta_b).map(|(a, b)| a * b).sum();
                w_b[i] * (y_b[i] - yh).powi(2)
            })
            .sum();
        let xpx = xtx_matrix(&x_b, Some(&w_b));
        let (xpx_inv, _) = invert_or_pinv(&xpx);
        let w_sq: Vec<f64> = w_b.iter().map(|t| t * t).collect();
        let xzzx = xtx_matrix(&x_b, Some(&w_sq));
        let mut c_tr = 0.0;
        for a in 0..p {
            for b in 0..p {
                c_tr += xpx_inv[a][b] * xzzx[b][a];
            }
        }
        let denom = (n as f64) - c_tr;
        if denom > 0.0 {
            ((rss_b_star - ((n_g.saturating_sub(rank_b)) as f64) * sigma_e2) / denom).max(0.0)
        } else {
            0.0
        }
    };
    (sigma_u2, sigma_e2)
}

pub fn fit_xtreg_re_engine(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    use_sa: bool,
    cluster_keys: Option<&[PanelKey]>,
) -> Result<XtregOutput, String> {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let p = k + 1;
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, t_con) = group_size_stats(&groups);
    if n <= p || n_g == 0 {
        return Err("insufficient observations for xtreg, re".to_string());
    }

    let (sigma_u2, sigma_e2) = estimate_re_variance_components(y, x, &groups, use_sa);
    let sigma_u = sigma_u2.sqrt();
    let sigma_e = sigma_e2.sqrt();
    let rho = if sigma_u2 + sigma_e2 > 0.0 {
        sigma_u2 / (sigma_u2 + sigma_e2)
    } else {
        0.0
    };

    let mut y_gls = vec![0.0; n];
    let mut x_gls = vec![vec![0.0; p]; n];
    let mut thetas = Vec::with_capacity(n_g);
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let denom = ti * sigma_u2 + sigma_e2;
        let theta_i = if denom > 0.0 {
            1.0 - (sigma_e2 / denom).sqrt()
        } else {
            0.0
        };
        thetas.push(theta_i);
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut xb = vec![0.0; k];
        for &i in g {
            for j in 0..k {
                xb[j] += x[i][j];
            }
        }
        for v in &mut xb {
            *v /= ti;
        }
        for &i in g {
            y_gls[i] = y[i] - theta_i * yb;
            for j in 0..k {
                x_gls[i][j] = x[i][j] - theta_i * xb[j];
            }
            x_gls[i][k] = 1.0 - theta_i;
        }
    }
    thetas.sort_by(|a, b| a.total_cmp(b));
    let theta_quants = Some([
        thetas[0],
        stata_quantile(&thetas, 5.0),
        stata_quantile(&thetas, 50.0),
        stata_quantile(&thetas, 95.0),
        thetas[thetas.len() - 1],
    ]);

    let (coefs, xtx_inv, omitted, rank) = ols_with_omitted(&x_gls, &y_gls, None);
    let mut resids = vec![0.0; n];
    let mut rss = 0.0;
    for i in 0..n {
        let yh: f64 = x_gls[i].iter().zip(&coefs).map(|(a, b)| a * b).sum();
        let e = y_gls[i] - yh;
        resids[i] = e;
        rss += e * e;
    }
    let s2 = rss / (n.saturating_sub(rank).max(1) as f64);
    let (vcov, n_clust) = if let Some(ckeys) = cluster_keys {
        let (meat, g) = cluster_meat(&x_gls, &resids, ckeys, &omitted);
        if g < 2 {
            return Err("vce(cluster) requires at least 2 clusters".to_string());
        }
        let scale = ((n.saturating_sub(1) as f64) / (n.saturating_sub(rank).max(1) as f64))
            * ((g as f64) / ((g - 1) as f64));
        let v = sandwich_matrix(&xtx_inv, &meat, scale);
        (v, Some(g))
    } else {
        (scale_mat(&xtx_inv, s2), None)
    };
    let ses = diag_sqrt(&vcov);

    let (r2_w, r2_b, r2_o) = r2_wbo(y, x, &coefs[..k], &groups);
    let slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
    let (chi2, df_m, p_val) = wald_zero_subset(&coefs, &vcov, &slopes);

    Ok(XtregOutput {
        model: "re",
        coefs,
        ses,
        vcov,
        omitted,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        t_con,
        df_m,
        df_r: 0,
        df_a: 0,
        df_u: 0,
        rank,
        r2: r2_o,
        r2_a: r2_o,
        r2_w,
        r2_b,
        r2_o,
        rmse: s2.sqrt(),
        f_stat: None,
        f_f: None,
        p_f: None,
        chi2: Some(chi2),
        p: Some(p_val),
        ll: None,
        ll_0: None,
        chi2_c: None,
        p_c: None,
        sigma_u,
        sigma_e,
        rho,
        corr: 0.0,
        se_sigma_u: None,
        se_sigma_e: None,
        se_rho: None,
        theta_quants,
        n_clust,
        hac_lag: None,
        chi2_mundlak: None,
        df_mundlak: None,
        p_mundlak: None,
        cre_mean_omitted: Vec::new(),
        apm_iters_y: 0,
        apm_iters_x: Vec::new(),
        apm_iters_u: 0,
        apm_converged: true,
        absorbed_levels: Vec::new(),
        panel_u: Vec::new(),
        absorbed_d: Vec::new(),
    })
}

// ---------------------------------------------------------------------------
// 1d. xtreg, cre (Mundlak correlated random effects)
// ---------------------------------------------------------------------------

pub fn fit_xtreg_cre_engine(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    use_sa: bool,
    cluster_keys: Option<&[PanelKey]>,
) -> Result<XtregOutput, String> {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, t_con) = group_size_stats(&groups);

    // Compute panel means of each covariate & detect time-invariant ones
    let mut xbar = vec![vec![0.0; k]; n];
    let mut is_ti = vec![true; k];
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let mut m = vec![0.0; k];
        for &i in g {
            for j in 0..k {
                m[j] += x[i][j];
            }
        }
        for j in 0..k {
            m[j] /= ti;
        }
        for &i in g {
            for j in 0..k {
                xbar[i][j] = m[j];
                if (x[i][j] - m[j]).abs() > 1e-12 {
                    is_ti[j] = false;
                }
            }
        }
    }

    // Build augmented design matrix: [x_it (0..k), xbar_i (k..2k)]
    let mut x_aug = vec![vec![0.0; 2 * k]; n];
    for i in 0..n {
        for j in 0..k {
            x_aug[i][j] = x[i][j];
            x_aug[i][k + j] = xbar[i][j];
        }
    }
    // Variance components from the base RE model (Stata `[XT] xtreg, cre`: same sigma_u, sigma_e as `xtreg, re`!)
    let (sigma_u2, sigma_e2) = estimate_re_variance_components(y, x, &groups, use_sa);
    let sigma_u = sigma_u2.sqrt();
    let sigma_e = sigma_e2.sqrt();
    let rho = if sigma_u2 + sigma_e2 > 0.0 {
        sigma_u2 / (sigma_u2 + sigma_e2)
    } else {
        0.0
    };

    let p = 2 * k + 1;
    let mut y_gls = vec![0.0; n];
    let mut x_gls = vec![vec![0.0; p]; n];
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let denom = ti * sigma_u2 + sigma_e2;
        let theta_i = if denom > 0.0 {
            1.0 - (sigma_e2 / denom).sqrt()
        } else {
            0.0
        };
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut xb = vec![0.0; k];
        for &i in g {
            for j in 0..k {
                xb[j] += x[i][j];
            }
        }
        for v in &mut xb {
            *v /= ti;
        }
        for &i in g {
            y_gls[i] = y[i] - theta_i * yb;
            for j in 0..k {
                x_gls[i][j] = x[i][j] - theta_i * xb[j];
                x_gls[i][k + 1 + j] = (1.0 - theta_i) * xb[j];
            }
            x_gls[i][k] = 1.0 - theta_i;
        }
    }

    let (coefs, xtx_inv, omitted, rank) = ols_with_omitted(&x_gls, &y_gls, None);
    let mut resids = vec![0.0; n];
    let mut rss = 0.0;
    for i in 0..n {
        let yh: f64 = x_gls[i].iter().zip(&coefs).map(|(a, b)| a * b).sum();
        let e = y_gls[i] - yh;
        resids[i] = e;
        rss += e * e;
    }
    let s2 = rss / (n.saturating_sub(rank).max(1) as f64);
    let (vcov, n_clust) = if let Some(ckeys) = cluster_keys {
        let (meat, g) = cluster_meat(&x_gls, &resids, ckeys, &omitted);
        if g < 2 {
            return Err("vce(cluster) requires at least 2 clusters".to_string());
        }
        let scale = ((n.saturating_sub(1) as f64) / (n.saturating_sub(rank).max(1) as f64))
            * ((g as f64) / ((g - 1) as f64));
        let v = sandwich_matrix(&xtx_inv, &meat, scale);
        (v, Some(g))
    } else {
        (scale_mat(&xtx_inv, s2), None)
    };
    let ses = diag_sqrt(&vcov);

    // Overall Wald test is H0: beta = 0 (first equation slopes)
    let xit_slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
    let (chi2, df_m, p_val) = wald_zero_subset(&coefs, &vcov, &xit_slopes);

    // Mundlak test is H0: gamma = 0 (second equation xt_means)
    let mean_slopes: Vec<usize> = ((k + 1)..(2 * k + 1)).filter(|&j| !omitted[j]).collect();
    let (chi2_m, df_mund, p_m) = wald_zero_subset(&coefs, &vcov, &mean_slopes);

    // R2 within, between, overall and corr(xit*b, xt_means*gamma)
    let beta = &coefs[..k];
    let gamma = &coefs[(k + 1)..(2 * k + 1)];
    let mut y_dm = vec![0.0; n];
    let mut xb_dm = vec![0.0; n];
    let mut y_b = Vec::with_capacity(n_g);
    let mut xbg_b = Vec::with_capacity(n_g);
    let mut xb_o = vec![0.0; n];
    let mut xit_vals = vec![0.0; n];
    let mut xtm_vals = vec![0.0; n];
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let m = &xbar[g[0]];
        let xbb: f64 = m.iter().zip(beta).map(|(a, b)| a * b).sum();
        let xmg: f64 = m.iter().zip(gamma).map(|(a, b)| a * b).sum();
        y_b.push(yb);
        xbg_b.push(xbb + xmg);
        for &i in g {
            let xit: f64 = x[i].iter().zip(beta).map(|(a, b)| a * b).sum();
            xit_vals[i] = xit;
            xtm_vals[i] = xmg;
            xb_o[i] = xit + xmg;
            y_dm[i] = y[i] - yb;
            xb_dm[i] = xit - xbb;
        }
    }
    let r2_w = corr_sq(&xb_dm, &y_dm);
    let r2_b = corr_sq(&xbg_b, &y_b);
    let r2_o = corr_sq(&xb_o, y);
    let corr = corr_signed(&xit_vals, &xtm_vals);
    let cre_mean_omitted: Vec<bool> = (0..k).map(|j| omitted[k + 1 + j] || is_ti[j]).collect();

    Ok(XtregOutput {
        model: "cre",
        coefs,
        ses,
        vcov,
        omitted,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        t_con,
        df_m,
        df_r: 0,
        df_a: 0,
        df_u: 0,
        rank,
        r2: r2_o,
        r2_a: r2_o,
        r2_w,
        r2_b,
        r2_o,
        rmse: s2.sqrt(),
        f_stat: None,
        f_f: None,
        p_f: None,
        chi2: Some(chi2),
        p: Some(p_val),
        ll: None,
        ll_0: None,
        chi2_c: None,
        p_c: None,
        sigma_u,
        sigma_e,
        rho,
        corr,
        se_sigma_u: None,
        se_sigma_e: None,
        se_rho: None,
        theta_quants: None,
        n_clust,
        hac_lag: None,
        chi2_mundlak: Some(chi2_m),
        df_mundlak: Some(df_mund),
        p_mundlak: Some(p_m),
        cre_mean_omitted,
        apm_iters_y: 0,
        apm_iters_x: Vec::new(),
        apm_iters_u: 0,
        apm_converged: true,
        absorbed_levels: Vec::new(),
        panel_u: Vec::new(),
        absorbed_d: Vec::new(),
    })
}

// ---------------------------------------------------------------------------
// 1e. xtreg, mle (exact Gaussian random-effects MLE)
// ---------------------------------------------------------------------------

pub fn fit_xtreg_mle_engine(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    noconstant: bool,
) -> Result<XtregOutput, String> {
    let k_full = x.first().map_or(0, Vec::len);
    // Screen collinear columns left-to-right.
    let x_scr: Vec<Vec<f64>> = x
        .iter()
        .map(|r| {
            let mut r = r.clone();
            if !noconstant {
                r.push(1.0);
            }
            r
        })
        .collect();
    let om_scr = if k_full > 0 && !x.is_empty() {
        ols_with_omitted(&x_scr, y, None).2
    } else {
        vec![false; k_full]
    };
    let om_x: Vec<bool> = (0..k_full).map(|j| om_scr.get(j).copied().unwrap_or(false)).collect();
    if !om_x.iter().any(|&o| o) {
        return fit_xtreg_mle_core(y, x, panel_keys, noconstant);
    }
    let act: Vec<usize> = (0..k_full).filter(|&j| !om_x[j]).collect();
    let x_act: Vec<Vec<f64>> = x.iter().map(|r| act.iter().map(|&j| r[j]).collect()).collect();
    let mut out = fit_xtreg_mle_core(y, &x_act, panel_keys, noconstant)?;
    let ka = act.len();
    let p_full = k_full + usize::from(!noconstant) + 2;
    // map from active output index -> full output index
    let mut map: Vec<usize> = act.clone();
    let tail = ka + usize::from(!noconstant) + 2;
    for t in ka..tail {
        map.push(k_full + (t - ka));
    }
    let mut coefs = vec![0.0; p_full];
    let mut ses = vec![0.0; p_full];
    let mut vcov = vec![vec![0.0; p_full]; p_full];
    let mut omitted = vec![false; p_full];
    omitted[..k_full].copy_from_slice(&om_x);
    for (a, &fa) in map.iter().enumerate() {
        coefs[fa] = out.coefs[a];
        ses[fa] = out.ses[a];
        for (b, &fb) in map.iter().enumerate() {
            vcov[fa][fb] = out.vcov[a][b];
        }
    }
    out.coefs = coefs;
    out.ses = ses;
    out.vcov = vcov;
    out.omitted = omitted;
    Ok(out)
}

fn fit_xtreg_mle_core(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    noconstant: bool,
) -> Result<XtregOutput, String> {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let p_b = k + usize::from(!noconstant);
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, t_con) = group_size_stats(&groups);

    // Initialize from RE GLS
    let (su0, se0) = match fit_xtreg_re_engine(y, x, panel_keys, false, None) {
        Ok(re0) => (re0.sigma_u.max(0.05), re0.sigma_e.max(0.05)),
        Err(_) => {
            let sd = sample_sd(y).max(0.05);
            ((0.5 * sd).max(0.05), sd)
        }
    };

    // Optimize over theta = [beta_0..beta_{k-1}, cons, ln_sigma_u, ln_sigma_e]
    // Using exact profile likelihood for speed on beta via iterated GLS + 2D optimization over (ln_su, ln_se),
    // then full numerical OIM Hessian at the optimum so SEs for /sigma_u, /sigma_e, rho match Stata exactly!
    let log_lik = |theta: &[f64]| -> f64 {
        let su = theta[p_b].exp();
        let se = theta[p_b + 1].exp();
        let su2 = su * su;
        let se2 = se * se;
        if !su2.is_finite() || !se2.is_finite() || se2 <= 1e-24 {
            return f64::NEG_INFINITY;
        }
        let cons = if noconstant { 0.0 } else { theta[k] };
        let mut ll = 0.0;
        let ln2pi_se2 = (2.0 * std::f64::consts::PI * se2).ln();
        for (_, g) in &groups {
            let ti = g.len() as f64;
            let mut sum_e = 0.0;
            let mut sum_e2 = 0.0;
            for &i in g {
                let mut xb = cons;
                let row = &x[i];
                for j in 0..k {
                    xb += row[j] * theta[j];
                }
                let e = y[i] - xb;
                sum_e += e;
                sum_e2 += e * e;
            }
            let denom = ti * su2 + se2;
            let q = (sum_e2 - (su2 / denom) * sum_e * sum_e) / se2;
            ll -= 0.5 * (q + (ti * su2 / se2 + 1.0).ln() + ti * ln2pi_se2);
        }
        ll
    };

    // Fast alternating profile optimization: given (su2, se2), beta is exact GLS
    let gls_beta = |su2: f64, se2: f64| -> Vec<f64> {
        let mut yg = vec![0.0; n];
        let mut xg = vec![vec![0.0; p_b]; n];
        for (_, g) in &groups {
            let ti = g.len() as f64;
            let th = 1.0 - (se2 / (ti * su2 + se2)).sqrt();
            let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
            let mut xb = vec![0.0; k];
            for &i in g {
                for j in 0..k {
                    xb[j] += x[i][j];
                }
            }
            for v in &mut xb {
                *v /= ti;
            }
            for &i in g {
                yg[i] = y[i] - th * yb;
                for j in 0..k {
                    xg[i][j] = x[i][j] - th * xb[j];
                }
                if !noconstant {
                    xg[i][k] = 1.0 - th;
                }
            }
        }
        let (b, _, _, _) = ols_with_omitted(&xg, &yg, None);
        b
    };

    let prof_ll = |v: &[f64]| -> f64 {
        let lsu = v[0].clamp(-12.0, 12.0);
        let lse = v[1].clamp(-12.0, 12.0);
        let b = gls_beta(lsu.exp().powi(2), lse.exp().powi(2));
        let mut th = b;
        th.push(lsu);
        th.push(lse);
        log_lik(&th)
    };
    let (v_opt, _, _) = maximize_bfgs(&prof_ll, &[su0.ln(), se0.ln()], 80, 1e-10);
    let mut theta_hat = gls_beta(v_opt[0].exp().powi(2), v_opt[1].exp().powi(2));
    theta_hat.push(v_opt[0]);
    theta_hat.push(v_opt[1]);
    let ll = log_lik(&theta_hat);

    // Null model: intercept only
    let y_mean = y.iter().sum::<f64>() / (n as f64);
    let se_null0 = sample_sd(y).max(0.05);
    let prof_ll0 = |v: &[f64]| -> f64 {
        let lsu = v[0].clamp(-12.0, 12.0);
        let lse = v[1].clamp(-12.0, 12.0);
        let su2 = lsu.exp().powi(2);
        let se2 = lse.exp().powi(2);
        let mut num = 0.0;
        let mut den = 0.0;
        for (_, g) in &groups {
            let ti = g.len() as f64;
            let w = 1.0 / (ti * su2 + se2);
            let sy: f64 = g.iter().map(|&i| y[i]).sum();
            num += w * sy;
            den += w * ti;
        }
        let c0 = if noconstant {
            0.0
        } else if den > 0.0 {
            num / den
        } else {
            y_mean
        };
        let mut l0 = 0.0;
        let ln2pi_se2 = (2.0 * std::f64::consts::PI * se2).ln();
        for (_, g) in &groups {
            let ti = g.len() as f64;
            let mut se1 = 0.0;
            let mut se2s = 0.0;
            for &i in g {
                let e = y[i] - c0;
                se1 += e;
                se2s += e * e;
            }
            let d = ti * su2 + se2;
            let q = (se2s - (su2 / d) * se1 * se1) / se2;
            l0 -= 0.5 * (q + (ti * su2 / se2 + 1.0).ln() + ti * ln2pi_se2);
        }
        l0
    };
    let (_, ll_0, _) = maximize_bfgs(&prof_ll0, &[(0.5 * se_null0).ln(), se_null0.ln()], 60, 1e-9);

    // Pooled OLS log-likelihood for LR test of sigma_u = 0
    let mut x_pool = Vec::with_capacity(n);
    for row in x {
        let mut r = row.clone();
        if !noconstant {
            r.push(1.0);
        }
        x_pool.push(r);
    }
    let (b_pool, _, _, _) = ols_with_omitted(&x_pool, y, None);
    let rss_pool: f64 = (0..n)
        .map(|i| {
            let yh: f64 = x_pool[i].iter().zip(&b_pool).map(|(a, b)| a * b).sum();
            (y[i] - yh).powi(2)
        })
        .sum();
    let s2_pool = rss_pool / (n as f64);
    let ll_pool = -0.5 * (n as f64) * ((2.0 * std::f64::consts::PI * s2_pool).ln() + 1.0);
    let chibar2 = (2.0 * (ll - ll_pool)).max(0.0);
    let p_c = if chibar2 > 0.0 {
        0.5 * chi2_sf(chibar2, 1.0)
    } else {
        1.0
    };

    // Full OIM covariance on theta_hat = [beta, (cons,) ln_su, ln_se]
    let vcov_all = oim_vcov(&log_lik, &theta_hat);
    let su = theta_hat[p_b].exp();
    let se = theta_hat[p_b + 1].exp();
    let su2 = su * su;
    let se2 = se * se;
    let rho = su2 / (su2 + se2);

    // Delta method for SE(sigma_u), SE(sigma_e), SE(rho)
    let se_su = if vcov_all[p_b][p_b] > 0.0 {
        Some(su * vcov_all[p_b][p_b].sqrt())
    } else {
        None
    };
    let se_se = if vcov_all[p_b + 1][p_b + 1] > 0.0 {
        Some(se * vcov_all[p_b + 1][p_b + 1].sqrt())
    } else {
        None
    };
    let dr_dlsu = 2.0 * rho * (1.0 - rho);
    let dr_dlse = -2.0 * rho * (1.0 - rho);
    let var_rho = dr_dlsu * dr_dlsu * vcov_all[p_b][p_b]
        + 2.0 * dr_dlsu * dr_dlse * vcov_all[p_b][p_b + 1]
        + dr_dlse * dr_dlse * vcov_all[p_b + 1][p_b + 1];
    let se_rho = if var_rho > 0.0 {
        Some(var_rho.sqrt())
    } else {
        None
    };

    let p_out = p_b + 2;
    let mut vcov = vec![vec![0.0; p_out]; p_out];
    for a in 0..p_b {
        for b in 0..p_b {
            vcov[a][b] = vcov_all[a][b];
        }
        vcov[a][p_b] = vcov_all[a][p_b] * su;
        vcov[p_b][a] = vcov[a][p_b];
        vcov[a][p_b + 1] = vcov_all[a][p_b + 1] * se;
        vcov[p_b + 1][a] = vcov[a][p_b + 1];
    }
    vcov[p_b][p_b] = vcov_all[p_b][p_b] * su * su;
    vcov[p_b + 1][p_b + 1] = vcov_all[p_b + 1][p_b + 1] * se * se;
    vcov[p_b][p_b + 1] = vcov_all[p_b][p_b + 1] * su * se;
    vcov[p_b + 1][p_b] = vcov[p_b][p_b + 1];
    let ses = diag_sqrt(&vcov);
    let mut coefs = theta_hat[..p_b].to_vec();
    coefs.push(su);
    coefs.push(se);
    let omitted = vec![false; p_out];
    let (r2_w, r2_b, r2_o) = r2_wbo(y, x, &coefs[..k], &groups);
    let lr_chi2 = (2.0 * (ll - ll_0)).max(0.0);
    let lr_p = chi2_sf(lr_chi2, k as f64);

    Ok(XtregOutput {
        model: "ml",
        coefs,
        ses,
        vcov,
        omitted,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        t_con,
        df_m: k,
        df_r: 0,
        df_a: 0,
        df_u: 0,
        rank: p_out,
        r2: r2_o,
        r2_a: r2_o,
        r2_w,
        r2_b,
        r2_o,
        rmse: se,
        f_stat: None,
        f_f: None,
        p_f: None,
        chi2: Some(lr_chi2),
        p: Some(lr_p),
        ll: Some(ll),
        ll_0: Some(ll_0),
        chi2_c: Some(chibar2),
        p_c: Some(p_c),
        sigma_u: su,
        sigma_e: se,
        rho,
        corr: 0.0,
        se_sigma_u: se_su,
        se_sigma_e: se_se,
        se_rho,
        theta_quants: None,
        n_clust: None,
        hac_lag: None,
        chi2_mundlak: None,
        df_mundlak: None,
        p_mundlak: None,
        cre_mean_omitted: Vec::new(),
        apm_iters_y: 0,
        apm_iters_x: Vec::new(),
        apm_iters_u: 0,
        apm_converged: true,
        absorbed_levels: Vec::new(),
        panel_u: Vec::new(),
        absorbed_d: Vec::new(),
    })
}

/// Breusch–Pagan / Baltagi–Li (1990) LM test for random effects (`xttest0`).
/// Returns `(var_y, lm, p_val)`.
pub fn compute_xttest0(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
) -> (f64, f64, f64) {
    let n = y.len();
    let groups = group_indices(panel_keys);
    let y_mean = y.iter().sum::<f64>() / (n as f64);
    let var_y = y.iter().map(|&v| (v - y_mean).powi(2)).sum::<f64>() / ((n.saturating_sub(1)) as f64);

    // Fit pooled OLS with intercept
    let mut x_pool = Vec::with_capacity(n);
    for row in x {
        let mut r = row.clone();
        r.push(1.0);
        x_pool.push(r);
    }
    let (beta, _, _, _) = ols_with_omitted(&x_pool, y, None);
    let res: Vec<f64> = (0..n)
        .map(|i| {
            let yh: f64 = x_pool[i].iter().zip(&beta).map(|(a, b)| a * b).sum();
            y[i] - yh
        })
        .collect();
    let sum_e2: f64 = res.iter().map(|&e| e * e).sum();
    let mut sum_s2 = 0.0;
    let mut sum_ti2 = 0.0;
    for (_, g) in &groups {
        let s: f64 = g.iter().map(|&i| res[i]).sum();
        sum_s2 += s * s;
        let ti = g.len() as f64;
        sum_ti2 += ti * ti;
    }
    let nf = n as f64;
    let denom = sum_ti2 - nf;
    if sum_e2 <= 0.0 || denom <= 0.0 {
        return (var_y, 0.0, 1.0);
    }
    let a1 = 1.0 - sum_s2 / sum_e2;
    let lm = (nf * nf / 2.0) * (a1 * a1 / denom);
    // Under H0: sigma_u^2 = 0, if sum_s2 <= sum_e2 then LM = 0 (boundary)
    let (lm_out, p_out) = if a1 >= 0.0 {
        (0.0, 1.0)
    } else {
        (lm, 0.5 * chi2_sf(lm, 1.0))
    };
    (var_y, lm_out, p_out)
}

// ---------------------------------------------------------------------------
// 2. xtregar (Baltagi–Wu 1999 unequally-spaced AR(1) FE & RE)
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtregarOutput {
    pub model: &'static str, // "fe" or "re"
    pub rhotype: String,
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub omitted: Vec<bool>,
    pub n_obs: usize,
    pub n_g: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub t_con: bool,
    pub df_m: usize,
    pub df_r: usize,
    pub df_a: usize,
    pub r2_w: f64,
    pub r2_b: f64,
    pub r2_o: f64,
    pub f_stat: Option<f64>,
    pub f_f: Option<f64>,
    pub p_f: Option<f64>,
    pub chi2: Option<f64>,
    pub p: f64,
    pub corr: f64,
    pub rho_ar: f64,
    pub sigma_u: f64,
    pub sigma_e: f64,
    pub rho_fov: f64,
    pub thta_min: f64,
    pub thta_max: f64,
    pub d1: Option<f64>,
    pub lbi: Option<f64>,
    pub est_rows: Vec<usize>, // indices into input arrays included in estimation sample
}

fn estimate_ar1_rho_within(
    res: &[f64],
    groups: &[(PanelKey, Vec<usize>)],
    time_steps: &[f64],
    rhotype: &str,
    delta: f64,
    k_ar: usize,
) -> f64 {
    let is_adj = |i1: usize, i2: usize| -> bool {
        ((time_steps[i2] - time_steps[i1]) / delta - 1.0).abs() < 1e-6
    };
    let mut num = 0.0;
    let mut den_all = 0.0;
    let mut den_lag = 0.0;
    let mut den_lead = 0.0;
    let mut dw_num = 0.0;
    let mut n_pairs = 0usize;
    let mut n_obs_used = 0usize;
    for (_, g) in groups {
        for &i in g {
            den_all += res[i] * res[i];
            n_obs_used += 1;
        }
        for w in g.windows(2) {
            if is_adj(w[0], w[1]) {
                num += res[w[0]] * res[w[1]];
                den_lag += res[w[0]] * res[w[0]];
                den_lead += res[w[1]] * res[w[1]];
                dw_num += (res[w[1]] - res[w[0]]).powi(2);
                n_pairs += 1;
            }
        }
    }
    let _ = n_obs_used;
    let rho = match rhotype {
        "dw" => {
            if den_all > 0.0 {
                let d1 = dw_num / den_all;
                1.0 - 0.5 * d1
            } else {
                0.0
            }
        }
        "tscorr" => {
            if den_all > 0.0 { num / den_all } else { 0.0 }
        }
        "freg" => {
            if den_lead > 0.0 { num / den_lead } else { 0.0 }
        }
        "theil" => {
            let r_ts = if den_all > 0.0 { num / den_all } else { 0.0 };
            let n_used = n_obs_used as f64;
            if n_used > 0.0 {
                r_ts * ((n_used - k_ar as f64).max(0.0) / n_used)
            } else {
                0.0
            }
        }
        "nagar" => {
            if den_all > 0.0 {
                let rho_dw = 1.0 - 0.5 * (dw_num / den_all);
                let n_used = n_obs_used as f64;
                if n_used > k_ar as f64 {
                    let n2 = n_used * n_used;
                    let k2 = (k_ar as f64) * (k_ar as f64);
                    (rho_dw * n2 + k2) / (n2 - k2)
                } else {
                    rho_dw
                }
            } else {
                0.0
            }
        }
        "onestep" => {
            if den_all > 0.0 && n_pairs > 0 {
                ((n_obs_used as f64) * num) / ((n_pairs as f64) * den_all)
            } else {
                0.0
            }
        }
        _ => {
            // "regress"
            if den_lag > 0.0 { num / den_lag } else { 0.0 }
        }
    };
    rho.clamp(-0.9999, 0.9999)
}

fn baltagi_wu_stats(
    res: &[f64],
    groups: &[(PanelKey, Vec<usize>)],
    time_steps: &[f64],
    delta: f64,
) -> (f64, f64) {
    let is_adj = |i1: usize, i2: usize| -> bool {
        ((time_steps[i2] - time_steps[i1]) / delta - 1.0).abs() < 1e-6
    };
    let mut denom = 0.0;
    let mut num_d1 = 0.0;
    let mut num_d2 = 0.0;
    let mut num_d3 = 0.0;
    let mut num_d4 = 0.0;
    for (_, g) in groups {
        if g.is_empty() {
            continue;
        }
        for &i in g {
            denom += res[i] * res[i];
        }
        num_d3 += res[g[0]] * res[g[0]];
        num_d4 += res[g[g.len() - 1]] * res[g[g.len() - 1]];
        for w in g.windows(2) {
            if is_adj(w[0], w[1]) {
                num_d1 += (res[w[1]] - res[w[0]]).powi(2);
            } else {
                num_d1 += res[w[1]] * res[w[1]];
                num_d2 += res[w[0]] * res[w[0]];
            }
        }
    }
    if denom <= 0.0 {
        return (0.0, 0.0);
    }
    let d1 = num_d1 / denom;
    let lbi = (num_d1 + num_d2 + num_d3 + num_d4) / denom;
    (d1, lbi)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtregar_engine(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    time_vals: &[f64],
    delta: f64,
    is_fe: bool,
    rhotype: &str,
    rhof: Option<f64>,
    compute_lbi: bool,
    twostep: bool,
) -> Result<XtregarOutput, String> {
    let n = y.len();
    let k = x.first().map_or(0, Vec::len);
    let p = k + 1;
    let mut groups = group_indices(panel_keys);
    for (_, g) in &mut groups {
        g.sort_by(|&a, &b| time_vals[a].total_cmp(&time_vals[b]));
    }

    // Step 1: within regression on full sample to estimate rho_ar and LBI/DW stats
    let mut y_dm = vec![0.0; n];
    let mut x_dm = vec![vec![0.0; k]; n];
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut xb = vec![0.0; k];
        for &i in g {
            for j in 0..k {
                xb[j] += x[i][j];
            }
        }
        for v in &mut xb {
            *v /= ti;
        }
        for &i in g {
            y_dm[i] = y[i] - yb;
            for j in 0..k {
                x_dm[i][j] = x[i][j] - xb[j];
            }
        }
    }
    let (beta_w, _, _, _) = ols_with_omitted(&x_dm, &y_dm, None);
    let res_w: Vec<f64> = (0..n)
        .map(|i| y_dm[i] - x_dm[i].iter().zip(&beta_w).map(|(a, b)| a * b).sum::<f64>())
        .collect();
    let rho_ar = if let Some(rf) = rhof {
        rf
    } else if twostep {
        estimate_ar1_rho_within(&res_w, &groups, time_vals, rhotype, delta, k + 1)
    } else {
        // Iterate Prais–Winsten on demeaned (y_dm, x_dm) until rho converges.
        let mut r_cur = 0.0_f64;
        for _ in 0..500 {
            let s = (1.0 - r_cur * r_cur).max(1e-12).sqrt();
            let mut yt = vec![0.0; n];
            let mut xt = vec![vec![0.0; k]; n];
            for (_, g) in &groups {
                if g.is_empty() {
                    continue;
                }
                let i0 = g[0];
                yt[i0] = s * y_dm[i0];
                for j in 0..k {
                    xt[i0][j] = s * x_dm[i0][j];
                }
                for w in g.windows(2) {
                    let prev = w[0];
                    let cur = w[1];
                    let gap = ((time_vals[cur] - time_vals[prev]) / delta).round().max(1.0);
                    if gap > 1.0 + 1e-6 {
                        yt[cur] = s * y_dm[cur];
                        for j in 0..k {
                            xt[cur][j] = s * x_dm[cur][j];
                        }
                    } else {
                        let rg = r_cur.powf(gap);
                        yt[cur] = y_dm[cur] - rg * y_dm[prev];
                        for j in 0..k {
                            xt[cur][j] = x_dm[cur][j] - rg * x_dm[prev][j];
                        }
                    }
                }
            }
            let (b_pw, _, _, _) = ols_with_omitted(&xt, &yt, None);
            let e_pw: Vec<f64> = (0..n)
                .map(|i| y_dm[i] - x_dm[i].iter().zip(&b_pw).map(|(a, b)| a * b).sum::<f64>())
                .collect();
            let r_new = estimate_ar1_rho_within(&e_pw, &groups, time_vals, rhotype, delta, k + 1);
            if (r_new - r_cur).abs() < 1e-10 {
                r_cur = r_new;
                break;
            }
            r_cur = r_new;
        }
        r_cur
    };
    let (d1, lbi) = if compute_lbi {
        let s = baltagi_wu_stats(&res_w, &groups, time_vals, delta);
        (Some(s.0), Some(s.1))
    } else {
        (None, None)
    };

    // Step 2: Baltagi–Wu C_i(rho) AR(1) transform
    let r2_ar = rho_ar * rho_ar;
    let s1mr2 = (1.0 - r2_ar).max(1e-12).sqrt();
    let mut y_star = vec![0.0; n];
    let mut x_star = vec![vec![0.0; k]; n];
    let mut g_wt = vec![0.0; n];
    let mut c_star = vec![0.0; n];
    for (_, g) in &groups {
        if g.is_empty() {
            continue;
        }
        let i0 = g[0];
        y_star[i0] = s1mr2 * y[i0];
        for j in 0..k {
            x_star[i0][j] = s1mr2 * x[i0][j];
        }
        g_wt[i0] = 1.0;
        c_star[i0] = s1mr2;
        for w in g.windows(2) {
            let prev = w[0];
            let cur = w[1];
            let gap = ((time_vals[cur] - time_vals[prev]) / delta).round().max(1.0);
            let rg = rho_ar.powf(gap);
            let denom = (1.0 - rg * rg).max(1e-12).sqrt();
            let scale_cur = s1mr2 / denom;
            y_star[cur] = scale_cur * (y[cur] - rg * y[prev]);
            for j in 0..k {
                x_star[cur][j] = scale_cur * (x[cur][j] - rg * x[prev][j]);
            }
            g_wt[cur] = (1.0 - rg) / denom;
            c_star[cur] = scale_cur * (1.0 - rg);
        }
    }

    if is_fe {
        // Drop first observation of each panel; within-transform remaining rows
        let mut est_rows = Vec::new();
        let mut fe_groups: Vec<(PanelKey, Vec<usize>)> = Vec::new();
        for (pk, g) in &groups {
            if g.len() < 2 {
                continue;
            }
            let start = est_rows.len();
            for &i in &g[1..] {
                est_rows.push(i);
            }
            fe_groups.push((pk.clone(), (start..est_rows.len()).collect()));
        }
        let n_fe = est_rows.len();
        let n_g = fe_groups.len();
        let mut gmin = usize::MAX;
        let mut gmax = 0usize;
        for (_, g) in &fe_groups {
            gmin = gmin.min(g.len());
            gmax = gmax.max(g.len());
        }
        let gavg = n_fe as f64 / (n_g as f64);

        // Within transform on (y_star, x_star, c_star) for j > 1
        // Note: Stata's xtregar, fe transforms with intercept mean = 1/(1-rho) scaling -> equivalently
        // demeaning y_star, x_star, then recovering cons using original grand means or `c_star`.
        let mut ys_grand = 0.0;
        let mut xs_grand = vec![0.0; k];
        let mut y_orig_fe = Vec::with_capacity(n_fe);
        let mut x_orig_fe = Vec::with_capacity(n_fe);
        for &r in &est_rows {
            ys_grand += y_star[r];
            for j in 0..k {
                xs_grand[j] += x_star[r][j];
            }
            y_orig_fe.push(y[r]);
            x_orig_fe.push(x[r].clone());
        }
        ys_grand /= n_fe as f64;
        for v in &mut xs_grand {
            *v /= n_fe as f64;
        }
        let mut y_t = vec![0.0; n_fe];
        let mut x_t = vec![vec![0.0; p]; n_fe];
        let mut y_t_dm = vec![0.0; n_fe];
        let mut x_t_dm = vec![vec![0.0; k]; n_fe];
        for (_, g) in &fe_groups {
            let ti = g.len() as f64;
            let yb = g.iter().map(|&idx| y_star[est_rows[idx]]).sum::<f64>() / ti;
            let mut xb = vec![0.0; k];
            for &idx in g {
                for j in 0..k {
                    xb[j] += x_star[est_rows[idx]][j];
                }
            }
            for v in &mut xb {
                *v /= ti;
            }
            for &idx in g {
                let r = est_rows[idx];
                y_t_dm[idx] = y_star[r] - yb;
                y_t[idx] = y_t_dm[idx] + ys_grand;
                for j in 0..k {
                    x_t_dm[idx][j] = x_star[r][j] - xb[j];
                    x_t[idx][j] = x_t_dm[idx][j] + xs_grand[j];
                }
                x_t[idx][k] = 1.0;
            }
        }
        let (beta_s, xtx_inv_s, om_s, rank_s) = ols_with_omitted(&x_t_dm, &y_t_dm, None);
        let mut coefs = vec![0.0; p];
        let mut omitted = vec![false; p];
        coefs[..k].copy_from_slice(&beta_s[..k]);
        omitted[..k].copy_from_slice(&om_s[..k]);
        let mut cons_star = ys_grand;
        for j in 0..k {
            cons_star -= xs_grand[j] * coefs[j];
        }
        // Recover original-level intercept: cons = cons_star / (1 - rho_ar)
        // Wait: check if Stata divides by (1 - rho_ar) for cons in xtregar, fe!
        // For balanced consecutive data (gap=1), c_star = 1 - rho_ar -> yes!
        // Actually Stata computes `y_breve = y_star - y_star_i + y_star_bar`, regresses on `x_breve` + `1`,
        // then reports `_cons = a_hat / (1 - rho_ar)`! Let's check exact Ex 1 value!
        let one_m_rho = (1.0 - rho_ar).max(1e-12);
        let cons = cons_star / one_m_rho;
        coefs[k] = cons;

        let df_a = n_g.saturating_sub(1);
        let rank = rank_s + 1;
        let df_r = n_fe.saturating_sub(df_a + rank);
        let mut rss = 0.0;
        let mut tss_w = 0.0;
        for i in 0..n_fe {
            let yh: f64 = x_t_dm[i].iter().zip(&beta_s).map(|(a, b)| a * b).sum();
            let e = y_t_dm[i] - yh;
            rss += e * e;
            tss_w += y_t_dm[i] * y_t_dm[i];
        }
        let s2 = rss / (df_r.max(1) as f64);
        let sigma_e = s2.sqrt();

        // Build full covariance matrix including scaled intercept
        let mut vcov = vec![vec![0.0; p]; p];
        for a in 0..k {
            for b in 0..k {
                vcov[a][b] = xtx_inv_s[a][b] * s2;
            }
        }
        let mut vx = vec![0.0; k];
        for a in 0..k {
            for b in 0..k {
                vx[a] += xtx_inv_s[a][b] * xs_grand[b];
            }
            vcov[a][k] = -vx[a] * s2;
            vcov[k][a] = vcov[a][k];
        }
        let qx: f64 = (0..k).map(|a| xs_grand[a] * vx[a]).sum();
        vcov[k][k] = (1.0 / (n_fe as f64) + qx) * s2;
        let ses = diag_sqrt(&vcov);

        let r2_w = if tss_w > 0.0 {
            (1.0 - rss / tss_w).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (_, r2_b, r2_o) = r2_wbo(&y_orig_fe, &x_orig_fe, &coefs[..k], &fe_groups);
        let (_, sigma_u, corr) = panel_u_stats(&y_orig_fe, &x_orig_fe, &coefs[..k], cons, &fe_groups);
        let rho_fov = if sigma_u * sigma_u + sigma_e * sigma_e > 0.0 {
            (sigma_u * sigma_u) / (sigma_u * sigma_u + sigma_e * sigma_e)
        } else {
            0.0
        };
        let f_stat = if rank_s > 0 && rss > 0.0 {
            Some(((tss_w - rss) / (rank_s as f64)) / s2)
        } else {
            None
        };
        let p_val = f_stat.map_or(f64::NAN, |f| f_sf(f, rank_s as f64, df_r as f64));

        // F test that all u_i = 0 on the AR(1)-transformed sample
        let mut x_pool_s = Vec::with_capacity(n_fe);
        let y_pool_s: Vec<f64> = est_rows.iter().map(|&r| y_star[r]).collect();
        for &r in &est_rows {
            let mut row = x_star[r].clone();
            row.push(c_star[r]);
            x_pool_s.push(row);
        }
        let (bp, _, _, _) = ols_with_omitted(&x_pool_s, &y_pool_s, None);
        let rss_p: f64 = (0..n_fe)
            .map(|i| {
                let yh: f64 = x_pool_s[i].iter().zip(&bp).map(|(a, b)| a * b).sum();
                (y_pool_s[i] - yh).powi(2)
            })
            .sum();
        let f_f = if df_a > 0 && rss > 0.0 {
            (((rss_p - rss) / (df_a as f64)) / s2).max(0.0)
        } else {
            0.0
        };
        let p_f = f_sf(f_f, df_a as f64, df_r as f64);

        Ok(XtregarOutput {
            model: "fe",
            rhotype: rhotype.to_string(),
            coefs,
            ses,
            vcov,
            omitted,
            n_obs: n_fe,
            n_g,
            g_min: gmin,
            g_avg: gavg,
            g_max: gmax,
            t_con: gmin == gmax,
            df_m: rank_s,
            df_r,
            df_a,
            r2_w,
            r2_b,
            r2_o,
            f_stat,
            f_f: Some(f_f),
            p_f: Some(p_f),
            chi2: None,
            p: p_val,
            corr,
            rho_ar,
            sigma_u,
            sigma_e,
            rho_fov,
            thta_min: 0.0,
            thta_max: 0.0,
            d1,
            lbi,
            est_rows,
        })
    } else {
        // Baltagi–Wu (1999) RE GLS estimator (retains first obs of each panel!)
        let (n_g, gmin, gavg, gmax, t_con) = group_size_stats(&groups);
        let mut x_s_full = Vec::with_capacity(n);
        for i in 0..n {
            let mut row = x_star[i].clone();
            row.push(c_star[i]);
            x_s_full.push(row);
        }
        let (b_ols, _, _, _) = ols_with_omitted(&x_s_full, &y_star, None);
        let mu_star: Vec<f64> = (0..n)
            .map(|i| y_star[i] - x_s_full[i].iter().zip(&b_ols).map(|(a, b)| a * b).sum::<f64>())
            .collect();

        let mut sum_mu2 = 0.0;
        let mut sum_proj = 0.0;
        let mut sum_gg = 0.0;
        let mut sum_ni_m1 = 0.0;
        for (_, g) in &groups {
            let mut gg = 0.0;
            let mut mg = 0.0;
            let mut mm = 0.0;
            for &i in g {
                gg += c_star[i] * c_star[i];
                mg += mu_star[i] * c_star[i];
                mm += mu_star[i] * mu_star[i];
            }
            sum_mu2 += mm;
            if gg > 0.0 {
                sum_proj += (mg * mg) / gg;
            }
            sum_gg += gg;
            sum_ni_m1 += g.len().saturating_sub(1) as f64;
        }
        let sigma_e2 = ((sum_mu2 - sum_proj) / sum_ni_m1.max(1.0)).max(0.0);
        let sigma_u2 = ((sum_proj - (n_g as f64) * sigma_e2) / sum_gg.max(1.0)).max(0.0);
        let sigma_e = sigma_e2.sqrt();
        let sigma_u = sigma_u2.sqrt();
        let rho_fov = if sigma_u2 + sigma_e2 > 0.0 {
            sigma_u2 / (sigma_u2 + sigma_e2)
        } else {
            0.0
        };

        let mut y_ss = vec![0.0; n];
        let mut x_ss = vec![vec![0.0; p]; n];
        let mut thta_min = f64::INFINITY;
        let mut thta_max = f64::NEG_INFINITY;
        for (_, g) in &groups {
            let mut gg = 0.0;
            let mut gy = 0.0;
            let mut gx = vec![0.0; p];
            for &i in g {
                let gi = c_star[i];
                gg += gi * gi;
                gy += gi * y_star[i];
                for j in 0..p {
                    gx[j] += gi * x_s_full[i][j];
                }
            }
            let omega2 = gg * sigma_u2 + sigma_e2;
            let theta_i = if omega2 > 0.0 {
                1.0 - sigma_e / omega2.sqrt()
            } else {
                0.0
            };
            thta_min = thta_min.min(theta_i);
            thta_max = thta_max.max(theta_i);
            let inv_gg = if gg > 0.0 { 1.0 / gg } else { 0.0 };
            for &i in g {
                let fac = theta_i * c_star[i] * inv_gg;
                y_ss[i] = y_star[i] - fac * gy;
                for j in 0..p {
                    x_ss[i][j] = x_s_full[i][j] - fac * gx[j];
                }
            }
        }
        let (coefs, xtx_inv, omitted, rank) = ols_with_omitted(&x_ss, &y_ss, None);
        let rss: f64 = (0..n)
            .map(|i| {
                let yh: f64 = x_ss[i].iter().zip(&coefs).map(|(a, b)| a * b).sum();
                (y_ss[i] - yh).powi(2)
            })
            .sum();
        let s2 = rss / (n.saturating_sub(rank).max(1) as f64);
        let vcov = scale_mat(&xtx_inv, s2);
        let ses = diag_sqrt(&vcov);
        let (r2_w, r2_b, r2_o) = r2_wbo(y, x, &coefs[..k], &groups);
        let slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
        let (chi2, _, p_val) = wald_zero_subset(&coefs, &vcov, &slopes);
        let df_m = rank;

        Ok(XtregarOutput {
            model: "re",
            rhotype: rhotype.to_string(),
            coefs,
            ses,
            vcov,
            omitted,
            n_obs: n,
            n_g,
            g_min: gmin,
            g_avg: gavg,
            g_max: gmax,
            t_con,
            df_m,
            df_r: 0,
            df_a: 0,
            r2_w,
            r2_b,
            r2_o,
            f_stat: None,
            f_f: None,
            p_f: None,
            chi2: Some(chi2),
            p: p_val,
            corr: 0.0,
            rho_ar,
            sigma_u,
            sigma_e,
            rho_fov,
            thta_min,
            thta_max,
            d1,
            lbi,
            est_rows: (0..n).collect(),
        })
    }
}

// ---------------------------------------------------------------------------
// 3. xtgls (iid/het/corr × ind/ar1/psar1/unstructured, igls, nmk)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XtglsPanelsMode {
    Iid,
    Heteroskedastic,
    Correlated,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XtglsCorrMode {
    Independent,
    Ar1,
    Psar1,
    Unstructured,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtglsOutput {
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub n_obs: usize,
    pub n_g: usize,
    pub n_t: usize,
    pub g_min: usize,
    pub g_max: usize,
    pub balanced: bool,
    pub n_cv: usize,
    pub n_cr: usize,
    pub n_cf: usize,
    pub df_m: usize,
    pub chi2: f64,
    pub p: f64,
    pub ll: Option<f64>,
    pub rho: Option<f64>,
    pub rhos: Vec<f64>,
    pub sigma: Vec<Vec<f64>>,
    pub sigma_u: Option<Vec<Vec<f64>>>,
    pub iter_tols: Vec<f64>,
}

fn estimate_panel_rho_ar1(res: &[f64], rhotype: &str, k_par: usize) -> f64 {
    let m = res.len();
    if m < 2 {
        return 0.0;
    }
    let num: f64 = (1..m).map(|t| res[t] * res[t - 1]).sum();
    let den_lag: f64 = (0..(m - 1)).map(|t| res[t] * res[t]).sum();
    let den_all: f64 = res.iter().map(|r| r * r).sum();
    let den_lead: f64 = (1..m).map(|t| res[t] * res[t]).sum();
    let dw_num: f64 = (1..m).map(|t| (res[t] - res[t - 1]).powi(2)).sum();
    match rhotype {
        "tscorr" => if den_all > 0.0 { num / den_all } else { 0.0 },
        "freg" => if den_lead > 0.0 { num / den_lead } else { 0.0 },
        "dw" => if den_all > 0.0 { 1.0 - 0.5 * (dw_num / den_all) } else { 0.0 },
        "theil" => {
            if den_all > 0.0 {
                (num / den_all) * ((m.saturating_sub(k_par)) as f64 / m as f64)
            } else {
                0.0
            }
        }
        "nagar" => {
            if den_all > 0.0 {
                let rho_dw = 1.0 - 0.5 * (dw_num / den_all);
                if m > k_par {
                    let mf = m as f64;
                    let kf = k_par as f64;
                    (rho_dw * mf * mf + kf * kf) / (mf * mf - kf * kf)
                } else {
                    rho_dw
                }
            } else {
                0.0
            }
        }
        _ => if den_lag > 0.0 { num / den_lag } else { 0.0 },
    }
}

fn ar1_prais_transform_gls(y: &[f64], x: &[Vec<f64>], rho: f64) -> (Vec<f64>, Vec<Vec<f64>>, bool) {
    let m = y.len();
    let p = x.first().map_or(0, Vec::len);
    let mut yt = vec![0.0; m];
    let mut xt = vec![vec![0.0; p]; m];
    if m == 0 {
        return (yt, xt, false);
    }
    let dropped = rho.abs() >= 1.0;
    if !dropped {
        let s = (1.0 - rho * rho).sqrt();
        yt[0] = s * y[0];
        for j in 0..p {
            xt[0][j] = s * x[0][j];
        }
    }
    for t in 1..m {
        yt[t] = y[t] - rho * y[t - 1];
        for j in 0..p {
            xt[t][j] = x[t][j] - rho * x[t - 1][j];
        }
    }
    (yt, xt, dropped)
}

fn ar1_prais_transform(y: &[f64], x: &[Vec<f64>], rho: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
    let m = y.len();
    let p = x.first().map_or(0, Vec::len);
    let mut yt = vec![0.0; m];
    let mut xt = vec![vec![0.0; p]; m];
    if m == 0 {
        return (yt, xt);
    }
    let s = (1.0 - rho * rho).max(1e-12).sqrt();
    yt[0] = s * y[0];
    for j in 0..p {
        xt[0][j] = s * x[0][j];
    }
    for t in 1..m {
        yt[t] = y[t] - rho * y[t - 1];
        for j in 0..p {
            xt[t][j] = x[t][j] - rho * x[t - 1][j];
        }
    }
    (yt, xt)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtgls_engine(
    y: &[f64],
    x: &[Vec<f64>], // includes constant column if !noconstant
    panel_keys: &[PanelKey],
    time_vals: Option<&[f64]>,
    panels_mode: XtglsPanelsMode,
    corr_mode: XtglsCorrMode,
    igls: bool,
    nmk: bool,
    rhotype: &str,
    noconstant: bool,
    max_iter: usize,
    tol: f64,
    delta: f64,
    force: bool,
) -> Result<XtglsOutput, String> {
    let n = y.len();
    let p = x.first().map_or(0, Vec::len);
    if n <= p {
        return Err("insufficient observations for xtgls".to_string());
    }
    if corr_mode == XtglsCorrMode::Unstructured && panels_mode != XtglsPanelsMode::Iid {
        return Err("corr(unstructured) may only be specified with panels(iid)".to_string());
    }
    if (matches!(corr_mode, XtglsCorrMode::Ar1 | XtglsCorrMode::Psar1)
        || panels_mode == XtglsPanelsMode::Correlated)
        && time_vals.is_none()
    {
        return Err(crate::errors::rc_err(459, "must xtset panelvar timevar"));
    }
    let mut groups = group_indices(panel_keys);
    if let Some(tv) = time_vals {
        for (_, g) in &mut groups {
            g.sort_by(|&a, &b| tv[a].total_cmp(&tv[b]));
        }
    }
    let (n_g, g_min, _, g_max, balanced) = group_size_stats(&groups);
    let n_t = g_max;
    if corr_mode == XtglsCorrMode::Unstructured && !balanced {
        return Err("corr(unstructured) requires strongly balanced panels".to_string());
    }
    if panels_mode == XtglsPanelsMode::Correlated {
        if !balanced {
            return Err(crate::errors::rc_err(459, "panels must be balanced for panels(correlated)"));
        }
        if let Some(tv) = time_vals {
            let ref_g = &groups[0].1;
            for (_, g) in groups.iter().skip(1) {
                for t in 0..ref_g.len() {
                    if (tv[g[t]] - tv[ref_g[t]]).abs() > 1e-6 {
                        return Err(crate::errors::rc_err(
                            459,
                            "panels must share the same time periods for panels(correlated)",
                        ));
                    }
                }
            }
        }
    }
    if matches!(corr_mode, XtglsCorrMode::Ar1 | XtglsCorrMode::Psar1) && !force {
        if let Some(tv) = time_vals {
            let gap_tol = 1e-6 * delta.abs().max(1.0);
            for (_, g) in &groups {
                for t in 1..g.len() {
                    if (tv[g[t]] - tv[g[t - 1]] - delta).abs() > gap_tol {
                        return Err(crate::errors::rc_err(
                            451,
                            "time variable has gaps; specify force to ignore",
                        ));
                    }
                }
            }
        }
    }

    // Build initial OLS beta
    let (mut beta, _, _, rank) = ols_with_omitted(x, y, None);
    let mut iter_tols = Vec::new();
    let mut rhos = vec![0.0; n_g];
    let mut common_rho = 0.0;
    let mut sigma = vec![vec![0.0; n_g]; n_g];
    let mut sigma_u: Option<Vec<Vec<f64>>> = None;
    let mut vcov = vec![vec![0.0; p]; p];
    let mut ll_out: Option<f64> = None;

    // Estimate AR(1) parameter(s) once from initial OLS residuals and hold fixed across IGLS iterations
    // (matches Stata [XT] xtgls behavior).
    let init_res: Vec<f64> = (0..n)
        .map(|i| y[i] - x[i].iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>())
        .collect();
    let mut n_eff = n;
    let mut panel_n_eff: Vec<usize> = groups.iter().map(|(_, g)| g.len()).collect();
    let (yt, xt) = match corr_mode {
        XtglsCorrMode::Ar1 => {
            let r_list: Vec<f64> = groups
                .iter()
                .map(|(_, g)| {
                    let rg: Vec<f64> = g.iter().map(|&i| init_res[i]).collect();
                    estimate_panel_rho_ar1(&rg, rhotype, p)
                })
                .collect();
            common_rho = r_list.iter().sum::<f64>() / (n_g as f64);
            rhos.fill(common_rho);
            let mut y_all = vec![0.0; n];
            let mut x_all = vec![vec![0.0; p]; n];
            for (gi, (_, g)) in groups.iter().enumerate() {
                let yg: Vec<f64> = g.iter().map(|&i| y[i]).collect();
                let xg: Vec<Vec<f64>> = g.iter().map(|&i| x[i].clone()).collect();
                let (ygt, xgt, dropped) = ar1_prais_transform_gls(&yg, &xg, common_rho);
                if dropped && panel_n_eff[gi] > 0 {
                    panel_n_eff[gi] -= 1;
                    n_eff = n_eff.saturating_sub(1);
                }
                for (loc, &i) in g.iter().enumerate() {
                    y_all[i] = ygt[loc];
                    x_all[i] = xgt[loc].clone();
                }
            }
            (y_all, x_all)
        }
        XtglsCorrMode::Psar1 => {
            let mut y_all = vec![0.0; n];
            let mut x_all = vec![vec![0.0; p]; n];
            for (gi, (_, g)) in groups.iter().enumerate() {
                let rg: Vec<f64> = g.iter().map(|&i| init_res[i]).collect();
                let ri = estimate_panel_rho_ar1(&rg, rhotype, p);
                rhos[gi] = ri;
                let yg: Vec<f64> = g.iter().map(|&i| y[i]).collect();
                let xg: Vec<Vec<f64>> = g.iter().map(|&i| x[i].clone()).collect();
                let (ygt, xgt, dropped) = ar1_prais_transform_gls(&yg, &xg, ri);
                if dropped && panel_n_eff[gi] > 0 {
                    panel_n_eff[gi] -= 1;
                    n_eff = n_eff.saturating_sub(1);
                }
                for (loc, &i) in g.iter().enumerate() {
                    y_all[i] = ygt[loc];
                    x_all[i] = xgt[loc].clone();
                }
            }
            (y_all, x_all)
        }
        _ => (y.to_vec(), x.to_vec()),
    };

    // For AR(1)/PSAR(1), initialize beta via OLS on transformed (yt, xt) before building Sigma.
    if matches!(corr_mode, XtglsCorrMode::Ar1 | XtglsCorrMode::Psar1) {
        let (b_ar1, _, _, _) = ols_with_omitted(&xt, &yt, None);
        beta = b_ar1;
    }

    let n_iters = if igls { max_iter.max(1) } else { 1 };
    for iter in 0..n_iters {
        let beta_prev = beta.clone();
        // Residuals on AR-transformed scale (for Sigma estimation)
        let res_t: Vec<f64> = (0..n)
            .map(|i| yt[i] - xt[i].iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>())
            .collect();

        let (x_omega_x, x_omega_y) = if corr_mode == XtglsCorrMode::Unstructured {
            // T x T covariance across time: Sigma_U = (1/m) sum_i e_i e_i'
            let t_dim = n_t;
            let mut su = vec![vec![0.0; t_dim]; t_dim];
            for (_, g) in &groups {
                for a in 0..t_dim {
                    let ea = res_t[g[a]];
                    for b in a..t_dim {
                        su[a][b] += ea * res_t[g[b]];
                    }
                }
            }
            let denom = if nmk {
                (n_g as f64) * ((n.saturating_sub(rank)) as f64 / (n as f64))
            } else {
                n_g as f64
            };
            for a in 0..t_dim {
                for b in a..t_dim {
                    su[a][b] /= denom;
                    su[b][a] = su[a][b];
                }
            }
            let (su_inv, _) = invert_or_pinv(&su);
            sigma_u = Some(su);
            let mut xox = vec![vec![0.0; p]; p];
            let mut xoy = vec![0.0; p];
            for (_, g) in &groups {
                for a in 0..t_dim {
                    let ra = g[a];
                    for b in 0..t_dim {
                        let w = su_inv[a][b];
                        if w == 0.0 {
                            continue;
                        }
                        let rb = g[b];
                        for j in 0..p {
                            let xj = xt[ra][j] * w;
                            xoy[j] += xj * yt[rb];
                            for l in j..p {
                                xox[j][l] += xj * xt[rb][l];
                            }
                        }
                    }
                }
            }
            for j in 0..p {
                for l in 0..j {
                    xox[j][l] = xox[l][j];
                }
            }
            (xox, xoy)
        } else {
            // Sigma is m x m across panels
            match panels_mode {
                XtglsPanelsMode::Iid => {
                    let denom = if nmk {
                        n_eff.saturating_sub(rank).max(1) as f64
                    } else {
                        n_eff.max(1) as f64
                    };
                    let s2 = res_t.iter().map(|e| e * e).sum::<f64>() / denom;
                    for i in 0..n_g {
                        sigma[i].fill(0.0);
                        sigma[i][i] = s2;
                    }
                    let inv_s2 = if s2 > 0.0 { 1.0 / s2 } else { 1.0 };
                    let xox = scale_mat(&xtx_matrix(&xt, None), inv_s2);
                    let xoy = xty_vector(&xt, &yt, None)
                        .into_iter()
                        .map(|v| v * inv_s2)
                        .collect();
                    (xox, xoy)
                }
            XtglsPanelsMode::Heteroskedastic => {
                    let nmk_fac = if nmk {
                        (n_eff.saturating_sub(rank)) as f64 / (n_eff.max(1) as f64)
                    } else {
                        1.0
                    };
                    let mut w = vec![1.0; n];
                    for (gi, (_, g)) in groups.iter().enumerate() {
                        sigma[gi].fill(0.0);
                        let ti = panel_n_eff[gi].max(1) as f64;
                        let s2 = g.iter().map(|&i| res_t[i] * res_t[i]).sum::<f64>() / (ti * nmk_fac);
                        sigma[gi][gi] = s2;
                        let wi = if s2 > 0.0 { 1.0 / s2 } else { 0.0 };
                        for &i in g {
                            w[i] = wi;
                        }
                    }
                    (xtx_matrix(&xt, Some(&w)), xty_vector(&xt, &yt, Some(&w)))
                }
                XtglsPanelsMode::Correlated => {
                    // Requires matching time periods (balanced) or common periods
                    let t_dim = groups[0].1.len();
                    let nmk_fac = if nmk {
                        (n.saturating_sub(rank)) as f64 / (n as f64)
                    } else {
                        1.0
                    };
                    for a in 0..n_g {
                        for b in a..n_g {
                            let ga = &groups[a].1;
                            let gb = &groups[b].1;
                            let m_ab = ga.len().min(gb.len()).min(t_dim);
                            let mut s = 0.0;
                            for t in 0..m_ab {
                                s += res_t[ga[t]] * res_t[gb[t]];
                            }
                            let drop_pw = panel_n_eff[a] < ga.len() || panel_n_eff[b] < gb.len();
                            let denom_t = if drop_pw {
                                m_ab.saturating_sub(1)
                            } else {
                                m_ab
                            };
                            let cov = s / ((denom_t.max(1) as f64) * nmk_fac);
                            sigma[a][b] = cov;
                            sigma[b][a] = cov;
                        }
                    }
                    let (sig_inv, _) = invert_or_pinv(&sigma);
                    let mut xox = vec![vec![0.0; p]; p];
                    let mut xoy = vec![0.0; p];
                    for t in 0..t_dim {
                        for a in 0..n_g {
                            if t >= groups[a].1.len() {
                                continue;
                            }
                            let ra = groups[a].1[t];
                            for b in 0..n_g {
                                if t >= groups[b].1.len() {
                                    continue;
                                }
                                let w = sig_inv[a][b];
                                if w == 0.0 {
                                    continue;
                                }
                                let rb = groups[b].1[t];
                                for j in 0..p {
                                    let xj = xt[ra][j] * w;
                                    xoy[j] += xj * yt[rb];
                                    for l in j..p {
                                        xox[j][l] += xj * xt[rb][l];
                                    }
                                }
                            }
                        }
                    }
                    for j in 0..p {
                        for l in 0..j {
                            xox[j][l] = xox[l][j];
                        }
                    }
                    (xox, xoy)
                }
            }
        };

        let (inv_xox, _) = invert_or_pinv(&x_omega_x);
        beta = mat_vec(&inv_xox, &x_omega_y);
        vcov = inv_xox;

        if igls {
            let max_d = beta
                .iter()
                .zip(&beta_prev)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0_f64, f64::max);
            if iter > 0 {
                iter_tols.push(max_d);
            }
            // Note: on iter 0 we compute diff from OLS init (Stata prints Iteration 1: Tolerance = ...)
            if iter == 0 {
                iter_tols.push(max_d);
            }
            if iter >= 1 && max_d < tol {
                break;
            }
        }
    }

    // Store log-likelihood ONLY when igls && corr(independent) (matches Stata footnote!)
    if igls && corr_mode == XtglsCorrMode::Independent {
        let res_final: Vec<f64> = (0..n)
            .map(|i| y[i] - x[i].iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>())
            .collect();
        match panels_mode {
            XtglsPanelsMode::Correlated if balanced => {
                let t_dim = n_t;
                for a in 0..n_g {
                    for b in a..n_g {
                        let s: f64 = (0..t_dim)
                            .map(|t| res_final[groups[a].1[t]] * res_final[groups[b].1[t]])
                            .sum();
                        let cov = s / (t_dim as f64);
                        sigma[a][b] = cov;
                        sigma[b][a] = cov;
                    }
                }
                let (eigs, _) = jacobi_eigen_symmetric(&sigma);
                if eigs.iter().all(|&e| e > 1e-24) {
                    let log_det: f64 = eigs.iter().map(|e| e.ln()).sum();
                    ll_out = Some(
                        -0.5 * ((n_g * t_dim) as f64) * ((2.0 * std::f64::consts::PI).ln() + 1.0)
                            - 0.5 * (t_dim as f64) * log_det,
                    );
                }
            }
            XtglsPanelsMode::Correlated => {}
            XtglsPanelsMode::Heteroskedastic => {
                let mut ll = 0.0;
                for (gi, (_, g)) in groups.iter().enumerate() {
                    let ti = g.len() as f64;
                    let s2 = g.iter().map(|&i| res_final[i] * res_final[i]).sum::<f64>() / ti;
                    sigma[gi][gi] = s2;
                    ll -= 0.5 * ti * ((2.0 * std::f64::consts::PI * s2).ln() + 1.0);
                }
                ll_out = Some(ll);
            }
            XtglsPanelsMode::Iid => {
                let s2 = res_final.iter().map(|e| e * e).sum::<f64>() / (n as f64);
                ll_out = Some(-0.5 * (n as f64) * ((2.0 * std::f64::consts::PI * s2).ln() + 1.0));
            }
        }
    }

    let ses = diag_sqrt(&vcov);
    let slope_end = if noconstant { p } else { p.saturating_sub(1) };
    let slopes: Vec<usize> = (0..slope_end).collect();
    let (chi2, df_m, p_val) = wald_zero_subset(&beta, &vcov, &slopes);
    let n_cv = match panels_mode {
        XtglsPanelsMode::Iid => if corr_mode == XtglsCorrMode::Unstructured { n_t * (n_t + 1) / 2 } else { 1 },
        XtglsPanelsMode::Heteroskedastic => n_g,
        XtglsPanelsMode::Correlated => n_g * (n_g + 1) / 2,
    };
    let n_cr = match corr_mode {
        XtglsCorrMode::Independent | XtglsCorrMode::Unstructured => 0,
        XtglsCorrMode::Ar1 => 1,
        XtglsCorrMode::Psar1 => n_g,
    };

    Ok(XtglsOutput {
        coefs: beta,
        ses,
        vcov,
        n_obs: n,
        n_g,
        n_t,
        g_min,
        g_max,
        balanced,
        n_cv,
        n_cr,
        n_cf: p,
        df_m,
        chi2,
        p: p_val,
        ll: ll_out,
        rho: if corr_mode == XtglsCorrMode::Ar1 { Some(common_rho) } else { None },
        rhos,
        sigma,
        sigma_u,
        iter_tols,
    })
}

// ---------------------------------------------------------------------------
// 4. xtpcse (Beck–Katz 1995)
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtpcseOutput {
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub n_obs: usize,
    pub n_g: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub balanced: bool,
    pub n_cv: usize,
    pub n_cr: usize,
    pub n_cf: usize,
    pub df_m: usize,
    pub r2: f64,
    pub chi2: f64,
    pub p: f64,
    pub rho: Option<f64>,
    pub rhos: Vec<f64>,
    pub rho_bounded: bool,
    pub sigma: Vec<Vec<f64>>,
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtpcse_engine(
    y: &[f64],
    x: &[Vec<f64>], // includes constant if !noconstant
    panel_keys: &[PanelKey],
    time_vals: &[f64],
    panels_mode: XtglsPanelsMode, // Correlated (default), Heteroskedastic (hetonly), Iid (independent)
    corr_mode: XtglsCorrMode,     // Independent, Ar1, Psar1
    pairwise: bool,
    nmk: bool,
    np1: bool,
    rhotype: &str,
    noconstant: bool,
    delta: f64,
    force: bool,
) -> Result<XtpcseOutput, String> {
    let n = y.len();
    let p = x.first().map_or(0, Vec::len);
    let mut groups = group_indices(panel_keys);
    for (_, g) in &mut groups {
        g.sort_by(|&a, &b| time_vals[a].total_cmp(&time_vals[b]));
    }
    let (n_g, g_min, g_avg, g_max, balanced) = group_size_stats(&groups);
    if matches!(corr_mode, XtglsCorrMode::Ar1 | XtglsCorrMode::Psar1) && !force {
        let gap_tol = 1e-6 * delta.abs().max(1.0);
        for (_, g) in &groups {
            for t in 1..g.len() {
                if (time_vals[g[t]] - time_vals[g[t - 1]] - delta).abs() > gap_tol {
                    return Err(crate::errors::rc_err(
                        451,
                        "time variable has gaps; specify force to ignore",
                    ));
                }
            }
        }
    }

    // Initial OLS
    let (b0, _, _, _) = ols_with_omitted(x, y, None);
    let res0: Vec<f64> = (0..n)
        .map(|i| y[i] - x[i].iter().zip(&b0).map(|(a, b)| a * b).sum::<f64>())
        .collect();

    let mut rho_bounded = false;
    let mut rhos = vec![0.0; n_g];
    let mut common_rho = 0.0;

    let raw_rho = |rg: &[f64]| -> f64 {
        let m = rg.len();
        if m < 2 {
            return 0.0;
        }
        let num: f64 = (1..m).map(|t| rg[t] * rg[t - 1]).sum();
        let den_lag: f64 = (0..(m - 1)).map(|t| rg[t] * rg[t]).sum();
        let den_all: f64 = rg.iter().map(|r| r * r).sum();
        let den_lead: f64 = (1..m).map(|t| rg[t] * rg[t]).sum();
        let dw_num: f64 = (1..m).map(|t| (rg[t] - rg[t - 1]).powi(2)).sum();
        match rhotype {
            "tscorr" => if den_all > 0.0 { num / den_all } else { 0.0 },
            "freg" => if den_lead > 0.0 { num / den_lead } else { 0.0 },
            "dw" => if den_all > 0.0 { 1.0 - 0.5 * (dw_num / den_all) } else { 0.0 },
            "theil" => {
                if den_all > 0.0 {
                    (num / den_all) * ((m.saturating_sub(p)) as f64 / m as f64)
                } else {
                    0.0
                }
            }
            "nagar" => {
                if den_all > 0.0 {
                    let rho_dw = 1.0 - 0.5 * (dw_num / den_all);
                    if m > p {
                        let mf = m as f64;
                        let kf = p as f64;
                        (rho_dw * mf * mf + kf * kf) / (mf * mf - kf * kf)
                    } else {
                        rho_dw
                    }
                } else {
                    0.0
                }
            }
            _ => if den_lag > 0.0 { num / den_lag } else { 0.0 },
        }
    };

    let (yt, xt) = match corr_mode {
        XtglsCorrMode::Ar1 => {
            let mut sum_r = 0.0;
            for (_, g) in &groups {
                let rg: Vec<f64> = g.iter().map(|&i| res0[i]).collect();
                let ri = raw_rho(&rg);
                if ri.abs() > 1.0 {
                    rho_bounded = true;
                }
                sum_r += ri.clamp(-1.0, 1.0);
            }
            common_rho = (sum_r / (n_g as f64)).clamp(-0.9999, 0.9999);
            rhos.fill(common_rho);
            let mut y_all = vec![0.0; n];
            let mut x_all = vec![vec![0.0; p]; n];
            for (_, g) in &groups {
                let yg: Vec<f64> = g.iter().map(|&i| y[i]).collect();
                let xg: Vec<Vec<f64>> = g.iter().map(|&i| x[i].clone()).collect();
                let (ygt, xgt) = ar1_prais_transform(&yg, &xg, common_rho);
                for (loc, &i) in g.iter().enumerate() {
                    y_all[i] = ygt[loc];
                    x_all[i] = xgt[loc].clone();
                }
            }
            (y_all, x_all)
        }
        XtglsCorrMode::Psar1 => {
            let mut y_all = vec![0.0; n];
            let mut x_all = vec![vec![0.0; p]; n];
            for (gi, (_, g)) in groups.iter().enumerate() {
                let rg: Vec<f64> = g.iter().map(|&i| res0[i]).collect();
                let ri_raw = raw_rho(&rg);
                if ri_raw.abs() > 1.0 {
                    rho_bounded = true;
                }
                let ri = ri_raw.clamp(-0.9999, 0.9999);
                rhos[gi] = ri;
                let yg: Vec<f64> = g.iter().map(|&i| y[i]).collect();
                let xg: Vec<Vec<f64>> = g.iter().map(|&i| x[i].clone()).collect();
                let (ygt, xgt) = ar1_prais_transform(&yg, &xg, ri);
                for (loc, &i) in g.iter().enumerate() {
                    y_all[i] = ygt[loc];
                    x_all[i] = xgt[loc].clone();
                }
            }
            (y_all, x_all)
        }
        _ => (y.to_vec(), x.to_vec()),
    };

    let (beta, bread, _, rank) = ols_with_omitted(&xt, &yt, None);
    let res: Vec<f64> = (0..n)
        .map(|i| yt[i] - xt[i].iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>())
        .collect();
    let rss: f64 = res.iter().map(|e| e * e).sum();
    let tss = if noconstant {
        yt.iter().map(|yi| yi * yi).sum::<f64>()
    } else {
        let ym = yt.iter().sum::<f64>() / (n as f64);
        yt.iter().map(|yi| (yi - ym).powi(2)).sum::<f64>()
    };
    let r2 = if tss > 0.0 { (1.0 - rss / tss).clamp(0.0, 1.0) } else { 0.0 };

    // Time lookup per panel for matched-period covariance
    let mut panel_time_map: Vec<BTreeMap<PanelKey, usize>> = Vec::with_capacity(n_g);
    for (_, g) in &groups {
        let mut m = BTreeMap::new();
        for &i in g {
            if let Some(tk) = PanelKey::from_num(time_vals[i]) {
                m.insert(tk, i);
            }
        }
        panel_time_map.push(m);
    }

    let mut sigma = vec![vec![0.0; n_g]; n_g];
    let nmk_scale = if nmk {
        (n as f64) / (n.saturating_sub(rank).max(1) as f64)
    } else if np1 {
        (n as f64) / ((n + 1) as f64)
    } else {
        1.0
    };

    let vcov = match panels_mode {
        XtglsPanelsMode::Iid => {
            let s2 = (rss / (n as f64)) * nmk_scale;
            for i in 0..n_g {
                sigma[i][i] = s2;
            }
            scale_mat(&bread, s2)
        }
        XtglsPanelsMode::Heteroskedastic => {
            let mut meat = vec![vec![0.0; p]; p];
            for (gi, (_, g)) in groups.iter().enumerate() {
                let s2 = (g.iter().map(|&i| res[i] * res[i]).sum::<f64>() / (g.len() as f64)) * nmk_scale;
                sigma[gi][gi] = s2;
                for &i in g {
                    for a in 0..p {
                        for b in a..p {
                            meat[a][b] += s2 * xt[i][a] * xt[i][b];
                        }
                    }
                }
            }
            for a in 0..p {
                for b in 0..a {
                    meat[a][b] = meat[b][a];
                }
            }
            sandwich_matrix(&bread, &meat, 1.0)
        }
        XtglsPanelsMode::Correlated => {
            // Common time periods (casewise) if !pairwise && !balanced
            let common_t: Option<Vec<PanelKey>> = if !pairwise && !balanced {
                let mut ts: Vec<PanelKey> = panel_time_map[0].keys().cloned().collect();
                ts.retain(|t| panel_time_map.iter().all(|m| m.contains_key(t)));
                if ts.is_empty() {
                    return Err(crate::errors::rc_err(
                        459,
                        "no time periods are common to all panels; specify pairwise",
                    ));
                }
                Some(ts)
            } else {
                None
            };
            for a in 0..n_g {
                for b in a..n_g {
                    let mut s = 0.0;
                    let mut cnt = 0usize;
                    if let Some(ref ct) = common_t {
                        for t in ct {
                            s += res[panel_time_map[a][t]] * res[panel_time_map[b][t]];
                            cnt += 1;
                        }
                    } else {
                        for (t, &ia) in &panel_time_map[a] {
                            if let Some(&ib) = panel_time_map[b].get(t) {
                                s += res[ia] * res[ib];
                                cnt += 1;
                            }
                        }
                    }
                    let cov = if cnt > 0 { (s / (cnt as f64)) * nmk_scale } else { 0.0 };
                    sigma[a][b] = cov;
                    sigma[b][a] = cov;
                }
            }
            // X' Omega X summing over all unique time periods
            let mut all_t: BTreeMap<PanelKey, Vec<(usize, usize)>> = BTreeMap::new();
            for (gi, m) in panel_time_map.iter().enumerate() {
                for (t, &obs) in m {
                    all_t.entry(t.clone()).or_default().push((gi, obs));
                }
            }
            let mut meat = vec![vec![0.0; p]; p];
            for pairs in all_t.values() {
                for &(ga, ia) in pairs {
                    for &(gb, ib) in pairs {
                        let s = sigma[ga][gb];
                        if s == 0.0 {
                            continue;
                        }
                        for j in 0..p {
                            let xs = xt[ia][j] * s;
                            for l in j..p {
                                meat[j][l] += xs * xt[ib][l];
                            }
                        }
                    }
                }
            }
            for j in 0..p {
                for l in 0..j {
                    meat[j][l] = meat[l][j];
                }
            }
            sandwich_matrix(&bread, &meat, 1.0)
        }
    };

    let ses = diag_sqrt(&vcov);
    let slope_end = if noconstant { p } else { p.saturating_sub(1) };
    let slopes: Vec<usize> = (0..slope_end).collect();
    let (chi2, df_m, p_val) = wald_zero_subset(&beta, &vcov, &slopes);
    let n_cv = match panels_mode {
        XtglsPanelsMode::Iid => 1,
        XtglsPanelsMode::Heteroskedastic => n_g,
        XtglsPanelsMode::Correlated => n_g * (n_g + 1) / 2,
    };
    let n_cr = match corr_mode {
        XtglsCorrMode::Independent | XtglsCorrMode::Unstructured => 0,
        XtglsCorrMode::Ar1 => 1,
        XtglsCorrMode::Psar1 => n_g,
    };

    Ok(XtpcseOutput {
        coefs: beta,
        ses,
        vcov,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        balanced,
        n_cv,
        n_cr,
        n_cf: p,
        df_m,
        r2,
        chi2,
        p: p_val,
        rho: if corr_mode == XtglsCorrMode::Ar1 { Some(common_rho) } else { None },
        rhos,
        rho_bounded,
        sigma,
    })
}

// ---------------------------------------------------------------------------
// 5. xtrc (Swamy 1970 random-coefficients regression)
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtrcOutput {
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub n_obs: usize,
    pub n_g: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub df_m: usize,
    pub chi2: f64,
    pub p: f64,
    pub chi2_c: f64,
    pub df_chi2c: usize,
    pub p_c: f64,
    pub panel_keys: Vec<PanelKey>,
    pub beta_i: Vec<Vec<f64>>,   // BLUP panel-specific coefficients
    pub vcov_i: Vec<Vec<Vec<f64>>>,
    pub gamma: Vec<Vec<f64>>,
}

pub fn fit_xtrc_engine(
    y: &[f64],
    x: &[Vec<f64>], // includes constant if !noconstant
    panel_keys: &[PanelKey],
    noconstant: bool,
) -> Result<XtrcOutput, String> {
    let n = y.len();
    let p = x.first().map_or(0, Vec::len);
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, _) = group_size_stats(&groups);
    if n_g < 2 {
        return Err("xtrc requires at least 2 panels".to_string());
    }

    let mut b_ols = Vec::with_capacity(n_g);
    let mut v_ols = Vec::with_capacity(n_g);
    let mut v_inv_ols = Vec::with_capacity(n_g);
    for (_, g) in &groups {
        if g.len() <= p {
            return Err("insufficient observations in a panel for xtrc".to_string());
        }
        let yg: Vec<f64> = g.iter().map(|&i| y[i]).collect();
        let xg: Vec<Vec<f64>> = g.iter().map(|&i| x[i].clone()).collect();
        let (bi, xtx_inv, _, rank) = ols_with_omitted(&xg, &yg, None);
        if rank < p {
            return Err("panel regression is collinear in xtrc".to_string());
        }
        let rss: f64 = (0..g.len())
            .map(|t| {
                let yh: f64 = xg[t].iter().zip(&bi).map(|(a, b)| a * b).sum();
                (yg[t] - yh).powi(2)
            })
            .sum();
        let s2 = rss / ((g.len() - p) as f64);
        let vi = scale_mat(&xtx_inv, s2);
        let (vinv, _) = invert_or_pinv(&vi);
        b_ols.push(bi);
        v_ols.push(vi);
        v_inv_ols.push(vinv);
    }

    // Mean of OLS panel coefs
    let mut b_bar = vec![0.0; p];
    for bi in &b_ols {
        for j in 0..p {
            b_bar[j] += bi[j];
        }
    }
    for v in &mut b_bar {
        *v /= n_g as f64;
    }

    // Swamy Gamma = 1/(m-1) sum (b_i - b_bar)(b_i - b_bar)' - 1/m sum V_i
    // If not PD, fall back to dropping the second term (Swamy 1970, Stata `[XT] xtrc` p. 7)
    let mut gamma_raw = vec![vec![0.0; p]; p];
    let mut v_mean = vec![vec![0.0; p]; p];
    for i in 0..n_g {
        for a in 0..p {
            let da = b_ols[i][a] - b_bar[a];
            for b in 0..p {
                gamma_raw[a][b] += da * (b_ols[i][b] - b_bar[b]);
                v_mean[a][b] += v_ols[i][a][b];
            }
        }
    }
    let m_m1 = (n_g - 1) as f64;
    let m_f = n_g as f64;
    let mut gamma = vec![vec![0.0; p]; p];
    for a in 0..p {
        for b in 0..p {
            gamma_raw[a][b] /= m_m1;
            gamma[a][b] = gamma_raw[a][b] - v_mean[a][b] / m_f;
        }
    }
    let (eigs, _) = jacobi_eigen_symmetric(&gamma);
    if eigs.iter().any(|&e| e <= 0.0) {
        gamma = gamma_raw;
    }

    // GLS beta_hat and Var(beta_hat) = (sum (Gamma + V_i)^{-1})^{-1}
    let mut sum_w = vec![vec![0.0; p]; p];
    let mut sum_wb = vec![0.0; p];
    let mut gv_inv_list = Vec::with_capacity(n_g);
    for i in 0..n_g {
        let mut gv = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                gv[a][b] = gamma[a][b] + v_ols[i][a][b];
            }
        }
        let (gvi, _) = invert_or_pinv(&gv);
        let wb = mat_vec(&gvi, &b_ols[i]);
        for a in 0..p {
            sum_wb[a] += wb[a];
            for b in 0..p {
                sum_w[a][b] += gvi[a][b];
            }
        }
        gv_inv_list.push(gvi);
    }
    let (vcov, _) = invert_or_pinv(&sum_w);
    let beta_hat = mat_vec(&vcov, &sum_wb);
    let ses = diag_sqrt(&vcov);

    // Panel-specific BLUP beta_i_hat and Var(beta_i_hat)
    let (g_inv, _) = invert_or_pinv(&gamma);
    let mut beta_i = Vec::with_capacity(n_g);
    let mut vcov_i = Vec::with_capacity(n_g);
    for i in 0..n_g {
        let mut prec = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                prec[a][b] = g_inv[a][b] + v_inv_ols[i][a][b];
            }
        }
        let (prec_inv, _) = invert_or_pinv(&prec);
        let a_mat = mat_mul(&prec_inv, &g_inv);
        let term = mat_vec(&g_inv, &beta_hat);
        let term2 = mat_vec(&v_inv_ols[i], &b_ols[i]);
        let rhs: Vec<f64> = (0..p).map(|j| term[j] + term2[j]).collect();
        let bi_hat = mat_vec(&prec_inv, &rhs);
        let mut i_m_a = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                i_m_a[a][b] = (if a == b { 1.0 } else { 0.0 }) - a_mat[a][b];
            }
        }
        let mut diff_v = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                diff_v[a][b] = v_ols[i][a][b] - vcov[a][b];
            }
        }
        let mid = sandwich_matrix(&i_m_a, &diff_v, 1.0);
        let mut vi_hat = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                vi_hat[a][b] = vcov[a][b] + mid[a][b];
            }
        }
        beta_i.push(bi_hat);
        vcov_i.push(vi_hat);
    }

    // Swamy test of parameter constancy: chi2(p*(m-1)) = sum (b_i - b*)' V_i^{-1} (b_i - b*)
    let mut sum_vi = vec![vec![0.0; p]; p];
    let mut sum_vib = vec![0.0; p];
    for i in 0..n_g {
        let vib = mat_vec(&v_inv_ols[i], &b_ols[i]);
        for a in 0..p {
            sum_vib[a] += vib[a];
            for b in 0..p {
                sum_vi[a][b] += v_inv_ols[i][a][b];
            }
        }
    }
    let (sum_vi_inv, _) = invert_or_pinv(&sum_vi);
    let b_star = mat_vec(&sum_vi_inv, &sum_vib);
    let mut chi2_c = 0.0;
    for i in 0..n_g {
        let d: Vec<f64> = (0..p).map(|j| b_ols[i][j] - b_star[j]).collect();
        let vd = mat_vec(&v_inv_ols[i], &d);
        chi2_c += d.iter().zip(&vd).map(|(a, b)| a * b).sum::<f64>();
    }
    let df_chi2c = p * (n_g - 1);
    let p_c = chi2_sf(chi2_c.max(0.0), df_chi2c as f64);

    let slope_end = if noconstant { p } else { p.saturating_sub(1) };
    let slopes: Vec<usize> = (0..slope_end).collect();
    let (chi2, df_m, p_val) = wald_zero_subset(&beta_hat, &vcov, &slopes);
    let _ = solve_linear_system;

    Ok(XtrcOutput {
        coefs: beta_hat,
        ses,
        vcov,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        df_m,
        chi2,
        p: p_val,
        chi2_c: chi2_c.max(0.0),
        df_chi2c,
        p_c,
        panel_keys: groups.into_iter().map(|(k, _)| k).collect(),
        beta_i,
        vcov_i,
        gamma,
    })
}
