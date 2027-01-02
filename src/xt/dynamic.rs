#![allow(clippy::needless_range_loop)]
//! Numerical engines for Stata 19 dynamic panel GMM (`xtabond`, `xtdpd`,
//! `xtdpdsys`) and panel VAR GMM (`xtvar` + stability/IRF postestimation).

use std::collections::{BTreeSet, HashMap};

use crate::dataset::Dataset;
use crate::errors::rc_err;
use crate::regression::{chi2_sf, jacobi_eigen_symmetric, normal_cdf};
use crate::xt::linear::{mat_mul, mat_vec, symmetrize};
use crate::xt::PanelKey;

// ---------------------------------------------------------------------------
// Linear algebra helpers
// ---------------------------------------------------------------------------

/// Symmetric Moore-Penrose pseudoinverse with diagonal equilibration so that
/// ill-conditioned level regressors (e.g., `year` ~ 1980 alongside `_cons` = 1)
/// retain full numerical rank matching Stata 19.
pub fn pinv_sym_scaled(m_in: &[Vec<f64>], tol: f64) -> (Vec<Vec<f64>>, usize) {
    let p = m_in.len();
    if p == 0 {
        return (Vec::new(), 0);
    }
    let mut m = m_in.to_vec();
    symmetrize(&mut m);
    let mut inv_d = vec![0.0; p];
    for i in 0..p {
        let diag = m[i][i];
        if diag.is_finite() && diag > 0.0 {
            inv_d[i] = 1.0 / diag.sqrt();
        }
    }
    let mut ms = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..p {
            ms[i][j] = inv_d[i] * m[i][j] * inv_d[j];
        }
    }
    let (eigvals, eigvecs) = jacobi_eigen_symmetric(&ms);
    let max_ev = eigvals
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(0.0_f64, f64::max);
    let thresh = max_ev * tol;
    let mut rank = 0usize;
    let mut inv_ev = vec![0.0; p];
    for k in 0..p {
        if eigvals[k].is_finite() && eigvals[k] > thresh && thresh > 0.0 {
            inv_ev[k] = 1.0 / eigvals[k];
            rank += 1;
        }
    }
    // Note: jacobi_eigen_symmetric stores eigenvector k in column k: eigvecs[row][k].
    let mut out = vec![vec![0.0; p]; p];
    for i in 0..p {
        let di = inv_d[i];
        if di == 0.0 {
            continue;
        }
        for j in i..p {
            let dj = inv_d[j];
            if dj == 0.0 {
                continue;
            }
            let mut sum = 0.0;
            for k in 0..p {
                if inv_ev[k] != 0.0 {
                    sum += eigvecs[i][k] * inv_ev[k] * eigvecs[j][k];
                }
            }
            let val = di * dj * sum;
            out[i][j] = val;
            out[j][i] = val;
        }
    }
    (out, rank)
}

/// Lower Cholesky factor `L` such that `L L' ≈ m`, with a tiny diagonal floor
/// for near-semidefinite covariance matrices.
pub fn cholesky_lower(m: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = m.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = 0.5 * (m[i][j] + m[j][i]);
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                let diag = if sum > 1e-18 { sum } else { 1e-18 };
                l[i][j] = diag.sqrt();
            } else if l[j][j] > 0.0 {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    l
}

/// Transpose a dense matrix.
pub fn mat_transpose(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let r = a.len();
    if r == 0 {
        return Vec::new();
    }
    let c = a[0].len();
    let mut t = vec![vec![0.0; r]; c];
    for (i, row) in a.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            t[j][i] = v;
        }
    }
    t
}

/// Sequential left-to-right column collinearity filter matching Stata's `_rmcoll`
/// (without adding a constant unless caller includes a column of ones).
/// Uses modified Gram-Schmidt with diagonal-normalized residuals.
pub fn col_orthogonal_keep(cols: &[Vec<f64>], mask: &[bool], include_const: bool, tol: f64) -> Vec<bool> {
    let p = cols.len();
    let mut keep = vec![false; p];
    let rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &m)| m.then_some(i))
        .collect();
    if rows.is_empty() {
        return keep;
    }
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(p + usize::from(include_const));
    if include_const {
        let inv_n = 1.0 / (rows.len() as f64).sqrt();
        basis.push(vec![inv_n; rows.len()]);
    }
    for j in 0..p {
        let raw: Vec<f64> = rows.iter().map(|&r| cols[j][r]).collect();
        let orig_norm_sq: f64 = raw.iter().map(|v| v * v).sum();
        if !orig_norm_sq.is_finite() || orig_norm_sq <= 1e-24 {
            continue;
        }
        let mut q = raw;
        // Two passes of modified Gram-Schmidt for numerical stability.
        for _ in 0..2 {
            for b in &basis {
                let dot: f64 = q.iter().zip(b.iter()).map(|(a, c)| a * c).sum();
                for (qi, bi) in q.iter_mut().zip(b.iter()) {
                    *qi -= dot * bi;
                }
            }
        }
        let res_norm_sq: f64 = q.iter().map(|v| v * v).sum();
        if res_norm_sq / orig_norm_sq > tol * tol {
            let inv_norm = 1.0 / res_norm_sq.sqrt();
            for qi in &mut q {
                *qi *= inv_norm;
            }
            basis.push(q);
            keep[j] = true;
        }
    }
    keep
}

/// Extract all eigenvalues `(re, im, modulus)` of a VAR companion matrix
/// formed from lag coefficient matrices `a_mats = [A_1, ..., A_p]`, sorted
/// descending by modulus.
pub fn companion_eigenvalues(a_mats: &[Vec<Vec<f64>>]) -> Vec<(f64, f64, f64)> {
    let p = a_mats.len();
    if p == 0 {
        return Vec::new();
    }
    let k = a_mats[0].len();
    let n = k * p;
    if n == 0 {
        return Vec::new();
    }
    let mut h = vec![vec![0.0; n]; n];
    for (l, a_l) in a_mats.iter().enumerate() {
        for r in 0..k {
            for c in 0..k {
                h[r][l * k + c] = a_l[r][c];
            }
        }
    }
    for r in k..n {
        h[r][r - k] = 1.0;
    }
    if n == 1 {
        let v = h[0][0];
        return vec![(v, 0.0, v.abs())];
    }
    // 1. Reduce to upper Hessenberg form via Householder reflections.
    for col in 0..n.saturating_sub(2) {
        let mut norm_sq = 0.0;
        for row in (col + 1)..n {
            norm_sq += h[row][col] * h[row][col];
        }
        if norm_sq < 1e-30 {
            continue;
        }
        let norm = norm_sq.sqrt();
        let alpha = if h[col + 1][col] >= 0.0 { -norm } else { norm };
        let r = (0.5 * (alpha * alpha - alpha * h[col + 1][col])).max(0.0).sqrt();
        if r < 1e-30 {
            continue;
        }
        let mut v = vec![0.0; n];
        v[col + 1] = (h[col + 1][col] - alpha) / (2.0 * r);
        for row in (col + 2)..n {
            v[row] = h[row][col] / (2.0 * r);
        }
        for j in col..n {
            let mut dot = 0.0;
            for i in (col + 1)..n {
                dot += v[i] * h[i][j];
            }
            for i in (col + 1)..n {
                h[i][j] -= 2.0 * v[i] * dot;
            }
        }
        for row in &mut h {
            let mut dot = 0.0;
            for j in (col + 1)..n {
                dot += row[j] * v[j];
            }
            for j in (col + 1)..n {
                row[j] -= 2.0 * dot * v[j];
            }
        }
    }

    // 2. Implicit Francis double-shift QR iteration to real Schur form.
    let mut eigs: Vec<(f64, f64, f64)> = Vec::with_capacity(n);
    let mut m = n;
    let mut iter = 0usize;
    while m > 0 {
        if m == 1 {
            let re = h[0][0];
            eigs.push((re, 0.0, re.abs()));
            break;
        }
        if iter > 300 * n {
            for (i, row) in h.iter().enumerate().take(m) {
                let re = row[i];
                eigs.push((re, 0.0, re.abs()));
            }
            break;
        }
        // Deflate trailing 1x1 block.
        let mut l = m - 1;
        while l > 0 {
            let s = h[l - 1][l - 1].abs() + h[l][l].abs();
            let tol = if s > 0.0 { 1e-13 * s } else { 1e-15 };
            if h[l][l - 1].abs() <= tol {
                h[l][l - 1] = 0.0;
                break;
            }
            l -= 1;
        }
        if l == m - 1 {
            let re = h[m - 1][m - 1];
            eigs.push((re, 0.0, re.abs()));
            m -= 1;
            iter = 0;
            continue;
        }
        if l == m - 2 {
            let a = h[m - 2][m - 2];
            let b = h[m - 2][m - 1];
            let c = h[m - 1][m - 2];
            let d = h[m - 1][m - 1];
            let tr = 0.5 * (a + d);
            let disc = (a - d) * (a - d) * 0.25 + b * c;
            if disc >= 0.0 {
                let sq = disc.sqrt();
                let r1 = tr + sq;
                let r2 = tr - sq;
                eigs.push((r1, 0.0, r1.abs()));
                eigs.push((r2, 0.0, r2.abs()));
            } else {
                let im = (-disc).sqrt();
                let md = (tr * tr + im * im).sqrt();
                eigs.push((tr, im, md));
                eigs.push((tr, -im, md));
            }
            m -= 2;
            iter = 0;
            continue;
        }

        // Exceptional shift every 10 iterations to break cycles.
        let (s, t) = if iter > 0 && iter.is_multiple_of(10) {
            let w = h[m - 1][m - 2].abs() + h[m - 2][m - 3].abs();
            let x = 0.75 * w + h[m - 1][m - 1];
            let y = -0.4375 * w * w;
            (2.0 * x, x * x - y)
        } else {
            let a = h[m - 2][m - 2];
            let b = h[m - 2][m - 1];
            let c = h[m - 1][m - 2];
            let d = h[m - 1][m - 1];
            (a + d, a * d - b * c)
        };

        // Compute first column of (H - shift1 I)(H - shift2 I).
        let mut x = h[l][l] * h[l][l] + h[l][l + 1] * h[l + 1][l] - s * h[l][l] + t;
        let mut y = h[l + 1][l] * (h[l][l] + h[l + 1][l + 1] - s);
        let mut z = if l + 2 < m { h[l + 1][l] * h[l + 2][l + 1] } else { 0.0 };

        for k_i in l..(m - 1) {
            let r_len = (m - k_i).min(3);
            let mut v = [x, y, if r_len == 3 { z } else { 0.0 }];
            let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if norm > 0.0 {
                if v[0] < 0.0 {
                    v[0] -= norm;
                } else {
                    v[0] += norm;
                }
                let vnorm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if vnorm > 0.0 {
                    for vi in &mut v {
                        *vi /= vnorm;
                    }
                    let j_start = if k_i > l { k_i - 1 } else { l };
                    for j in j_start..n {
                        let mut dot = v[0] * h[k_i][j] + v[1] * h[k_i + 1][j];
                        if r_len == 3 {
                            dot += v[2] * h[k_i + 2][j];
                        }
                        h[k_i][j] -= 2.0 * v[0] * dot;
                        h[k_i + 1][j] -= 2.0 * v[1] * dot;
                        if r_len == 3 {
                            h[k_i + 2][j] -= 2.0 * v[2] * dot;
                        }
                    }
                    let i_end = (k_i + 4).min(m);
                    for row in h.iter_mut().take(i_end) {
                        let mut dot = v[0] * row[k_i] + v[1] * row[k_i + 1];
                        if r_len == 3 {
                            dot += v[2] * row[k_i + 2];
                        }
                        row[k_i] -= 2.0 * v[0] * dot;
                        row[k_i + 1] -= 2.0 * v[1] * dot;
                        if r_len == 3 {
                            row[k_i + 2] -= 2.0 * v[2] * dot;
                        }
                    }
                }
            }
            if k_i + 1 < m - 1 {
                x = h[k_i + 1][k_i];
                y = h[k_i + 2][k_i];
                z = if k_i + 3 < m { h[k_i + 3][k_i] } else { 0.0 };
            }
        }
        iter += 1;
    }

    eigs.sort_by(|a, b| b.2.total_cmp(&a.2).then_with(|| b.0.total_cmp(&a.0)));
    eigs
}

// ---------------------------------------------------------------------------
// Shared panel lookup utilities
// ---------------------------------------------------------------------------

struct PanelTimeMap {
    /// Panels in dataset order of first appearance.
    panel_keys: Vec<PanelKey>,
    /// For each panel: sorted `(time_val, row_idx)`.
    panels: Vec<Vec<(f64, usize)>>,
    /// Distinct sorted time values across dataset.
    all_times: Vec<f64>,
    delta: f64,
}

impl PanelTimeMap {
    fn build(ds: &Dataset, panel_col: usize, time_col: usize, delta: f64) -> Self {
        let mut key_to_idx: HashMap<PanelKey, usize> = HashMap::new();
        let mut panel_keys: Vec<PanelKey> = Vec::new();
        let mut panels: Vec<Vec<(f64, usize)>> = Vec::new();
        let mut time_set: Vec<f64> = Vec::new();

        for r in 0..ds.row_count() {
            let Some(pk) = PanelKey::from_cell(&ds.rows[r][panel_col]) else {
                continue;
            };
            let Some(tv) = ds.rows[r][time_col].as_number() else {
                continue;
            };
            if !tv.is_finite() {
                continue;
            }
            let pid = if let Some(&idx) = key_to_idx.get(&pk) {
                idx
            } else {
                let idx = panel_keys.len();
                key_to_idx.insert(pk.clone(), idx);
                panel_keys.push(pk);
                panels.push(Vec::new());
                idx
            };
            panels[pid].push((tv, r));
            time_set.push(tv);
        }
        for grp in &mut panels {
            grp.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        time_set.sort_by(|a, b| a.total_cmp(b));
        let mut all_times: Vec<f64> = Vec::new();
        for t in time_set {
            let tol = crate::xt::time_grid_tol(t, delta);
            if all_times.last().is_none_or(|&prev| (t - prev).abs() > tol) {
                all_times.push(t);
            }
        }
        Self {
            panel_keys,
            panels,
            all_times,
            delta,
        }
    }

    fn lookup_row(grp: &[(f64, usize)], target: f64, delta: f64) -> Option<usize> {
        let tol = crate::xt::time_grid_tol(target, delta);
        let idx = grp.binary_search_by(|probe| probe.0.total_cmp(&(target - tol)));
        let start = match idx {
            Ok(i) | Err(i) => i,
        };
        for &(tv, r) in grp.iter().skip(start).take(3) {
            if (tv - target).abs() <= tol {
                return Some(r);
            }
            if tv > target + tol {
                break;
            }
        }
        None
    }

    /// Evaluate `L<lag>.col` across all rows of `ds` (`f64::NAN` if missing).
    fn eval_lag(&self, ds: &Dataset, col: usize, lag: usize) -> Vec<f64> {
        let n = ds.row_count();
        let mut out = vec![f64::NAN; n];
        if lag == 0 {
            for (r, row) in ds.rows.iter().enumerate() {
                if let Some(v) = row[col].as_number() {
                    if v.is_finite() {
                        out[r] = v;
                    }
                }
            }
            return out;
        }
        let step = (lag as f64) * self.delta;
        for grp in &self.panels {
            for &(t, r) in grp {
                if let Some(rr) = Self::lookup_row(grp, t - step, self.delta) {
                    if let Some(v) = ds.rows[rr][col].as_number() {
                        if v.is_finite() {
                            out[r] = v;
                        }
                    }
                }
            }
        }
        out
    }

    /// Evaluate `L<lag>D.col` = `L<lag>.col - L<lag+1>.col`.
    fn eval_diff_lag(&self, ds: &Dataset, col: usize, lag: usize) -> Vec<f64> {
        let a = self.eval_lag(ds, col, lag);
        let b = self.eval_lag(ds, col, lag + 1);
        a.iter()
            .zip(b.iter())
            .map(|(&va, &vb)| {
                if va.is_finite() && vb.is_finite() {
                    va - vb
                } else {
                    f64::NAN
                }
            })
            .collect()
    }
    /// Evaluate `D<diff>L<lag>.col` = `sum_{k=0}^{diff} (-1)^k C(diff, k) L<lag+k>.col`.
    fn eval_lag_diff(&self, ds: &Dataset, col: usize, lag: usize, diff: usize) -> Vec<f64> {
        if diff == 0 {
            return self.eval_lag(ds, col, lag);
        }
        if diff == 1 {
            return self.eval_diff_lag(ds, col, lag);
        }
        let n = ds.row_count();
        let mut acc = vec![0.0_f64; n];
        let mut ok = vec![true; n];
        let mut binom = 1.0_f64;
        for k in 0..=diff {
            let Some(lk) = lag.checked_add(k) else {
                return vec![f64::NAN; n];
            };
            let vals = self.eval_lag(ds, col, lk);
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            for r in 0..n {
                if ok[r] && vals[r].is_finite() {
                    acc[r] += sign * binom * vals[r];
                } else {
                    ok[r] = false;
                }
            }
            if k < diff {
                binom = binom * ((diff - k) as f64) / ((k + 1) as f64);
            }
        }
        for r in 0..n {
            if !ok[r] {
                acc[r] = f64::NAN;
            }
        }
        acc
    }
}

/// Evaluate `L<lag>.col` for every row using panel/time variables (public helper for `predict`).
pub fn eval_panel_lag_vec(
    ds: &Dataset,
    panel_col: usize,
    time_col: usize,
    delta: f64,
    col: usize,
    lag: usize,
) -> Vec<f64> {
    let ptm = PanelTimeMap::build(ds, panel_col, time_col, delta);
    ptm.eval_lag(ds, col, lag)
}

/// Evaluate `L<lag>D<diff>.col` for every row using panel/time variables.
pub fn eval_panel_lag_diff_vec(
    ds: &Dataset,
    panel_col: usize,
    time_col: usize,
    delta: f64,
    col: usize,
    lag: usize,
    diff: usize,
) -> Vec<f64> {
    let ptm = PanelTimeMap::build(ds, panel_col, time_col, delta);
    ptm.eval_lag_diff(ds, col, lag, diff)
}

fn time_index(all_times: &[f64], t: f64, delta: f64) -> Option<usize> {
    let tol = crate::xt::time_grid_tol(t, delta);
    let idx = all_times.binary_search_by(|probe| probe.total_cmp(&(t - tol)));
    let start = match idx {
        Ok(i) | Err(i) => i,
    };
    for (k, &tv) in all_times.iter().enumerate().skip(start).take(3) {
        if (tv - t).abs() <= tol {
            return Some(k);
        }
        if tv > t + tol {
            break;
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Dynamic Panel GMM Engine (xtabond / xtdpd / xtdpdsys)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum DpdCmdKind {
    Xtabond,
    Xtdpd,
    Xtdpdsys,
}

impl DpdCmdKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Xtabond => "xtabond",
            Self::Xtdpd => "xtdpd",
            Self::Xtdpdsys => "xtdpdsys",
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct DpdVarLag {
    pub var: String,
    pub col: usize,
    pub lag: usize,
    pub diff: usize,
}

impl DpdVarLag {
    pub fn coef_name(&self) -> String {
        match (self.lag, self.diff) {
            (0, 0) => self.var.clone(),
            (l, 0) => format!("L{l}.{}", self.var),
            (0, d) => format!("D{d}.{}", self.var),
            (l, 1) => format!("L{l}D.{}", self.var),
            (l, d) => format!("L{l}D{d}.{}", self.var),
        }
    }

    pub fn diff_label(&self, nodiff: bool) -> String {
        if nodiff {
            return self.coef_name();
        }
        let d = self.diff + 1;
        match (self.lag, d) {
            (0, 1) => format!("D.{}", self.var),
            (0, d) => format!("D{d}.{}", self.var),
            (1, 1) => format!("LD.{}", self.var),
            (l, 1) => format!("L{l}D.{}", self.var),
            (1, d) => format!("LD{d}.{}", self.var),
            (l, d) => format!("L{l}D{d}.{}", self.var),
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct DpdDgmmSpec {
    pub var: String,
    pub col: usize,
    pub base_lag: usize,
    pub min_lag: usize,
    pub max_lag: Option<usize>,
}

impl DpdDgmmSpec {
    pub fn legend(&self) -> String {
        let hi = match self.max_lag {
            Some(m) => m.to_string(),
            None => ".".to_string(),
        };
        if self.base_lag == 0 {
            format!("L({}/{hi}).{}", self.min_lag, self.var)
        } else if self.base_lag == 1 {
            format!("L({}/{hi}).L.{}", self.min_lag, self.var)
        } else {
            format!("L({}/{hi}).L{}.{}", self.min_lag, self.base_lag, self.var)
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct DpdLgmmSpec {
    pub var: String,
    pub col: usize,
    pub base_lag: usize,
    pub diff_lag: usize,
}

impl DpdLgmmSpec {
    pub fn legend(&self) -> String {
        let total = self.base_lag + self.diff_lag;
        if total == 1 {
            format!("LD.{}", self.var)
        } else {
            format!("L{total}D.{}", self.var)
        }
    }
}

#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct DpdSpec {
    pub cmd_kind: DpdCmdKind,
    pub depvar: String,
    pub dep_col: usize,
    pub panel_var: String,
    pub panel_col: usize,
    pub time_var: String,
    pub time_col: usize,
    pub delta: f64,
    pub x_specs: Vec<DpdVarLag>,
    pub has_cons: bool,
    pub hascons_opt: bool,
    pub div_specs: Vec<(DpdVarLag, bool)>,
    pub dgmm_specs: Vec<DpdDgmmSpec>,
    pub lgmm_specs: Vec<DpdLgmmSpec>,
    pub liv_specs: Vec<DpdVarLag>,
    pub twostep: bool,
    pub robust: bool,
    pub fodeviation: bool,
    pub artests: usize,
    pub if_mask: Vec<bool>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
struct DpdPanelData {
    nd: usize,
    td: Vec<f64>,
    x: Vec<Vec<f64>>,
    y: Vec<f64>,
    z: Vec<Vec<f64>>,
    h1d: Vec<Vec<f64>>,
}

#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct DpdResult {
    pub spec: DpdSpec,
    /// Full parameter list after Pass 1 (`_rmcoll` on levels), including Pass 2 omitted rows.
    pub coef_names: Vec<String>,
    /// True if parameter is omitted in table (Pass 2 collinearity on differences).
    pub omitted: Vec<bool>,
    /// Full coefficient vector (length = `coef_names.len()`, omitted = 0.0).
    pub coefs: Vec<f64>,
    /// Full variance-covariance matrix (`coef_names.len() x coef_names.len()`).
    pub vcov: Vec<Vec<f64>>,
    /// Active (non-omitted) slope specs mapping to `coefs`.
    #[serde(with = "crate::xt::serde_opt_vec")]
    pub active_x_specs: Vec<Option<DpdVarLag>>,
    /// Notes printed before header for Pass 1 dropped `div()` and `X` variables.
    pub omitted_div_notes: Vec<String>,
    pub omitted_x_notes: Vec<String>,
    /// Instrument legend lists (after Pass 1 drops).
    pub diff_gmm_legend: Vec<String>,
    pub diff_std_legend: Vec<String>,
    pub level_gmm_legend: Vec<String>,
    pub level_std_legend: Vec<String>,
    pub has_level_eq: bool,
    pub is_system_macro: bool,
    pub sample_mask: Vec<bool>,
    pub n_obs: usize,
    pub n_g: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub t_min: f64,
    pub t_max: f64,
    pub df_m: usize,
    pub rank: usize,
    pub zrank: usize,
    pub chi2: f64,
    pub p_chi2: f64,
    pub sig2: f64,
    pub rss: f64,
    pub sargan: f64,
    pub sargan_df: usize,
    pub sargan_p: f64,
    pub arm: Vec<(usize, f64, f64)>,
    // Saved for `estat abond, artests(#)` recomputation.
    panels: Vec<DpdPanelData>,
    b_active: Vec<f64>,
    v_active: Vec<Vec<f64>>,
    qxz: Vec<Vec<f64>>,
    a_use: Vec<Vec<f64>>,
    w_inv_use: Vec<Vec<f64>>,
    sig2_1: f64,
}

#[derive(Clone)]
struct GmmColDef {
    var_idx: usize, // index into dgmm_cache or lgmm_cache
    yr: f64,
}

fn dpd_fod_transform_slice(vals: &[f64]) -> Vec<f64> {
    let m_len = vals.len();
    if m_len < 2 {
        return Vec::new();
    }
    let mut out = vec![0.0; m_len - 1];
    let mut suffix_sum = vals[m_len - 1];
    for a in (0..(m_len - 1)).rev() {
        let m = (m_len - 1 - a) as f64;
        let scale = (m / (m + 1.0)).sqrt();
        out[a] = scale * (vals[a] - suffix_sum / m);
        suffix_sum += vals[a];
    }
    out
}

pub fn fit_dpd(ds: &Dataset, spec: &DpdSpec) -> Result<DpdResult, String> {
    let n_rows = ds.row_count();
    if n_rows == 0 {
        return Err("no observations".to_string());
    }
    if spec.fodeviation && !spec.lgmm_specs.is_empty() {
        return Err(rc_err(198, "fodeviation may not be combined with lgmmiv()"));
    }
    let ptm = PanelTimeMap::build(ds, spec.panel_col, spec.time_col, spec.delta);
    let min_t_data = ptm
        .all_times
        .first()
        .copied()
        .ok_or_else(|| "no valid time values".to_string())?;

    let yl_all = ptm.eval_lag(ds, spec.dep_col, 0);

    let k_x_raw = spec.x_specs.len();
    let xl_raw: Vec<Vec<f64>> = spec
        .x_specs
        .iter()
        .map(|s| ptm.eval_lag_diff(ds, s.col, s.lag, s.diff))
        .collect();

    let d_level_raw: Vec<Vec<f64>> = spec
        .div_specs
        .iter()
        .map(|(s, _)| ptm.eval_lag_diff(ds, s.col, s.lag, s.diff))
        .collect();

    let l_std_raw: Vec<Vec<f64>> = spec
        .liv_specs
        .iter()
        .map(|s| ptm.eval_lag_diff(ds, s.col, s.lag, s.diff))
        .collect();

    let has_level_eq = spec.has_cons || !spec.lgmm_specs.is_empty() || !spec.liv_specs.is_empty();
    let is_system_macro = !spec.lgmm_specs.is_empty() || !spec.liv_specs.is_empty();

    // Pass 1 pre-estimation collinearity (`_rmcoll` on levels).
    let valid_l_raw: Vec<bool> = (0..n_rows)
        .map(|r| {
            spec.if_mask[r]
                && yl_all[r].is_finite()
                && (0..k_x_raw).all(|j| xl_raw[j][r].is_finite())
        })
        .collect();

    let keep_div_p1 = col_orthogonal_keep(&d_level_raw, &valid_l_raw, spec.has_cons, 1e-10);
    let mut omitted_div_notes = Vec::new();
    let mut kept_d_idx = Vec::new();
    for (j, &k) in keep_div_p1.iter().enumerate() {
        if k {
            kept_d_idx.push(j);
        } else {
            omitted_div_notes.push(format!(
                "note: {} omitted from div() because of collinearity.",
                spec.div_specs[j].0.coef_name()
            ));
        }
    }

    let keep_x_p1 = col_orthogonal_keep(&xl_raw, &valid_l_raw, spec.has_cons, 1e-10);
    let mut omitted_x_notes = Vec::new();
    let mut kept_x_idx = Vec::new();
    for (j, &k) in keep_x_p1.iter().enumerate() {
        if k {
            kept_x_idx.push(j);
        } else {
            omitted_x_notes.push(format!(
                "note: {} omitted because of collinearity.",
                spec.x_specs[j].coef_name()
            ));
        }
    }

    // Build final transformed & level sample masks on Pass-1 kept columns.
    let (yd_all, xd_raw, d_raw, valid_d) = if spec.fodeviation {
        let mut yd_fod_all = vec![f64::NAN; n_rows];
        let mut xd_fod_all = vec![vec![f64::NAN; n_rows]; k_x_raw];
        let mut d_fod_all = vec![vec![f64::NAN; n_rows]; spec.div_specs.len()];
        let mut vd = vec![false; n_rows];
        let tol_fod = 1e-6 * (1.0 + spec.delta.abs());

        for grp in &ptm.panels {
            let in_samp_times: Vec<f64> = grp
                .iter()
                .filter(|&&(_, r)| spec.if_mask[r])
                .map(|&(t, _)| t)
                .collect();
            for w in in_samp_times.windows(2) {
                if ((w[1] - w[0]) - spec.delta).abs() > tol_fod {
                    return Err(rc_err(
                        451,
                        "fodeviation is not allowed when there are gaps in the data",
                    ));
                }
            }
            let valid_slots: Vec<(f64, usize)> = grp
                .iter()
                .copied()
                .filter(|&(_, r)| {
                    spec.if_mask[r]
                        && yl_all[r].is_finite()
                        && kept_x_idx.iter().all(|&j| xl_raw[j][r].is_finite())
                        && kept_d_idx
                            .iter()
                            .all(|&j| spec.div_specs[j].1 || d_level_raw[j][r].is_finite())
                })
                .collect();
            for w in valid_slots.windows(2) {
                if ((w[1].0 - w[0].0) - spec.delta).abs() > tol_fod {
                    return Err(rc_err(
                        451,
                        "fodeviation is not allowed when there are gaps in the data",
                    ));
                }
            }
            if valid_slots.len() < 2 {
                continue;
            }
            let y_vals: Vec<f64> = valid_slots.iter().map(|&(_, r)| yl_all[r]).collect();
            let y_fod = dpd_fod_transform_slice(&y_vals);
            let x_fod_cols: Vec<(usize, Vec<f64>)> = kept_x_idx
                .iter()
                .map(|&j| {
                    let xv: Vec<f64> = valid_slots.iter().map(|&(_, r)| xl_raw[j][r]).collect();
                    (j, dpd_fod_transform_slice(&xv))
                })
                .collect();
            let d_fod_cols: Vec<(usize, bool, Vec<f64>)> = kept_d_idx
                .iter()
                .map(|&j| {
                    let nodiff = spec.div_specs[j].1;
                    let vals = if nodiff {
                        valid_slots[..valid_slots.len() - 1]
                            .iter()
                            .map(|&(_, r)| d_level_raw[j][r])
                            .collect()
                    } else {
                        let dv: Vec<f64> =
                            valid_slots.iter().map(|&(_, r)| d_level_raw[j][r]).collect();
                        dpd_fod_transform_slice(&dv)
                    };
                    (j, nodiff, vals)
                })
                .collect();

            // Shift transformed slot `a` (forward-demeaning time `s`) to `r_next` at `tau = s + delta`
            // so `dgmmiv(..., lagrange(L ...))` matches Stata's `tau - L * delta` lookup directly.
            for a in 0..y_fod.len() {
                if d_fod_cols
                    .iter()
                    .any(|(_, nodiff, vals)| *nodiff && !vals[a].is_finite())
                {
                    continue;
                }
                let r_next = valid_slots[a + 1].1;
                yd_fod_all[r_next] = y_fod[a];
                for (j, xf) in &x_fod_cols {
                    xd_fod_all[*j][r_next] = xf[a];
                }
                for (j, _, df) in &d_fod_cols {
                    d_fod_all[*j][r_next] = df[a];
                }
                vd[r_next] = true;
            }
        }
        (yd_fod_all, xd_fod_all, d_fod_all, vd)
    } else {
        let yd = ptm.eval_diff_lag(ds, spec.dep_col, 0);
        let xd: Vec<Vec<f64>> = spec
            .x_specs
            .iter()
            .map(|s| ptm.eval_lag_diff(ds, s.col, s.lag, s.diff + 1))
            .collect();
        let d_tr: Vec<Vec<f64>> = spec
            .div_specs
            .iter()
            .map(|(s, nodiff)| {
                if *nodiff {
                    ptm.eval_lag_diff(ds, s.col, s.lag, s.diff)
                } else {
                    ptm.eval_lag_diff(ds, s.col, s.lag, s.diff + 1)
                }
            })
            .collect();
        let vd: Vec<bool> = (0..n_rows)
            .map(|r| {
                spec.if_mask[r]
                    && yd[r].is_finite()
                    && kept_x_idx.iter().all(|&j| xd[j][r].is_finite())
                    && kept_d_idx.iter().all(|&j| d_tr[j][r].is_finite())
            })
            .collect();
        (yd, xd, d_tr, vd)
    };
    let valid_l: Vec<bool> = (0..n_rows)
        .map(|r| {
            has_level_eq
                && spec.if_mask[r]
                && yl_all[r].is_finite()
                && kept_x_idx.iter().all(|&j| xl_raw[j][r].is_finite())
                && l_std_raw.iter().all(|col| col[r].is_finite())
        })
        .collect();

    let n_d_rows = valid_d.iter().filter(|&&b| b).count();
    if n_d_rows == 0 {
        return Err("no observations".to_string());
    }

    // Pass 2 collinearity on differenced regressors (unless `hascons` only checks levels).
    let xd_kept_for_check: Vec<Vec<f64>> = kept_x_idx.iter().map(|&j| xd_raw[j].clone()).collect();
    let keep_x_p2 = if spec.hascons_opt && has_level_eq {
        vec![true; xd_kept_for_check.len()]
    } else {
        col_orthogonal_keep(&xd_kept_for_check, &valid_d, false, 1e-10)
    };

    let mut coef_names: Vec<String> = Vec::new();
    let mut omitted: Vec<bool> = Vec::new();
    let mut active_x_idx: Vec<Option<usize>> = Vec::new(); // Some(raw_x_idx) or None for _cons
    let mut active_x_specs: Vec<Option<DpdVarLag>> = Vec::new();
    for (pos, &j) in kept_x_idx.iter().enumerate() {
        coef_names.push(spec.x_specs[j].coef_name());
        if keep_x_p2[pos] {
            omitted.push(false);
            active_x_idx.push(Some(j));
            active_x_specs.push(Some(spec.x_specs[j].clone()));
        } else {
            omitted.push(true);
        }
    }
    if spec.has_cons {
        coef_names.push("_cons".to_string());
        omitted.push(false);
        active_x_idx.push(None);
        active_x_specs.push(None);
    }
    let k_active = active_x_idx.len();
    if k_active == 0 {
        return Err("no non-collinear regressors remain".to_string());
    }

    // Distinct sorted years present in valid_d and valid_l.
    let tol_t = 1e-6 * (1.0 + spec.delta.abs());
    let collect_years = |mask: &[bool]| -> Vec<f64> {
        let mut ys: Vec<f64> = (0..n_rows)
            .filter_map(|r| {
                if mask[r] {
                    ds.rows[r][spec.time_col].as_number()
                } else {
                    None
                }
            })
            .collect();
        ys.sort_by(|a, b| a.total_cmp(b));
        let mut out: Vec<f64> = Vec::new();
        for y in ys {
            if out.last().is_none_or(|&prev| (y - prev).abs() > tol_t) {
                out.push(y);
            }
        }
        out
    };
    let yrs_d = collect_years(&valid_d);
    let yrs_l = if has_level_eq {
        collect_years(&valid_l)
    } else {
        Vec::new()
    };

    // Build GMM instrument column specs & cached vectors.
    let mut dgmm_cache: Vec<Vec<f64>> = Vec::new();
    let mut dgmm_cols: Vec<GmmColDef> = Vec::new();
    let mut dgmm_vec_cache: HashMap<(usize, usize), usize> = HashMap::new();
    for sp in &spec.dgmm_specs {
        for &t in &yrs_d {
            let max_possible_f = ((t - min_t_data) / spec.delta).round();
            if max_possible_f < (sp.base_lag as f64) {
                continue;
            }
            let max_possible = (max_possible_f as isize) - (sp.base_lag as isize);
            if max_possible < (sp.min_lag as isize) {
                continue;
            }
            let hi = match sp.max_lag {
                Some(ml) => ml.min(max_possible as usize),
                None => max_possible as usize,
            };
            for l in sp.min_lag..=hi {
                let total_lag = sp.base_lag + l;
                let cache_id = if let Some(&id) = dgmm_vec_cache.get(&(sp.col, total_lag)) {
                    id
                } else {
                    let v = ptm.eval_lag(ds, sp.col, total_lag);
                    let id = dgmm_cache.len();
                    dgmm_cache.push(v);
                    dgmm_vec_cache.insert((sp.col, total_lag), id);
                    id
                };
                let any_finite = (0..n_rows).any(|r| {
                    valid_d[r]
                        && ds.rows[r][spec.time_col]
                            .as_number()
                            .is_some_and(|tv| (tv - t).abs() <= tol_t)
                        && dgmm_cache[cache_id][r].is_finite()
                });
                if any_finite {
                    dgmm_cols.push(GmmColDef {
                        var_idx: cache_id,
                        yr: t,
                    });
                }
            }
        }
    }

    let mut lgmm_cache: Vec<Vec<f64>> = Vec::new();
    let mut lgmm_cols: Vec<GmmColDef> = Vec::new();
    let mut lgmm_vec_cache: HashMap<(usize, usize), usize> = HashMap::new();
    for sp in &spec.lgmm_specs {
        let total_lag = sp.base_lag + sp.diff_lag;
        let cache_id = if let Some(&id) = lgmm_vec_cache.get(&(sp.col, total_lag)) {
            id
        } else {
            let v = ptm.eval_diff_lag(ds, sp.col, total_lag);
            let id = lgmm_cache.len();
            lgmm_cache.push(v);
            lgmm_vec_cache.insert((sp.col, total_lag), id);
            id
        };
        for &t in &yrs_l {
            let any_finite = (0..n_rows).any(|r| {
                valid_l[r]
                    && ds.rows[r][spec.time_col]
                        .as_number()
                        .is_some_and(|tv| (tv - t).abs() <= tol_t)
                    && lgmm_cache[cache_id][r].is_finite()
            });
            if any_finite {
                lgmm_cols.push(GmmColDef {
                    var_idx: cache_id,
                    yr: t,
                });
            }
        }
    }

    let n_dgmm = dgmm_cols.len();
    let n_lgmm = lgmm_cols.len();
    let n_d_std = kept_d_idx.len();
    let n_l_std = l_std_raw.len() + usize::from(spec.has_cons);
    let n_z = n_dgmm + n_lgmm + n_d_std + n_l_std;

    // Build per-panel stacked matrices and accumulate Qxz, Qzy, ZH1Z.
    let mut panels: Vec<DpdPanelData> = Vec::new();
    let mut qxz = vec![vec![0.0; n_z]; k_active];
    let mut qzy = vec![0.0; n_z];
    let mut zh1z = vec![vec![0.0; n_z]; n_z];

    for grp in &ptm.panels {
        let mut rd: Vec<(f64, usize)> = Vec::new();
        let mut rl: Vec<(f64, usize)> = Vec::new();
        for &(tv, r) in grp {
            if valid_d[r] {
                rd.push((tv, r));
            }
            if valid_l[r] {
                rl.push((tv, r));
            }
        }
        let nd = rd.len();
        let nl = rl.len();
        if nd + nl == 0 {
            continue;
        }
        let nr = nd + nl;
        let mut yi = vec![0.0; nr];
        let mut xi = vec![vec![0.0; k_active]; nr];
        let mut zi = vec![vec![0.0; n_z]; nr];
        let mut td = Vec::with_capacity(nd);

        for (a, &(tv, r)) in rd.iter().enumerate() {
            td.push(tv);
            yi[a] = yd_all[r];
            for (j, ax) in active_x_idx.iter().enumerate() {
                xi[a][j] = match ax {
                    Some(raw_j) => xd_raw[*raw_j][r],
                    None => 0.0,
                };
            }
            for (c, coldef) in dgmm_cols.iter().enumerate() {
                if (tv - coldef.yr).abs() <= tol_t {
                    let v = dgmm_cache[coldef.var_idx][r];
                    if v.is_finite() {
                        zi[a][c] = v;
                    }
                }
            }
            for (c, &dj) in kept_d_idx.iter().enumerate() {
                zi[a][n_dgmm + n_lgmm + c] = d_raw[dj][r];
            }
        }

        for (a, &(tv, r)) in rl.iter().enumerate() {
            let row_i = nd + a;
            yi[row_i] = yl_all[r];
            for (j, ax) in active_x_idx.iter().enumerate() {
                xi[row_i][j] = match ax {
                    Some(raw_j) => xl_raw[*raw_j][r],
                    None => 1.0,
                };
            }
            for (c, coldef) in lgmm_cols.iter().enumerate() {
                if (tv - coldef.yr).abs() <= tol_t {
                    let v = lgmm_cache[coldef.var_idx][r];
                    if v.is_finite() {
                        zi[row_i][n_dgmm + c] = v;
                    }
                }
            }
            let base_l = n_dgmm + n_lgmm + n_d_std;
            for (c, lcol) in l_std_raw.iter().enumerate() {
                zi[row_i][base_l + c] = lcol[r];
            }
            if spec.has_cons {
                zi[row_i][base_l + l_std_raw.len()] = 1.0;
            }
        }

        // H1d: 1 on diagonal, -0.5 for adjacent periods |t_a - t_b| == delta (FD transform).
        let mut h1d = vec![vec![0.0; nd]; nd];
        for a in 0..nd {
            h1d[a][a] = 1.0;
            if !spec.fodeviation {
                for b in 0..nd {
                    if a != b && ((td[a] - td[b]).abs() - spec.delta).abs() <= tol_t {
                        h1d[a][b] = -0.5;
                    }
                }
            }
        }

        // Accumulate Qxz += X' Z, Qzy += Z' y, ZH1Z += Z' H1 Z.
        for a in 0..nr {
            let zrow = &zi[a];
            let xrow = &xi[a];
            let ya = yi[a];
            for c in 0..n_z {
                let zc = zrow[c];
                if zc == 0.0 {
                    continue;
                }
                qzy[c] += zc * ya;
                for j in 0..k_active {
                    qxz[j][c] += xrow[j] * zc;
                }
            }
        }
        // Diff part of Z' H1 Z.
        for a in 0..nd {
            let mut h_z = vec![0.0; n_z];
            for b in 0..nd {
                let hab = h1d[a][b];
                if hab == 0.0 {
                    continue;
                }
                let zb = &zi[b];
                for c in 0..n_z {
                    if zb[c] != 0.0 {
                        h_z[c] += hab * zb[c];
                    }
                }
            }
            let za = &zi[a];
            for c1 in 0..n_z {
                let za1 = za[c1];
                if za1 == 0.0 {
                    continue;
                }
                for c2 in 0..n_z {
                    if h_z[c2] != 0.0 {
                        zh1z[c1][c2] += za1 * h_z[c2];
                    }
                }
            }
        }
        // Level part of Z' H1 Z: H_L = 0.5 * I (or I for FOD).
        let h_l_diag = if spec.fodeviation { 1.0 } else { 0.5 };
        for a in 0..nl {
            let za = &zi[nd + a];
            for c1 in 0..n_z {
                let za1 = za[c1];
                if za1 == 0.0 {
                    continue;
                }
                let scaled = h_l_diag * za1;
                for c2 in 0..n_z {
                    if za[c2] != 0.0 {
                        zh1z[c1][c2] += scaled * za[c2];
                    }
                }
            }
        }

        panels.push(DpdPanelData {
            nd,
            td,
            x: xi,
            y: yi,
            z: zi,
            h1d,
        });
    }

    let (a1, zrank) = pinv_sym_scaled(&zh1z, 1e-13);
    let qxz_a1 = mat_mul(&qxz, &a1);
    let qxz_t = mat_transpose(&qxz);
    let w1 = mat_mul(&qxz_a1, &qxz_t);
    let (w1_inv, rank_w1) = pinv_sym_scaled(&w1, 1e-13);
    let m1 = mat_mul(&w1_inv, &qxz_a1);
    let b1 = mat_vec(&m1, &qzy);

    // One-step residuals, rss, sig2_1, ZH2Z, Zte1.
    let mut rss_d1 = 0.0;
    let mut n_d_tot = 0usize;
    let mut zh2z = vec![vec![0.0; n_z]; n_z];
    let mut zte1 = vec![0.0; n_z];
    let mut ze1_list: Vec<Vec<f64>> = Vec::with_capacity(panels.len());
    for p in &panels {
        let mut ze1 = vec![0.0; n_z];
        for a in 0..p.y.len() {
            let mut fit = 0.0;
            for j in 0..k_active {
                fit += p.x[a][j] * b1[j];
            }
            let e = p.y[a] - fit;
            if a < p.nd {
                rss_d1 += e * e;
                n_d_tot += 1;
            }
            for c in 0..n_z {
                ze1[c] += p.z[a][c] * e;
            }
        }
        for c1 in 0..n_z {
            let v1 = ze1[c1];
            if v1 == 0.0 {
                continue;
            }
            zte1[c1] += v1;
            for c2 in 0..n_z {
                zh2z[c1][c2] += v1 * ze1[c2];
            }
        }
        ze1_list.push(ze1);
    }

    let dof_1 = (n_d_tot as isize - k_active as isize).max(1) as f64;
    let sig2_1 = rss_d1 / dof_1;
    let mut v1_gmm = vec![vec![0.0; k_active]; k_active];
    for i in 0..k_active {
        for j in 0..k_active {
            v1_gmm[i][j] = sig2_1 * w1_inv[i][j];
        }
    }
    let m1_zh2z = mat_mul(&m1, &zh2z);
    let mut v1_rob = mat_mul(&m1_zh2z, &mat_transpose(&m1));
    symmetrize(&mut v1_rob);

    let a1_zte1 = mat_vec(&a1, &zte1);
    let sargan1 = zte1
        .iter()
        .zip(a1_zte1.iter())
        .map(|(a, b)| a * b)
        .sum::<f64>()
        / sig2_1.max(1e-30);

    let (b_active, v_active, a_use, w_inv_use, sig2_out, rss_out, sargan_out, rank_out) =
        if spec.twostep {
            let (a2, _) = pinv_sym_scaled(&zh2z, 1e-13);
            let qxz_a2 = mat_mul(&qxz, &a2);
            let w2 = mat_mul(&qxz_a2, &qxz_t);
            let (w2_inv, rank_w2) = pinv_sym_scaled(&w2, 1e-13);
            let m2 = mat_mul(&w2_inv, &qxz_a2);
            let b2 = mat_vec(&m2, &qzy);

            let mut zte2 = vec![0.0; n_z];
            let mut rss_d2 = 0.0;
            for p in &panels {
                for a in 0..p.y.len() {
                    let mut fit = 0.0;
                    for j in 0..k_active {
                        fit += p.x[a][j] * b2[j];
                    }
                    let e = p.y[a] - fit;
                    if a < p.nd {
                        rss_d2 += e * e;
                    }
                    for c in 0..n_z {
                        zte2[c] += p.z[a][c] * e;
                    }
                }
            }
            let a2_zte2 = mat_vec(&a2, &zte2);
            let sargan2: f64 = zte2.iter().zip(a2_zte2.iter()).map(|(a, b)| a * b).sum();
            let sig2_2 = rss_d2 / dof_1;

            let v_use = if spec.robust {
                // Windmeijer (2005) WC-robust correction without materializing K * Z * Z tensors.
                let alpha: Vec<f64> = ze1_list
                    .iter()
                    .map(|ze| ze.iter().zip(a2_zte2.iter()).map(|(a, b)| a * b).sum())
                    .collect();
                let mut zx_list: Vec<Vec<Vec<f64>>> = Vec::with_capacity(panels.len());
                for p in &panels {
                    let mut zxi = vec![vec![0.0; k_active]; n_z];
                    for a in 0..p.y.len() {
                        for c in 0..n_z {
                            let zac = p.z[a][c];
                            if zac == 0.0 {
                                continue;
                            }
                            for j in 0..k_active {
                                zxi[c][j] += zac * p.x[a][j];
                            }
                        }
                    }
                    zx_list.push(zxi);
                }
                let mut d_wc = vec![vec![0.0; k_active]; k_active];
                for j in 0..k_active {
                    let mut vj = vec![0.0; n_z];
                    for (i, zxi) in zx_list.iter().enumerate() {
                        let mut zx_dot = 0.0;
                        for c in 0..n_z {
                            zx_dot += zxi[c][j] * a2_zte2[c];
                        }
                        let ai = alpha[i];
                        let ze = &ze1_list[i];
                        for c in 0..n_z {
                            vj[c] -= ai * zxi[c][j] + zx_dot * ze[c];
                        }
                    }
                    let d_col = mat_vec(&m2, &vj);
                    for r in 0..k_active {
                        d_wc[r][j] = -d_col[r];
                    }
                }
                let dw2 = mat_mul(&d_wc, &w2_inv);
                let dv1 = mat_mul(&d_wc, &v1_rob);
                let dv1dt = mat_mul(&dv1, &mat_transpose(&d_wc));
                let mut v2_wc = vec![vec![0.0; k_active]; k_active];
                for r in 0..k_active {
                    for c in 0..k_active {
                        v2_wc[r][c] = w2_inv[r][c] + dw2[r][c] + dw2[c][r] + dv1dt[r][c];
                    }
                }
                symmetrize(&mut v2_wc);
                v2_wc
            } else {
                w2_inv.clone()
            };
            (b2, v_use, a2, w2_inv, sig2_2, rss_d2, sargan2, rank_w2)
        } else {
            let v_use = if spec.robust { v1_rob } else { v1_gmm };
            (b1, v_use, a1, w1_inv, sig2_1, rss_d1, sargan1, rank_w1)
        };

    // Expand active coefs/vcov back to full `coef_names` (0 for Pass-2 omitted columns).
    let k_full = coef_names.len();
    let mut coefs = vec![0.0; k_full];
    let mut vcov = vec![vec![0.0; k_full]; k_full];
    let mut active_to_full: Vec<usize> = Vec::with_capacity(k_active);
    for (full_i, &is_om) in omitted.iter().enumerate() {
        if !is_om {
            active_to_full.push(full_i);
        }
    }
    for (ai, &fi) in active_to_full.iter().enumerate() {
        coefs[fi] = b_active[ai];
        for (aj, &fj) in active_to_full.iter().enumerate() {
            vcov[fi][fj] = v_active[ai][aj];
        }
    }

    // Model Wald chi2 over active slope parameters (exclude `_cons`).
    let slope_active_idx: Vec<usize> = active_x_specs
        .iter()
        .enumerate()
        .filter_map(|(i, s)| s.is_some().then_some(i))
        .collect();
    let df_m = slope_active_idx.len();
    let chi2 = if df_m > 0 {
        let mut bs = Vec::with_capacity(df_m);
        let mut vs = vec![vec![0.0; df_m]; df_m];
        for (r, &ir) in slope_active_idx.iter().enumerate() {
            bs.push(b_active[ir]);
            for (c, &ic) in slope_active_idx.iter().enumerate() {
                vs[r][c] = v_active[ir][ic];
            }
        }
        let (vs_inv, _) = pinv_sym_scaled(&vs, 1e-13);
        let tmp = mat_vec(&vs_inv, &bs);
        bs.iter().zip(tmp.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0)
    } else {
        0.0
    };
    let p_chi2 = if df_m > 0 {
        chi2_sf(chi2, df_m as f64)
    } else {
        f64::NAN
    };

    // Sample mask for `e(sample)` and header group counts.
    let sample_mask: Vec<bool> = match spec.cmd_kind {
        DpdCmdKind::Xtabond => valid_d.clone(),
        DpdCmdKind::Xtdpd | DpdCmdKind::Xtdpdsys => {
            if has_level_eq {
                (0..n_rows).map(|r| valid_d[r] || valid_l[r]).collect()
            } else {
                valid_d.clone()
            }
        }
    };
    let mut g_counts: HashMap<PanelKey, usize> = HashMap::new();
    let mut t_min = f64::INFINITY;
    let mut t_max = f64::NEG_INFINITY;
    let mut n_obs = 0usize;
    for (r, &s) in sample_mask.iter().enumerate() {
        if !s {
            continue;
        }
        n_obs += 1;
        if let Some(pk) = PanelKey::from_cell(&ds.rows[r][spec.panel_col]) {
            *g_counts.entry(pk).or_insert(0) += 1;
        }
        if let Some(tv) = ds.rows[r][spec.time_col].as_number() {
            if tv < t_min {
                t_min = tv;
            }
            if tv > t_max {
                t_max = tv;
            }
        }
    }
    let n_g = g_counts.len();
    let g_min = g_counts.values().copied().min().unwrap_or(0);
    let g_max = g_counts.values().copied().max().unwrap_or(0);
    let g_avg = if n_g > 0 {
        n_obs as f64 / n_g as f64
    } else {
        0.0
    };

    let sargan_df = zrank.saturating_sub(k_active);
    let sargan_p = if sargan_df > 0 {
        chi2_sf(sargan_out, sargan_df as f64)
    } else {
        f64::NAN
    };

    let diff_gmm_legend: Vec<String> = spec.dgmm_specs.iter().map(DpdDgmmSpec::legend).collect();
    let diff_std_legend: Vec<String> = kept_d_idx
        .iter()
        .map(|&j| spec.div_specs[j].0.diff_label(spec.div_specs[j].1))
        .collect();
    let level_gmm_legend: Vec<String> = spec.lgmm_specs.iter().map(DpdLgmmSpec::legend).collect();
    let mut level_std_legend: Vec<String> = spec.liv_specs.iter().map(DpdVarLag::coef_name).collect();
    if spec.has_cons {
        level_std_legend.push("_cons".to_string());
    }

    let mut res = DpdResult {
        spec: spec.clone(),
        coef_names,
        omitted,
        coefs,
        vcov,
        active_x_specs,
        omitted_div_notes,
        omitted_x_notes,
        diff_gmm_legend,
        diff_std_legend,
        level_gmm_legend,
        level_std_legend,
        has_level_eq,
        is_system_macro,
        sample_mask,
        n_obs,
        n_g,
        g_min,
        g_avg,
        g_max,
        t_min,
        t_max,
        df_m,
        rank: rank_out,
        zrank,
        chi2,
        p_chi2,
        sig2: sig2_out,
        rss: rss_out,
        sargan: sargan_out,
        sargan_df,
        sargan_p,
        arm: Vec::new(),
        panels,
        b_active,
        v_active,
        qxz,
        a_use,
        w_inv_use,
        sig2_1,
    };

    if !spec.fodeviation && (spec.twostep || spec.robust || !has_level_eq) {
        for m in 1..=spec.artests {
            let (z, p) = compute_dpd_ar_test(&res, m);
            res.arm.push((m, z, p));
        }
    }

    Ok(res)
}

/// Compute Arellano-Bond serial correlation test of order `m` in first-differenced errors.
pub fn compute_dpd_ar_test(res: &DpdResult, m_ord: usize) -> (f64, f64) {
    let k = res.b_active.len();
    let n_z = res.qxz.first().map_or(0, Vec::len);
    let tol_t = 1e-6 * (1.0 + res.spec.delta.abs());
    let lag_t = (m_ord as f64) * res.spec.delta;
    let use_one_step_gmm = !res.spec.twostep && !res.spec.robust;

    let mut s0 = 0.0;
    let mut s1 = 0.0;
    let mut qjx = vec![0.0; k];
    let mut qzu = vec![0.0; n_z];

    for p in &res.panels {
        if p.nd == 0 {
            continue;
        }
        let nr = p.y.len();
        let mut e_all = vec![0.0; nr];
        for a in 0..nr {
            let mut fit = 0.0;
            for j in 0..k {
                fit += p.x[a][j] * res.b_active[j];
            }
            e_all[a] = p.y[a] - fit;
        }
        let ed = &e_all[..p.nd];
        let mut u = vec![0.0; p.nd];
        for a in 0..p.nd {
            let target = p.td[a] - lag_t;
            if let Some(pos) = p.td.iter().position(|&t| (t - target).abs() <= tol_t) {
                u[a] = ed[pos];
            }
        }
        let dot_ue: f64 = u.iter().zip(ed.iter()).map(|(a, b)| a * b).sum();
        s0 += dot_ue;

        if use_one_step_gmm {
            let mut hu = vec![0.0; p.nd];
            for a in 0..p.nd {
                let mut sum = 0.0;
                for b in 0..p.nd {
                    sum += p.h1d[a][b] * u[b];
                }
                hu[a] = res.sig2_1 * sum;
            }
            s1 += u.iter().zip(hu.iter()).map(|(a, b)| a * b).sum::<f64>();
            for a in 0..p.nd {
                let ha = hu[a];
                if ha == 0.0 {
                    continue;
                }
                for c in 0..n_z {
                    qzu[c] += p.z[a][c] * ha;
                }
            }
        } else {
            s1 += dot_ue * dot_ue;
            for a in 0..nr {
                let ea_dot = e_all[a] * dot_ue;
                if ea_dot == 0.0 {
                    continue;
                }
                for c in 0..n_z {
                    qzu[c] += p.z[a][c] * ea_dot;
                }
            }
        }
        for a in 0..p.nd {
            let ua = u[a];
            if ua == 0.0 {
                continue;
            }
            for j in 0..k {
                qjx[j] += ua * p.x[a][j];
            }
        }
    }

    let a_qzu = mat_vec(&res.a_use, &qzu);
    let qxz_a_qzu = mat_vec(&res.qxz, &a_qzu);
    let w_qxz_a_qzu = mat_vec(&res.w_inv_use, &qxz_a_qzu);
    let s2 = -2.0
        * qjx
            .iter()
            .zip(w_qxz_a_qzu.iter())
            .map(|(a, b)| a * b)
            .sum::<f64>();
    let v_qjx = mat_vec(&res.v_active, &qjx);
    let s3: f64 = qjx.iter().zip(v_qjx.iter()).map(|(a, b)| a * b).sum();
    let denom = s1 + s2 + s3;
    if !denom.is_finite() || denom <= 0.0 {
        return (f64::NAN, f64::NAN);
    }
    let z = s0 / denom.sqrt();
    let p = 2.0 * (1.0 - normal_cdf(z.abs()));
    (z, p)
}

// ---------------------------------------------------------------------------
// Panel VAR GMM Engine (xtvar)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct XtvarSpec {
    pub depvars: Vec<(String, usize)>,
    pub exog: Vec<(String, usize)>,
    pub endog: Vec<(String, usize)>,
    pub predet: Vec<(String, usize)>,
    pub panel_var: String,
    pub panel_col: usize,
    pub time_var: String,
    pub time_col: usize,
    pub delta: f64,
    pub lags: usize,
    pub minldep: usize,
    pub maxldep: Option<usize>,
    pub collapse: bool,
    pub transform_fod: bool,
    pub onestep: bool,
    pub vce_wcrobust: bool,
    pub winitial_xt: bool,
    pub if_mask: Vec<bool>,
    /// Optional lower bound on stored evaluation period `t + delta` (for `xtvarsoc`).
    pub min_eval_time: Option<f64>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct XtvarResult {
    pub spec: XtvarSpec,
    /// Equation-major parameter vector of length `k_eq * p_eq`.
    pub theta: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    /// Per-equation regressor labels (e.g. `["L1.expenditures", ..., "revenues"]`).
    pub eq_reg_names: Vec<String>,
    /// Companion lag matrices `a_mats[l][eq][src]` for `l = 0..lags`.
    pub a_mats: Vec<Vec<Vec<f64>>>,
    /// Residual covariance matrix `Sigma_u` (`K x K`) for orthogonalized IRFs.
    pub sigma_u: Vec<Vec<f64>>,
    /// Estimated panel fixed effects `u_i` (`K`-vector per panel).
    #[serde(with = "crate::xt::serde_panel_vec_map")]
    pub u_panel: HashMap<PanelKey, Vec<f64>>,
    pub p_eq: usize,
    pub k_eq: usize,
    pub k: usize,
    pub n_zc: usize,
    pub n_mc: usize,
    pub n_obs: usize,
    pub n_g: usize,
    pub n_clust: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub tmin: f64,
    pub tmax: f64,
    pub maxldep_act: usize,
    pub j_stat: f64,
    pub df_j: usize,
    pub p_j: f64,
    pub rank_weight: usize,
    pub sample_mask: Vec<bool>,
    /// Instrument lag display bounds (in stored-period lags, e.g., `(2, Some(3))` -> `L(2/3)`).
    pub inst_lag_lo: usize,
    pub inst_lag_hi: Option<usize>,
}

#[derive(Clone)]
enum XtvarZCol {
    Uncollapsed { ri: usize, col: usize, lag: usize },
    Collapsed { col: usize, lag: usize },
    Exog { col: usize },
}

pub fn fit_xtvar(ds: &Dataset, spec: &XtvarSpec) -> Result<XtvarResult, String> {
    let k_eq = spec.depvars.len();
    if k_eq == 0 {
        return Err("xtvar requires at least one dependent variable".to_string());
    }
    let lags = spec.lags.max(1);
    let m1 = spec.exog.len();
    let m2 = spec.endog.len();
    let m3 = spec.predet.len();
    let p_eq = lags * k_eq + m1 + m2 + m3;
    let k_p = k_eq * p_eq;
    let ptm = PanelTimeMap::build(ds, spec.panel_col, spec.time_col, spec.delta);
    let n_times = ptm.all_times.len();
    if n_times <= lags + 1 {
        return Err("insufficient time periods for xtvar".to_string());
    }
    let tol_t = 1e-6 * (1.0 + spec.delta.abs());

    // Build equation-regressor names (matches Stata xtvar order).
    let mut eq_reg_names: Vec<String> = Vec::with_capacity(p_eq);
    for (v, _) in &spec.depvars {
        for l in 1..=lags {
            eq_reg_names.push(format!("L{l}.{v}"));
        }
    }
    for (v, _) in spec
        .exog
        .iter()
        .chain(spec.endog.iter())
        .chain(spec.predet.iter())
    {
        eq_reg_names.push(v.clone());
    }

    // Helper: lookup numeric cell for (panel group, time index, dataset column).
    let val_at = |t_map: &[Option<usize>], t_idx: usize, col: usize| -> Option<f64> {
        let r = (*t_map.get(t_idx)?)?;
        let v = ds.rows[r][col].as_number()?;
        v.is_finite().then_some(v)
    };

    // Map each panel onto the uniform time grid `0..n_times`.
    let panel_grids: Vec<Vec<Option<usize>>> = ptm
        .panels
        .iter()
        .map(|grp| {
            let mut grid = vec![None; n_times];
            for &(tv, r) in grp {
                if let Some(idx) = time_index(&ptm.all_times, tv, spec.delta) {
                    grid[idx] = Some(r);
                }
            }
            grid
        })
        .collect();

    // Determine valid raw equation rows `(panel, anchor_t)` where:
    //  - for FOD: anchor `t` corresponds to stored period `t + 1` (requiring all dep/lag/cov finite at `t`)
    //  - for FD: anchor `t` corresponds to stored period `t` (requiring both `t` and `t-1` finite)
    let is_raw_eq_finite = |grid: &[Option<usize>], t: usize| -> bool {
        if t < lags {
            return false;
        }
        for (_, c) in &spec.depvars {
            if val_at(grid, t, *c).is_none() {
                return false;
            }
            for l in 1..=lags {
                if val_at(grid, t - l, *c).is_none() {
                    return false;
                }
            }
        }
        for (_, c) in spec
            .exog
            .iter()
            .chain(spec.endog.iter())
            .chain(spec.predet.iter())
        {
            if val_at(grid, t, *c).is_none() {
                return false;
            }
        }
        true
    };

    let stored_time_ok = |grid: &[Option<usize>], t_stored: usize| -> bool {
        let Some(Some(r)) = grid.get(t_stored) else {
            return false;
        };
        if !spec.if_mask[*r] {
            return false;
        }
        if let Some(min_t) = spec.min_eval_time {
            if ptm.all_times[t_stored] < min_t - tol_t {
                return false;
            }
        }
        true
    };

    let mut eval_t_set: BTreeSet<usize> = BTreeSet::new();
    let mut panel_valid_anchors: Vec<Vec<usize>> = Vec::with_capacity(panel_grids.len());
    for grid in &panel_grids {
        let raw_ok: Vec<bool> = (0..n_times).map(|t| is_raw_eq_finite(grid, t)).collect();
        let mut anchors = Vec::new();
        for t in 0..n_times {
            if !raw_ok[t] {
                continue;
            }
            if spec.transform_fod {
                if t + 1 >= n_times || !stored_time_ok(grid, t + 1) {
                    continue;
                }
                if ((t + 1)..n_times).any(|tau| raw_ok[tau]) {
                    anchors.push(t);
                    eval_t_set.insert(t);
                }
            } else if t >= 1 && raw_ok[t - 1] && stored_time_ok(grid, t) {
                anchors.push(t);
                eval_t_set.insert(t);
            }
        }
        panel_valid_anchors.push(anchors);
    }

    let eval_t: Vec<usize> = eval_t_set.into_iter().collect();
    let zr = eval_t.len();
    if zr == 0 {
        return Err("no observations".to_string());
    }
    let t_to_ri: HashMap<usize, usize> = eval_t.iter().enumerate().map(|(i, &t)| (t, i)).collect();

    // Instrument lag bounds relative to anchor period `t`.
    // For FOD: anchor `t` corresponds to stored period `t + 1`, so `l = 1` fetches `y_{t-1}` = `L2.y` at `t+1`.
    // For FD: anchor `t` is stored period `t`, so `l = 2` fetches `y_{t-2}` = `L2.y` at `t`.
    let lag_offset = usize::from(!spec.transform_fod);
    let lag_lo_e = spec.minldep + lag_offset;
    let lag_hi_e = match spec.maxldep {
        Some(ml) => spec.minldep + ml - 1 + lag_offset,
        None => n_times.saturating_sub(1),
    };
    let lag_lo_p = spec.minldep.saturating_sub(1) + lag_offset;
    let lag_hi_p = lag_hi_e;

    let mut gmm_endog_cols: Vec<usize> = spec.depvars.iter().map(|(_, c)| *c).collect();
    for (_, c) in &spec.endog {
        gmm_endog_cols.push(*c);
    }
    let gmm_predet_cols: Vec<usize> = spec.predet.iter().map(|(_, c)| *c).collect();

    let mut z_cols: Vec<XtvarZCol> = Vec::new();
    let mut maxldep_act = 0usize;
    if !spec.collapse {
        for (ri, &t) in eval_t.iter().enumerate() {
            if t >= lag_lo_e {
                let hi = lag_hi_e.min(t);
                for l in lag_lo_e..=hi {
                    maxldep_act = maxldep_act.max(l - lag_offset + 1);
                    for &c in &gmm_endog_cols {
                        z_cols.push(XtvarZCol::Uncollapsed { ri, col: c, lag: l });
                    }
                }
            }
            if !gmm_predet_cols.is_empty() && t >= lag_lo_p {
                let hi = lag_hi_p.min(t);
                for l in lag_lo_p..=hi {
                    for &c in &gmm_predet_cols {
                        z_cols.push(XtvarZCol::Uncollapsed { ri, col: c, lag: l });
                    }
                }
            }
        }
    } else {
        let max_t = *eval_t.last().unwrap_or(&0);
        if max_t >= lag_lo_e {
            let hi = lag_hi_e.min(max_t);
            for l in lag_lo_e..=hi {
                maxldep_act = maxldep_act.max(l - lag_offset + 1);
                for &c in &gmm_endog_cols {
                    z_cols.push(XtvarZCol::Collapsed { col: c, lag: l });
                }
            }
        }
        if !gmm_predet_cols.is_empty() && max_t >= lag_lo_p {
            let hi = lag_hi_p.min(max_t);
            for l in lag_lo_p..=hi {
                for &c in &gmm_predet_cols {
                    z_cols.push(XtvarZCol::Collapsed { col: c, lag: l });
                }
            }
        }
    }
    for (_, c) in &spec.exog {
        z_cols.push(XtvarZCol::Exog { col: *c });
    }
    let zc = z_cols.len();
    let k_zc = k_eq * zc;
    if k_zc < k_p {
        return Err("panel VAR is underidentified: fewer moment conditions than parameters".to_string());
    }

    // Build per-panel transformed matrices (Yt: Zr x K, Xt: Zr x P_eq, Zb: Zr x Zc).
    struct VarPanel {
        yt: Vec<Vec<f64>>,
        xt: Vec<Vec<f64>>,
        zb: Vec<Vec<f64>>,
    }
    let mut panels: Vec<VarPanel> = Vec::new();
    let mut sample_mask = vec![false; ds.row_count()];
    let mut g_counts: HashMap<PanelKey, usize> = HashMap::new();
    let mut n_obs = 0usize;
    let mut tmin = f64::INFINITY;
    let mut tmax = f64::NEG_INFINITY;

    for (pid, grid) in panel_grids.iter().enumerate() {
        let anchors = &panel_valid_anchors[pid];
        if anchors.is_empty() {
            continue;
        }
        let raw_ok: Vec<bool> = (0..n_times).map(|t| is_raw_eq_finite(grid, t)).collect();
        let mut yt = vec![vec![0.0; k_eq]; zr];
        let mut xt = vec![vec![0.0; p_eq]; zr];
        let mut zb = vec![vec![0.0; zc]; zr];
        let mut any_row = false;

        for &t in anchors {
            let ri = t_to_ri[&t];
            any_row = true;
            let stored_t = if spec.transform_fod { t + 1 } else { t };
            if let Some(r_st) = grid[stored_t] {
                sample_mask[r_st] = true;
                *g_counts.entry(ptm.panel_keys[pid].clone()).or_insert(0) += 1;
                n_obs += 1;
                let tv = ptm.all_times[stored_t];
                if tv < tmin {
                    tmin = tv;
                }
                if tv > tmax {
                    tmax = tv;
                }
            }

            if spec.transform_fod {
                let fut: Vec<usize> = ((t + 1)..n_times).filter(|&tau| raw_ok[tau]).collect();
                let m = fut.len() as f64;
                let ct = (m / (m + 1.0)).sqrt();
                for (eq, (_, col)) in spec.depvars.iter().enumerate() {
                    let cur = val_at(grid, t, *col).unwrap();
                    let fmean = fut.iter().map(|&tau| val_at(grid, tau, *col).unwrap()).sum::<f64>() / m;
                    yt[ri][eq] = ct * (cur - fmean);
                }
                let mut ci = 0usize;
                for (_, col) in &spec.depvars {
                    for l in 1..=lags {
                        let cur = val_at(grid, t - l, *col).unwrap();
                        let fmean = fut
                            .iter()
                            .map(|&tau| val_at(grid, tau - l, *col).unwrap())
                            .sum::<f64>()
                            / m;
                        xt[ri][ci] = ct * (cur - fmean);
                        ci += 1;
                    }
                }
                for (_, col) in spec
                    .exog
                    .iter()
                    .chain(spec.endog.iter())
                    .chain(spec.predet.iter())
                {
                    let cur = val_at(grid, t, *col).unwrap();
                    let fmean = fut
                        .iter()
                        .map(|&tau| val_at(grid, tau, *col).unwrap())
                        .sum::<f64>()
                        / m;
                    xt[ri][ci] = ct * (cur - fmean);
                    ci += 1;
                }
                for (zi, zspec) in z_cols.iter().enumerate() {
                    match *zspec {
                        XtvarZCol::Uncollapsed { ri: zri, col, lag } => {
                            if zri == ri && t >= lag {
                                if let Some(v) = val_at(grid, t - lag, col) {
                                    zb[ri][zi] = v;
                                }
                            }
                        }
                        XtvarZCol::Collapsed { col, lag } => {
                            if t >= lag {
                                if let Some(v) = val_at(grid, t - lag, col) {
                                    zb[ri][zi] = v;
                                }
                            }
                        }
                        XtvarZCol::Exog { col } => {
                            let cur = val_at(grid, t, col).unwrap();
                            let fmean = fut
                                .iter()
                                .map(|&tau| val_at(grid, tau, col).unwrap())
                                .sum::<f64>()
                                / m;
                            zb[ri][zi] = ct * (cur - fmean);
                        }
                    }
                }
            } else {
                // FD transform.
                for (eq, (_, col)) in spec.depvars.iter().enumerate() {
                    yt[ri][eq] = val_at(grid, t, *col).unwrap() - val_at(grid, t - 1, *col).unwrap();
                }
                let mut ci = 0usize;
                for (_, col) in &spec.depvars {
                    for l in 1..=lags {
                        xt[ri][ci] =
                            val_at(grid, t - l, *col).unwrap() - val_at(grid, t - 1 - l, *col).unwrap();
                        ci += 1;
                    }
                }
                for (_, col) in spec
                    .exog
                    .iter()
                    .chain(spec.endog.iter())
                    .chain(spec.predet.iter())
                {
                    xt[ri][ci] = val_at(grid, t, *col).unwrap() - val_at(grid, t - 1, *col).unwrap();
                    ci += 1;
                }
                for (zi, zspec) in z_cols.iter().enumerate() {
                    match *zspec {
                        XtvarZCol::Uncollapsed { ri: zri, col, lag } => {
                            if zri == ri && t >= lag {
                                if let Some(v) = val_at(grid, t - lag, col) {
                                    zb[ri][zi] = v;
                                }
                            }
                        }
                        XtvarZCol::Collapsed { col, lag } => {
                            if t >= lag {
                                if let Some(v) = val_at(grid, t - lag, col) {
                                    zb[ri][zi] = v;
                                }
                            }
                        }
                        XtvarZCol::Exog { col } => {
                            zb[ri][zi] =
                                val_at(grid, t, col).unwrap() - val_at(grid, t - 1, col).unwrap();
                        }
                    }
                }
            }
        }
        if any_row {
            panels.push(VarPanel { yt, xt, zb });
        }
    }

    let n_p = panels.len();
    if n_p == 0 {
        return Err("no observations".to_string());
    }
    let inv_np = 1.0 / (n_p as f64);

    // Base Kronecker accumulators: Qzx_b (Zc x P_eq), Qzy_b (Zc x K), ZOZ (Zc x Zc).
    let mut omega = vec![vec![0.0; zr]; zr];
    for (r, row) in omega.iter_mut().enumerate() {
        row[r] = if spec.transform_fod { 1.0 } else { 2.0 };
        if !spec.transform_fod {
            if r > 0 {
                row[r - 1] = -1.0;
            }
            if r + 1 < zr {
                row[r + 1] = -1.0;
            }
        }
    }

    let mut qzx_b = vec![vec![0.0; p_eq]; zc];
    let mut qzy_b = vec![vec![0.0; k_eq]; zc];
    let mut zoz = vec![vec![0.0; zc]; zc];
    let mut zx_list: Vec<Vec<Vec<f64>>> = Vec::with_capacity(n_p);

    for p in &panels {
        let mut zxi = vec![vec![0.0; p_eq]; zc];
        for r in 0..zr {
            let zrow = &p.zb[r];
            let xrow = &p.xt[r];
            let yrow = &p.yt[r];
            for ci in 0..zc {
                let zrc = zrow[ci];
                if zrc == 0.0 {
                    continue;
                }
                for pj in 0..p_eq {
                    zxi[ci][pj] += zrc * xrow[pj];
                }
                for eq in 0..k_eq {
                    qzy_b[ci][eq] += zrc * yrow[eq];
                }
            }
        }
        for ci in 0..zc {
            for pj in 0..p_eq {
                qzx_b[ci][pj] += zxi[ci][pj];
            }
        }
        zx_list.push(zxi);

        // Zb' Omega Zb
        for r in 0..zr {
            let mut oz = vec![0.0; zc];
            for s in 0..zr {
                let ors = omega[r][s];
                if ors == 0.0 {
                    continue;
                }
                for c2 in 0..zc {
                    if p.zb[s][c2] != 0.0 {
                        oz[c2] += ors * p.zb[s][c2];
                    }
                }
            }
            for c1 in 0..zc {
                let z1 = p.zb[r][c1];
                if z1 == 0.0 {
                    continue;
                }
                for c2 in 0..zc {
                    if oz[c2] != 0.0 {
                        zoz[c1][c2] += z1 * oz[c2];
                    }
                }
            }
        }
    }

    for row in &mut qzx_b {
        for v in row {
            *v *= inv_np;
        }
    }
    for row in &mut qzy_b {
        for v in row {
            *v *= inv_np;
        }
    }
    for row in &mut zoz {
        for v in row {
            *v *= inv_np;
        }
    }

    let w0_b = if spec.winitial_xt {
        pinv_sym_scaled(&zoz, 1e-13).0
    } else {
        let mut id = vec![vec![0.0; zc]; zc];
        for (i, row) in id.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        id
    };
    let qzx_bt = mat_transpose(&qzx_b);
    let qzx_w0 = mat_mul(&qzx_bt, &w0_b);
    let a1_b = pinv_sym_scaled(&mat_mul(&qzx_w0, &qzx_b), 1e-13).0;
    let m1_b = mat_mul(&a1_b, &qzx_w0);
    let b1 = mat_mul(&m1_b, &qzy_b); // P_eq x K

    // Moment covariance S1 = (1/N_p) sum g1_i g1_i' (K*Zc x K*Zc).
    let mut g1_list: Vec<Vec<f64>> = Vec::with_capacity(n_p);
    let mut s1 = vec![vec![0.0; k_zc]; k_zc];
    for p in &panels {
        let mut g1 = vec![0.0; k_zc];
        for r in 0..zr {
            let mut e1 = vec![0.0; k_eq];
            for eq in 0..k_eq {
                let mut fit = 0.0;
                for pj in 0..p_eq {
                    fit += p.xt[r][pj] * b1[pj][eq];
                }
                e1[eq] = p.yt[r][eq] - fit;
            }
            for ci in 0..zc {
                let zrc = p.zb[r][ci];
                if zrc == 0.0 {
                    continue;
                }
                for eq in 0..k_eq {
                    g1[eq * zc + ci] += zrc * e1[eq];
                }
            }
        }
        for i in 0..k_zc {
            let gi = g1[i];
            if gi == 0.0 {
                continue;
            }
            for j in i..k_zc {
                s1[i][j] += gi * g1[j];
            }
        }
        g1_list.push(g1);
    }
    for i in 0..k_zc {
        for j in i..k_zc {
            let v = s1[i][j] * inv_np;
            s1[i][j] = v;
            s1[j][i] = v;
        }
    }

    // One-step cluster-robust Var(theta1) exploiting Kronecker block structure of M1 = I_K (x) m1_b.
    let mut var_theta1 = vec![vec![0.0; k_p]; k_p];
    for eq1 in 0..k_eq {
        for eq2 in eq1..k_eq {
            let mut ms = vec![vec![0.0; zc]; p_eq];
            for r in 0..p_eq {
                for c2 in 0..zc {
                    let mut sum = 0.0;
                    for c1 in 0..zc {
                        sum += m1_b[r][c1] * s1[eq1 * zc + c1][eq2 * zc + c2];
                    }
                    ms[r][c2] = sum;
                }
            }
            for r in 0..p_eq {
                for c in 0..p_eq {
                    let mut sum = 0.0;
                    for c2 in 0..zc {
                        sum += ms[r][c2] * m1_b[c][c2];
                    }
                    let val = sum * inv_np;
                    var_theta1[eq1 * p_eq + r][eq2 * p_eq + c] = val;
                    var_theta1[eq2 * p_eq + c][eq1 * p_eq + r] = val;
                }
            }
        }
    }

    let (theta, vcov, j_stat, rank_weight) = if spec.onestep {
        let mut theta1 = vec![0.0; k_p];
        for eq in 0..k_eq {
            for pj in 0..p_eq {
                theta1[eq * p_eq + pj] = b1[pj][eq];
            }
        }
        let mut gbar1 = vec![0.0; k_zc];
        for g1 in &g1_list {
            for i in 0..k_zc {
                gbar1[i] += g1[i];
            }
        }
        for v in &mut gbar1 {
            *v *= inv_np;
        }
        let mut j_val = 0.0;
        for eq in 0..k_eq {
            let gb = &gbar1[eq * zc..(eq + 1) * zc];
            let wb = mat_vec(&w0_b, gb);
            j_val += gb.iter().zip(wb.iter()).map(|(a, b)| a * b).sum::<f64>();
        }
        j_val *= n_p as f64;
        let r_w = pinv_sym_scaled(&s1, 1e-12).1;
        (theta1, var_theta1, j_val, r_w)
    } else {
        let (w1, rank_w) = pinv_sym_scaled(&s1, 1e-12);
        // Compute Qzx_full' W1 (K_p x K_zc) using block sparsity of Qzx_full = I_K (x) qzx_b.
        let mut qtw1 = vec![vec![0.0; k_zc]; k_p];
        for eq in 0..k_eq {
            for pj in 0..p_eq {
                let row = eq * p_eq + pj;
                for c2 in 0..k_zc {
                    let mut sum = 0.0;
                    for ci in 0..zc {
                        sum += qzx_b[ci][pj] * w1[eq * zc + ci][c2];
                    }
                    qtw1[row][c2] = sum;
                }
            }
        }
        let mut qtw1q = vec![vec![0.0; k_p]; k_p];
        for r in 0..k_p {
            for eq2 in 0..k_eq {
                for pj2 in 0..p_eq {
                    let mut sum = 0.0;
                    for ci in 0..zc {
                        sum += qtw1[r][eq2 * zc + ci] * qzx_b[ci][pj2];
                    }
                    qtw1q[r][eq2 * p_eq + pj2] = sum;
                }
            }
        }
        let v2 = pinv_sym_scaled(&qtw1q, 1e-13).0;
        let m2 = mat_mul(&v2, &qtw1);
        let mut qzy_full = vec![0.0; k_zc];
        for eq in 0..k_eq {
            for ci in 0..zc {
                qzy_full[eq * zc + ci] = qzy_b[ci][eq];
            }
        }
        let theta2 = mat_vec(&m2, &qzy_full);

        // Two-step mean moment vector gbar2.
        let mut gbar2 = vec![0.0; k_zc];
        for p in &panels {
            for r in 0..zr {
                let mut e2 = vec![0.0; k_eq];
                for eq in 0..k_eq {
                    let mut fit = 0.0;
                    for pj in 0..p_eq {
                        fit += p.xt[r][pj] * theta2[eq * p_eq + pj];
                    }
                    e2[eq] = p.yt[r][eq] - fit;
                }
                for ci in 0..zc {
                    let zrc = p.zb[r][ci];
                    if zrc == 0.0 {
                        continue;
                    }
                    for eq in 0..k_eq {
                        gbar2[eq * zc + ci] += zrc * e2[eq];
                    }
                }
            }
        }
        for v in &mut gbar2 {
            *v *= inv_np;
        }
        let w1_gbar2 = mat_vec(&w1, &gbar2);
        let j_val = (n_p as f64)
            * gbar2
                .iter()
                .zip(w1_gbar2.iter())
                .map(|(a, b)| a * b)
                .sum::<f64>();

        let v_out = if spec.vce_wcrobust {
            // Windmeijer (2005) WC-robust correction in O(N_p * K_zc * P_eq).
            let alpha: Vec<f64> = g1_list
                .iter()
                .map(|g| g.iter().zip(w1_gbar2.iter()).map(|(a, b)| a * b).sum())
                .collect();
            let mut d_wc = vec![vec![0.0; k_p]; k_p];
            for eq_j in 0..k_eq {
                let r_blk = eq_j * zc;
                let v_blk = &w1_gbar2[r_blk..r_blk + zc];
                for p_j in 0..p_eq {
                    let j = eq_j * p_eq + p_j;
                    let mut vj = vec![0.0; k_zc];
                    for i in 0..n_p {
                        let zxi = &zx_list[i];
                        let ai = alpha[i];
                        let mut zx_dot = 0.0;
                        for ci in 0..zc {
                            let zval = zxi[ci][p_j];
                            vj[r_blk + ci] -= ai * zval;
                            zx_dot += zval * v_blk[ci];
                        }
                        let g1 = &g1_list[i];
                        for c in 0..k_zc {
                            vj[c] -= zx_dot * g1[c];
                        }
                    }
                    for v in &mut vj {
                        *v *= inv_np;
                    }
                    let d_col = mat_vec(&m2, &vj);
                    for r in 0..k_p {
                        d_wc[r][j] = -d_col[r];
                    }
                }
            }
            let dv2 = mat_mul(&d_wc, &v2);
            let dv1 = mat_mul(&d_wc, &var_theta1);
            let dv1dt = mat_mul(&dv1, &mat_transpose(&d_wc));
            let mut var2 = vec![vec![0.0; k_p]; k_p];
            for r in 0..k_p {
                for c in 0..k_p {
                    var2[r][c] = (v2[r][c] + dv2[r][c] + dv2[c][r]) * inv_np + dv1dt[r][c];
                }
            }
            symmetrize(&mut var2);
            var2
        } else {
            let mut v2s = vec![vec![0.0; k_p]; k_p];
            for r in 0..k_p {
                for c in 0..k_p {
                    v2s[r][c] = v2[r][c] * inv_np;
                }
            }
            v2s
        };
        (theta2, v_out, j_val, rank_w)
    };

    // Extract lag matrices A_1..A_p (a_mats[l][eq][src]).
    let mut a_mats = vec![vec![vec![0.0; k_eq]; k_eq]; lags];
    for eq in 0..k_eq {
        for src in 0..k_eq {
            for l in 0..lags {
                a_mats[l][eq][src] = theta[eq * p_eq + src * lags + l];
            }
        }
    }

    // Compute panel fixed effects u_i and residual covariance Sigma_u in levels on sample_mask.
    let mut u_panel: HashMap<PanelKey, Vec<f64>> = HashMap::new();
    let mut nu_rows: Vec<(PanelKey, Vec<f64>)> = Vec::new();
    for (pid, grid) in panel_grids.iter().enumerate() {
        let pk = ptm.panel_keys[pid].clone();
        let mut sum_nu = vec![0.0; k_eq];
        let mut cnt = 0usize;
        for (ti, r_opt) in grid.iter().enumerate() {
            let Some(r) = *r_opt else { continue };
            if !sample_mask[r] {
                continue;
            }
            let mut nu = vec![0.0; k_eq];
            for eq in 0..k_eq {
                let yv = val_at(grid, ti, spec.depvars[eq].1).unwrap_or(0.0);
                let mut xb = 0.0;
                let mut ci = 0usize;
                for (_, col) in &spec.depvars {
                    for l in 1..=lags {
                        let lv = ti
                            .checked_sub(l)
                            .and_then(|idx| val_at(grid, idx, *col))
                            .unwrap_or(0.0);
                        xb += theta[eq * p_eq + ci] * lv;
                        ci += 1;
                    }
                }
                for (_, col) in spec
                    .exog
                    .iter()
                    .chain(spec.endog.iter())
                    .chain(spec.predet.iter())
                {
                    let cv = val_at(grid, ti, *col).unwrap_or(0.0);
                    xb += theta[eq * p_eq + ci] * cv;
                    ci += 1;
                }
                nu[eq] = yv - xb;
                sum_nu[eq] += nu[eq];
            }
            nu_rows.push((pk.clone(), nu));
            cnt += 1;
        }
        if cnt > 0 {
            let u_vec: Vec<f64> = sum_nu.into_iter().map(|s| s / (cnt as f64)).collect();
            u_panel.insert(pk, u_vec);
        }
    }
    let mut sigma_u = vec![vec![0.0; k_eq]; k_eq];
    let dof_u = (n_obs as isize - p_eq as isize).max(1) as f64;
    for (pk, nu) in &nu_rows {
        let u = &u_panel[pk];
        for i in 0..k_eq {
            let ei = nu[i] - u[i];
            for j in i..k_eq {
                sigma_u[i][j] += ei * (nu[j] - u[j]);
            }
        }
    }
    for i in 0..k_eq {
        for j in i..k_eq {
            let v = sigma_u[i][j] / dof_u;
            sigma_u[i][j] = v;
            sigma_u[j][i] = v;
        }
    }

    let n_g = g_counts.len();
    let g_min = g_counts.values().copied().min().unwrap_or(0);
    let g_max = g_counts.values().copied().max().unwrap_or(0);
    let g_avg = if n_g > 0 {
        n_obs as f64 / n_g as f64
    } else {
        0.0
    };
    let df_j = k_zc.saturating_sub(k_p);
    let p_j = if df_j > 0 {
        chi2_sf(j_stat, df_j as f64)
    } else {
        f64::NAN
    };
    let inst_lag_lo = spec.minldep + 1;
    let inst_lag_hi = spec.maxldep.map(|ml| spec.minldep + ml);

    Ok(XtvarResult {
        spec: spec.clone(),
        theta,
        vcov,
        eq_reg_names,
        a_mats,
        sigma_u,
        u_panel,
        p_eq,
        k_eq,
        k: k_p,
        n_zc: zc,
        n_mc: k_zc,
        n_obs,
        n_g,
        n_clust: n_g,
        g_min,
        g_avg,
        g_max,
        tmin,
        tmax,
        maxldep_act,
        j_stat,
        df_j,
        p_j,
        rank_weight,
        sample_mask,
        inst_lag_lo,
        inst_lag_hi,
    })
}

/// Stored impulse-response set created by `irf create` after `xtvar`.
#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtIrfSet {
    pub name: String,
    pub depvars: Vec<String>,
    pub order: Vec<String>,
    pub steps: usize,
    pub clevel: f64,
    /// `[impulse][response][step]` = `(est, lo, hi)`.
    pub irf: Vec<Vec<Vec<(f64, f64, f64)>>>,
    pub oirf: Vec<Vec<Vec<(f64, f64, f64)>>>,
    pub cirf: Vec<Vec<Vec<(f64, f64, f64)>>>,
    pub coirf: Vec<Vec<Vec<(f64, f64, f64)>>>,
}

#[allow(clippy::type_complexity)]
fn eval_irf_point(
    a_mats: &[Vec<Vec<f64>>],
    chol: &[Vec<f64>],
    steps: usize,
) -> (
    Vec<Vec<Vec<f64>>>,
    Vec<Vec<Vec<f64>>>,
    Vec<Vec<Vec<f64>>>,
    Vec<Vec<Vec<f64>>>,
) {
    let p = a_mats.len();
    let k = a_mats[0].len();
    let mut psi = vec![vec![vec![0.0; k]; k]; steps + 1];
    for i in 0..k {
        psi[0][i][i] = 1.0;
    }
    for s in 1..=steps {
        let mut cur = vec![vec![0.0; k]; k];
        for l in 1..=p.min(s) {
            let prod = mat_mul(&a_mats[l - 1], &psi[s - l]);
            for i in 0..k {
                for j in 0..k {
                    cur[i][j] += prod[i][j];
                }
            }
        }
        psi[s] = cur;
    }
    let mut opsi = vec![vec![vec![0.0; k]; k]; steps + 1];
    let mut cpsi = vec![vec![vec![0.0; k]; k]; steps + 1];
    let mut copsi = vec![vec![vec![0.0; k]; k]; steps + 1];
    for s in 0..=steps {
        opsi[s] = mat_mul(&psi[s], chol);
        for i in 0..k {
            for j in 0..k {
                let prev_c = if s > 0 { cpsi[s - 1][i][j] } else { 0.0 };
                let prev_co = if s > 0 { copsi[s - 1][i][j] } else { 0.0 };
                cpsi[s][i][j] = prev_c + psi[s][i][j];
                copsi[s][i][j] = prev_co + opsi[s][i][j];
            }
        }
    }
    (psi, opsi, cpsi, copsi)
}

/// Compute simple, orthogonalized, cumulative, and cumulative orthogonalized IRFs
/// with delta-method confidence intervals after `xtvar`.
pub fn compute_xtvar_irf(
    res: &XtvarResult,
    name: String,
    steps: usize,
    order_opt: Option<&[String]>,
    clevel: f64,
) -> XtIrfSet {
    let k = res.k_eq;
    let lags = res.spec.lags;
    let depvars: Vec<String> = res.spec.depvars.iter().map(|(v, _)| v.clone()).collect();
    let order: Vec<String> = match order_opt {
        Some(o) if o.len() == k => o.to_vec(),
        _ => depvars.clone(),
    };
    let perm: Vec<usize> = order
        .iter()
        .map(|nm| {
            depvars
                .iter()
                .position(|d| d.eq_ignore_ascii_case(nm))
                .unwrap_or(0)
        })
        .collect();
    let mut sig_p = vec![vec![0.0; k]; k];
    for i in 0..k {
        for j in 0..k {
            sig_p[i][j] = res.sigma_u[perm[i]][perm[j]];
        }
    }
    let l_p = cholesky_lower(&sig_p);
    let mut chol = vec![vec![0.0; k]; k];
    for i in 0..k {
        for j in 0..k {
            chol[perm[i]][perm[j]] = l_p[i][j];
        }
    }

    let (psi0, opsi0, cpsi0, copsi0) = eval_irf_point(&res.a_mats, &chol, steps);

    // Parameter indices of the AR lag coefficients in `res.theta` / `res.vcov`.
    let mut ar_idxs: Vec<(usize, usize, usize, usize)> = Vec::new(); // (theta_idx, l, eq, src)
    for eq in 0..k {
        for src in 0..k {
            for l in 0..lags {
                ar_idxs.push((eq * res.p_eq + src * lags + l, l, eq, src));
            }
        }
    }
    let n_ar = ar_idxs.len();
    let eps = 1e-6;
    let mut v_ar = vec![vec![0.0; n_ar]; n_ar];
    for i in 0..n_ar {
        for j in 0..n_ar {
            v_ar[i][j] = res.vcov[ar_idxs[i].0][ar_idxs[j].0];
        }
    }

    let mut d_psi = vec![vec![vec![vec![0.0; n_ar]; steps + 1]; k]; k];
    let mut d_opsi = vec![vec![vec![vec![0.0; n_ar]; steps + 1]; k]; k];
    let mut d_cpsi = vec![vec![vec![vec![0.0; n_ar]; steps + 1]; k]; k];
    let mut d_copsi = vec![vec![vec![vec![0.0; n_ar]; steps + 1]; k]; k];

    let mut a_tmp = res.a_mats.clone();
    for (pi, &(_, l, eq, src)) in ar_idxs.iter().enumerate() {
        let orig = a_tmp[l][eq][src];
        a_tmp[l][eq][src] = orig + eps;
        let (pp, op, cp, cop) = eval_irf_point(&a_tmp, &chol, steps);
        a_tmp[l][eq][src] = orig - eps;
        let (pm, om, cm, com) = eval_irf_point(&a_tmp, &chol, steps);
        a_tmp[l][eq][src] = orig;
        let inv2e = 0.5 / eps;
        for s in 0..=steps {
            for resp in 0..k {
                for imp in 0..k {
                    d_psi[imp][resp][s][pi] = (pp[s][resp][imp] - pm[s][resp][imp]) * inv2e;
                    d_opsi[imp][resp][s][pi] = (op[s][resp][imp] - om[s][resp][imp]) * inv2e;
                    d_cpsi[imp][resp][s][pi] = (cp[s][resp][imp] - cm[s][resp][imp]) * inv2e;
                    d_copsi[imp][resp][s][pi] = (cop[s][resp][imp] - com[s][resp][imp]) * inv2e;
                }
            }
        }
    }

    // Standard normal critical value via bisection on normal_cdf.
    let target = 0.5 + 0.5 * (clevel / 100.0).clamp(0.01, 0.9999);
    let (mut lo_z, mut hi_z) = (0.0_f64, 5.0_f64);
    for _ in 0..50 {
        let mid = 0.5 * (lo_z + hi_z);
        if normal_cdf(mid) < target {
            lo_z = mid;
        } else {
            hi_z = mid;
        }
    }
    let z_crit = 0.5 * (lo_z + hi_z);

    // Sigma-uncertainty: derivative of the (original-order) Cholesky factor wrt vech(Sigma).
    let mut inv_perm = vec![0usize; k];
    for (i, &pi) in perm.iter().enumerate() {
        inv_perm[pi] = i;
    }
    // L^{-1} (lower triangular).
    let mut l_inv = vec![vec![0.0; k]; k];
    for c in 0..k {
        for i in c..k {
            let mut s = if i == c { 1.0 } else { 0.0 };
            for m in c..i {
                s -= l_p[i][m] * l_inv[m][c];
            }
            l_inv[i][c] = if l_p[i][i].abs() > 0.0 { s / l_p[i][i] } else { 0.0 };
        }
    }
    let vech: Vec<(usize, usize)> = (0..k).flat_map(|a| (0..=a).map(move |b| (a, b))).collect();
    let nv = vech.len();
    let n_obs_f = (res.n_obs as f64).max(1.0);
    let mut v_sig = vec![vec![0.0; nv]; nv];
    for (u, &(a, b)) in vech.iter().enumerate() {
        for (w, &(c, d)) in vech.iter().enumerate() {
            v_sig[u][w] = (res.sigma_u[a][c] * res.sigma_u[b][d]
                + res.sigma_u[a][d] * res.sigma_u[b][c])
                / n_obs_f;
        }
    }
    // d_chol[u][c][imp] in original ordering.
    let mut d_chol = vec![vec![vec![0.0; k]; k]; nv];
    for (u, &(a, b)) in vech.iter().enumerate() {
        let (ia, ib) = (inv_perm[a], inv_perm[b]);
        let mut ds = vec![vec![0.0; k]; k];
        ds[ia][ib] += 1.0;
        if ia != ib {
            ds[ib][ia] += 1.0;
        }
        // M = L^{-1} dS L^{-T}
        let lt: Vec<Vec<f64>> = (0..k).map(|i| (0..k).map(|j| l_inv[j][i]).collect()).collect();
        let m = mat_mul(&mat_mul(&l_inv, &ds), &lt);
        let mut phi = vec![vec![0.0; k]; k];
        for i in 0..k {
            for j in 0..=i {
                phi[i][j] = if i == j { 0.5 * m[i][j] } else { m[i][j] };
            }
        }
        let dl = mat_mul(&l_p, &phi);
        for i in 0..k {
            for j in 0..k {
                d_chol[u][perm[i]][perm[j]] = dl[i][j];
            }
        }
    }
    let sig_var = |ma: &[Vec<Vec<f64>>], imp: usize, resp: usize, s: usize| -> f64 {
        let g: Vec<f64> = (0..nv)
            .map(|u| (0..k).map(|c| ma[s][resp][c] * d_chol[u][c][imp]).sum::<f64>())
            .collect();
        let vg = mat_vec(&v_sig, &g);
        g.iter().zip(vg.iter()).map(|(a, b)| a * b).sum::<f64>()
    };

    let build_bands = |pt: &[Vec<Vec<f64>>],
                       jac: &[Vec<Vec<Vec<f64>>>],
                       sig_ma: Option<&[Vec<Vec<f64>>]>|
     -> Vec<Vec<Vec<(f64, f64, f64)>>> {
        let mut out = vec![vec![vec![(0.0, 0.0, 0.0); steps + 1]; k]; k];
        // All tensors are indexed in original `depvars` order; consumers look names up in `depvars`.
        for imp in 0..k {
            for resp in 0..k {
                for s in 0..=steps {
                    let est = pt[s][resp][imp];
                    let g = &jac[imp][resp][s];
                    let vg = mat_vec(&v_ar, g);
                    let mut var = g.iter().zip(vg.iter()).map(|(a, b)| a * b).sum::<f64>();
                    if let Some(ma) = sig_ma {
                        var += sig_var(ma, imp, resp, s);
                    }
                    let se = var.max(0.0).sqrt();
                    out[imp][resp][s] = (est, est - z_crit * se, est + z_crit * se);
                }
            }
        }
        out
    };

    XtIrfSet {
        name,
        depvars,
        order,
        steps,
        clevel,
        irf: build_bands(&psi0, &d_psi, None),
        oirf: build_bands(&opsi0, &d_opsi, Some(&psi0)),
        cirf: build_bands(&cpsi0, &d_cpsi, None),
        coirf: build_bands(&copsi0, &d_copsi, Some(&cpsi0)),
    }
}
