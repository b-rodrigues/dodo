//! Linear mixed-effects (`mixed` / `xtmixed`) exact ML/REML estimation,
//! covariance structures (including StataNow spatial residual covariance),
//! multilevel `pwscale()`, small-sample DF methods (Residual, Repeated, ANOVA,
//! Satterthwaite, Kenward–Roger), BLUPs, and within-cluster covariance.

use std::collections::{BTreeMap, HashMap};

use crate::dataset::{Cell, Dataset};
use crate::erm::cholesky_lower_mat;
use crate::errors::rc_err;
use crate::matrix::StataMatrix as Matrix;
use crate::regression::{
    chi2_sf, expand_rhs_design_with_cons, f_sf, invert_matrix, jacobi_eigen_symmetric,
    normal_inv_cdf, solve_linear_system, DesignTerm,
};

use super::parser::ParsedMeCommand;
use super::{
    DfMethod, IntMethod, MeCommand, MeFamily, MeFittedModel, MeGroupSummary, MeLink,
    MeResidualResult, MeVce, PwScale, ReCovResult, ReCovType, ResidualCovType, SpatialMetric,
};

const TWO_PI: f64 = std::f64::consts::TAU;

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct SubGroupRef {
    pub local_rows: Vec<usize>,
    /// Design matrix `m x q_eq`
    pub z: Vec<Vec<f64>>,
    /// For `R.var` blocks, maps each local column to its unique global factor key id
    pub r_keys: Vec<usize>,
    /// Live dataset lookup key (group path key, or cluster key for `R.var`)
    pub key: String,
    /// For exchangeable `R.var` blocks, ordered category keys matching columns `0..q`
    pub r_key_strings: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct ClusterReBlock {
    pub eq_idx: usize,
    pub q: usize,
    pub sub_groups: Vec<SubGroupRef>,
}

#[derive(Debug, Clone)]
pub struct MixedWeightNode {
    pub lvl_idx: usize,
    pub gid: usize,
    pub w: f64,
    pub obs: Vec<usize>,
    pub children: Vec<MixedWeightNode>,
}

#[derive(Debug, Clone)]
pub struct MixedWeightTree {
    pub root: MixedWeightNode,
    /// `[local_obs_a][lvl_idx]` -> concatenated RE design row for all equations at `lvl_idx`
    pub obs_z_by_lvl: Vec<Vec<Vec<f64>>>,
    /// `w1[a] * prod(w_ancestors)` for each cluster-local obs `a`
    pub obs_eff_w: Vec<f64>,
    pub lvl_eq_idxs: Vec<Vec<usize>>,
    pub lvl_q: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct ClusterData {
    pub id_label: String,
    pub id_num: Option<f64>,
    pub rows: Vec<usize>,
    pub local_idx: Vec<usize>,
    pub y: Vec<f64>,
    /// `n_i x p` fixed-effects design matrix (non-omitted columns only)
    pub x: Vec<Vec<f64>>,
    /// Level-1 weights (length `n_i`), scaled according to `pwscale` if applicable
    pub w1: Vec<f64>,
    /// Level-2 cluster weight (default 1.0)
    pub w2: f64,
    /// Optional time variable values per row
    pub t_vals: Option<Vec<f64>>,
    /// Optional mapped index into sorted `t_levels` for unstructured/banded/toeplitz
    pub t_idx: Option<Vec<usize>>,
    /// Optional `by()` group index per row
    pub by_ids: Option<Vec<usize>>,
    /// Optional precomputed pairwise distance matrix (`n_i x n_i`) for spatial kernels
    pub dist_mat: Option<Vec<Vec<f64>>>,
    /// Lowest-level residual panel IDs (`None` when top cluster is the lowest level)
    pub res_panel_ids: Option<Vec<usize>>,
    pub re_blocks: Vec<ClusterReBlock>,
    /// Exact recursive Schur-complement tree for 3+ level weighted nested models
    pub weight_tree: Option<MixedWeightTree>,
}

#[derive(Debug, Clone)]
pub struct ReParamLayout {
    pub eq_idx: usize,
    pub q: usize,
    pub cov_type: ReCovType,
    pub is_r_factor: bool,
    pub offset: usize,
    pub n_params: usize,
    pub fixed_mat: Option<Vec<Vec<f64>>>,
    pub pattern_mat: Option<Vec<Vec<i32>>>,
    pub pattern_map: Vec<i32>,
}

#[derive(Debug, Clone)]
pub struct ResParamLayout {
    pub cov_type: ResidualCovType,
    pub n_by: usize,
    pub n_t: usize,
    pub nugget: bool,
    pub offset: usize,
    pub n_params: usize,
    pub has_common_scale: bool,
    pub max_cluster_n: usize,
    /// True when `sigma_e^2` is NOT profiled out (e.g., `cov(fixed(M))`) and is stored as `lnsig_e` in the last residual param slot.
    pub explicit_scale_param: bool,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct MixedCache {
    pub clusters: Vec<ClusterData>,
    pub re_layouts: Vec<ReParamLayout>,
    pub res_layout: ResParamLayout,
    pub t_levels: Vec<f64>,
    pub by_labels: Vec<String>,
    /// Unconstrained optimization parameter vector (log-Cholesky / PACF / spatial log-scale)
    pub theta_opt: Vec<f64>,
    /// Total observations `N` (or weighted sum for `fweight`)
    pub n_obs_eff: f64,
    pub p_fe: usize,
    pub reml: bool,
    pub has_weights: bool,
    pub is_pweight: bool,
    pub non_omitted_fe_idx: Vec<usize>,
    /// Topmost grouping variable name (or `"_all"`)
    pub top_level_var: String,
    /// `by()` variable column if present
    pub by_col: Option<usize>,
    pub t_col: Option<usize>,
    pub coord_cols: Vec<usize>,
    pub spatial_metric: SpatialMetric,
    /// Full dataset `y` col
    pub y_col: usize,
    /// Original cluster-level `group_ids` aligned with `re_specs`
    pub re_eq_is_all: Vec<bool>,
    /// Whether `mixed` has any non-trivial RE/R structure
    pub has_random_structure: bool,
    /// Index of each level in `clusters` for `estat wcorrelation, at(var=val)`
    pub top_var_col: Option<usize>,
    /// Level-1 weight column (for residual weighting)
    pub w1_sum: f64,
    /// Profiled `sigma_e` (1.0 when `has_common_scale` is false)
    pub sigma_e: f64,
    /// Exact `(X' V^{-1} X)^{-1}` at the MLE/REML
    pub phi_fe: Vec<Vec<f64>>,
    /// Exact parameter vector in natural variance-covariance metric for DF computations
    pub nat_dim: usize,
}

// ---------------------------------------------------------------------------
// Small linear-algebra helpers
// ---------------------------------------------------------------------------

#[inline]
fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    if m == 0 {
        return Vec::new();
    }
    let k = a[0].len();
    let n = if b.is_empty() { 0 } else { b[0].len() };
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

#[inline]
fn mat_mul_t_left(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    // A^T * B
    if a.is_empty() {
        return Vec::new();
    }
    let m = a.len();
    let k = a[0].len();
    let n = if b.is_empty() { 0 } else { b[0].len() };
    let mut out = vec![vec![0.0; n]; k];
    for r in 0..m {
        for i in 0..k {
            let ari = a[r][i];
            if ari == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += ari * b[r][j];
            }
        }
    }
    out
}

#[inline]
fn mat_mul_t_right(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    // A * B^T
    let m = a.len();
    let n = b.len();
    if m == 0 || n == 0 {
        return vec![vec![0.0; n]; m];
    }
    let k = a[0].len();
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for j in 0..n {
            let mut s = 0.0;
            for r in 0..k {
                s += a[i][r] * b[j][r];
            }
            out[i][j] = s;
        }
    }
    out
}

#[inline]
fn mat_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; a.len()];
    for (i, row) in a.iter().enumerate() {
        let mut s = 0.0;
        for (j, &v) in row.iter().enumerate() {
            s += v * x[j];
        }
        out[i] = s;
    }
    out
}

#[inline]
fn mat_t_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    if a.is_empty() {
        return Vec::new();
    }
    let k = a[0].len();
    let mut out = vec![0.0; k];
    for (i, row) in a.iter().enumerate() {
        let xi = x[i];
        if xi == 0.0 {
            continue;
        }
        for (j, &v) in row.iter().enumerate() {
            out[j] += v * xi;
        }
    }
    out
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

#[inline]
fn trace(a: &[Vec<f64>]) -> f64 {
    (0..a.len()).map(|i| a[i][i]).sum()
}

fn symmetrize(a: &mut [Vec<f64>]) {
    let n = a.len();
    for i in 0..n {
        for j in (i + 1)..n {
            let v = 0.5 * (a[i][j] + a[j][i]);
            a[i][j] = v;
            a[j][i] = v;
        }
    }
}

/// Cholesky decomposition `A = L L^T`, returning `(L, log|A|)`.
fn chol_logdet(a: &[Vec<f64>]) -> Option<(Vec<Vec<f64>>, f64)> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    let mut logdet = 0.0;
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if sum <= 1e-15 || !sum.is_finite() {
                    return None;
                }
                let d = sum.sqrt();
                l[i][j] = d;
                logdet += 2.0 * d.ln();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    Some((l, logdet))
}

/// Solve `L x = b` (forward substitution).
fn solve_lower(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut x = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for j in 0..i {
            s -= l[i][j] * x[j];
        }
        x[i] = s / l[i][i];
    }
    x
}

/// Solve `L^T x = b` (back substitution).
fn solve_upper_from_lower(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= l[j][i] * x[j];
        }
        x[i] = s / l[i][i];
    }
    x
}

/// Solve `L L^T X = B` for matrix `B` (`n x m`).
fn chol_solve_mat(l: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let m = if b.is_empty() { 0 } else { b[0].len() };
    let mut out = vec![vec![0.0; m]; n];
    let mut col = vec![0.0; n];
    for j in 0..m {
        for i in 0..n {
            col[i] = b[i][j];
        }
        let y = solve_lower(l, &col);
        let x = solve_upper_from_lower(l, &y);
        for i in 0..n {
            out[i][j] = x[i];
        }
    }
    out
}

/// Invert SPD matrix given its lower Cholesky factor `L`.
fn chol_inv(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let mut id = vec![vec![0.0; n]; n];
    for i in 0..n {
        id[i][i] = 1.0;
    }
    let mut inv = chol_solve_mat(l, &id);
    symmetrize(&mut inv);
    inv
}

/// Symmetric generalized inverse (eigen-thresholded pseudoinverse).
fn pinv_symmetric(a: &[Vec<f64>], tol_rel: f64) -> Vec<Vec<f64>> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    let mut sym = a.to_vec();
    symmetrize(&mut sym);
    let (evals, evecs) = jacobi_eigen_symmetric(&sym);
    let max_ev = evals.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
    let thresh = max_ev * tol_rel;
    let mut out = vec![vec![0.0; n]; n];
    for k in 0..n {
        if evals[k].abs() > thresh {
            let inv_ev = 1.0 / evals[k];
            for i in 0..n {
                for j in 0..n {
                    out[i][j] += inv_ev * evecs[i][k] * evecs[j][k];
                }
            }
        }
    }
    symmetrize(&mut out);
    out
}

fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

fn logit_clamped(p: f64) -> f64 {
    let q = p.clamp(1e-6, 1.0 - 1e-6);
    (q / (1.0 - q)).ln()
}

fn spatial_distance(a: &[f64], b: &[f64], metric: &SpatialMetric) -> f64 {
    match metric {
        SpatialMetric::Euclidean | SpatialMetric::L2 => {
            let s: f64 = a.iter().zip(b.iter()).map(|(x, y)| (x - y).powi(2)).sum();
            s.sqrt()
        }
        SpatialMetric::EuclideanSquared | SpatialMetric::L2Squared => {
            a.iter().zip(b.iter()).map(|(x, y)| (x - y).powi(2)).sum()
        }
        SpatialMetric::L1 => a.iter().zip(b.iter()).map(|(x, y)| (x - y).abs()).sum(),
        SpatialMetric::Maximum => a
            .iter()
            .zip(b.iter())
            .map(|(x, y)| (x - y).abs())
            .fold(0.0_f64, f64::max),
        SpatialMetric::GreatCircle => {
            if a.len() >= 2 && b.len() >= 2 {
                let lat1 = a[0].to_radians();
                let lon1 = a[1].to_radians();
                let lat2 = b[0].to_radians();
                let lon2 = b[1].to_radians();
                let dlat = lat2 - lat1;
                let dlon = lon2 - lon1;
                let h = (dlat / 2.0).sin().powi(2)
                    + lat1.cos() * lat2.cos() * (dlon / 2.0).sin().powi(2);
                let c = 2.0 * h.sqrt().min(1.0).asin();
                6371.0088 * c
            } else {
                0.0
            }
        }
    }
}

/// Convert partial autocorrelations `pacf` in `(-1, 1)` to stationary AR(p)
/// coefficients `(phi_1..phi_p)` and autocorrelation sequence `rho[0..=max_lag]`
/// via Durbin–Levinson recursion.
fn pacf_to_ar_and_acf(pacf: &[f64], max_lag: usize) -> (Vec<f64>, Vec<f64>) {
    let p = pacf.len();
    let mut phi = vec![0.0; p];
    let mut prev = vec![0.0; p];
    for k in 0..p {
        let pk = pacf[k];
        phi[k] = pk;
        for j in 0..k {
            phi[j] = prev[j] - pk * prev[k - 1 - j];
        }
        prev.copy_from_slice(&phi);
    }
    // Exact Yule-Walker ACF for AR(p):
    // Solve (p+1)x(p+1) system for rho_0=1, rho_1..rho_p, then recur for lags > p.
    let mut acf = vec![0.0; max_lag + 1];
    acf[0] = 1.0;
    if p == 0 {
        return (phi, acf);
    }
    // Build p x p system for rho_1..rho_p: rho_k = sum_{j=1}^p phi_j * rho_{|k-j|}
    let mut a = vec![vec![0.0; p]; p];
    let mut b = vec![0.0; p];
    for k in 1..=p {
        a[k - 1][k - 1] += 1.0;
        for j in 1..=p {
            let diff = k.abs_diff(j);
            if diff == 0 {
                b[k - 1] += phi[j - 1];
            } else {
                a[k - 1][diff - 1] -= phi[j - 1];
            }
        }
    }
    let rho_init = solve_linear_system(&a, &b).unwrap_or_else(|_| vec![0.0; p]);
    let k_copy = p.min(max_lag);
    acf[1..=k_copy].copy_from_slice(&rho_init[..k_copy]);
    for k in (p + 1)..=max_lag {
        let mut s = 0.0;
        for j in 1..=p {
            s += phi[j - 1] * acf[k - j];
        }
        acf[k] = s;
    }
    (phi, acf)
}

/// Convert stationary AR(p) coefficients back to PACF (inverse Levinson-Durbin).
fn ar_to_pacf(phi_in: &[f64]) -> Vec<f64> {
    let p = phi_in.len();
    let mut a = phi_in.to_vec();
    let mut pacf = vec![0.0; p];
    for k in (0..p).rev() {
        let pk = a[k].clamp(-0.9999, 0.9999);
        pacf[k] = pk;
        if k > 0 {
            let denom = (1.0 - pk * pk).max(1e-12);
            let mut next = vec![0.0; k];
            for j in 0..k {
                next[j] = (a[j] + pk * a[k - 1 - j]) / denom;
            }
            a[..k].copy_from_slice(&next[..k]);
        }
    }
    pacf
}

/// Unpack RE covariance matrix `G_eq` (`q x q`) from unconstrained optimization vector `theta`.
fn unpack_re_cov(layout: &ReParamLayout, theta: &[f64]) -> Vec<Vec<f64>> {
    let q = layout.q;
    let slice = &theta[layout.offset..layout.offset + layout.n_params];
    match &layout.cov_type {
        ReCovType::Identity => {
            let v = (2.0 * slice[0].clamp(-20.0, 20.0)).exp();
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                g[i][i] = v;
            }
            g
        }
        ReCovType::Independent => {
            let mut g = vec![vec![0.0; q]; q];
            if layout.is_r_factor {
                let v = (2.0 * slice[0].clamp(-20.0, 20.0)).exp();
                for i in 0..q {
                    g[i][i] = v;
                }
            } else {
                for i in 0..q {
                    g[i][i] = (2.0 * slice[i].clamp(-20.0, 20.0)).exp();
                }
            }
            g
        }
        ReCovType::Exchangeable => {
            let v = (2.0 * slice[0].clamp(-20.0, 20.0)).exp();
            let lo = if q > 1 { -1.0 / (q as f64 - 1.0) + 1e-4 } else { -0.9999 };
            let hi = 1.0 - 1e-4;
            let rho = lo + (hi - lo) * sigmoid(slice[1].clamp(-20.0, 20.0));
            let c = v * rho;
            let mut g = vec![vec![c; q]; q];
            for i in 0..q {
                g[i][i] = v;
            }
            g
        }
        ReCovType::Unstructured => {
            // Log-Cholesky parameterization: L lower-triangular, diag(L) = exp(l_ii)
            let mut l = vec![vec![0.0; q]; q];
            let mut k = 0usize;
            for i in 0..q {
                l[i][i] = slice[k].clamp(-18.0, 18.0).exp();
                k += 1;
            }
            for i in 0..q {
                for j in 0..i {
                    l[i][j] = slice[k].clamp(-1e6, 1e6);
                    k += 1;
                }
            }
            mat_mul_t_right(&l, &l)
        }
        ReCovType::Fixed(_) => {
            let mut g = layout
                .fixed_mat
                .clone()
                .unwrap_or_else(|| vec![vec![0.0; q]; q]);
            if let Some(ref pat) = layout.pattern_mat {
                for i in 0..q {
                    for j in i..q {
                        let code = pat[i][j];
                        if code != 0 {
                            if let Some(pos) = layout.pattern_map.iter().position(|&c| c == code) {
                                let v = if i == j {
                                    (2.0 * slice[pos].clamp(-20.0, 20.0)).exp()
                                } else {
                                    slice[pos]
                                };
                                g[i][j] = v;
                                g[j][i] = v;
                            }
                        }
                    }
                }
            }
            g
        }
        ReCovType::Pattern(_) => {
            let pat = layout.pattern_mat.as_ref().unwrap();
            let mut g = vec![vec![0.0; q]; q];
            for i in 0..q {
                for j in i..q {
                    let code = pat[i][j];
                    if code != 0 {
                        if let Some(pos) = layout.pattern_map.iter().position(|&c| c == code) {
                            let is_diag_code = code > 0 && (0..q).any(|d| pat[d][d] == code);
                            let v = if i == j || is_diag_code {
                                (2.0 * slice[pos].clamp(-20.0, 20.0)).exp()
                            } else {
                                slice[pos]
                            };
                            g[i][j] = v;
                            g[j][i] = v;
                        }
                    }
                }
            }
            g
        }
    }
}

/// Square-root factor `L_G` such that `G = L_G L_G^T` (works even when variance -> 0).
fn re_cov_sqrt(g: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let q = g.len();
    if let Some(l) = cholesky_lower_mat(g) {
        return l;
    }
    let mut sym = g.to_vec();
    symmetrize(&mut sym);
    let (evals, evecs) = jacobi_eigen_symmetric(&sym);
    let mut l = vec![vec![0.0; q]; q];
    for j in 0..q {
        let s = evals[j].max(0.0).sqrt();
        for i in 0..q {
            l[i][j] = evecs[i][j] * s;
        }
    }
    l
}

/// Build residual covariance matrix `R_i` (`n_i x n_i`) for cluster `cl`.
/// When `res_layout.has_common_scale` is true, returns the normalized correlation/variance
/// matrix `R_tilde` (with residual scale `sigma_e^2` factored out).
fn build_cluster_r(
    cl: &ClusterData,
    layout: &ResParamLayout,
    theta: &[f64],
    metric: &SpatialMetric,
) -> Vec<Vec<f64>> {
    let n = cl.y.len();
    let eff_n = if layout.explicit_scale_param {
        layout.n_params.saturating_sub(1)
    } else {
        layout.n_params
    };
    let slice = &theta[layout.offset..layout.offset + eff_n];
    let pids = cl.res_panel_ids.as_deref();
    // Per-panel sequential observation positions when `t_vals` is omitted on 3+ level models
    let panel_pos: Option<Vec<usize>> = if cl.t_vals.is_none() {
        pids.map(|ps| {
            let mut counts: HashMap<usize, usize> = HashMap::new();
            ps.iter()
                .map(|&pid| {
                    let c = counts.entry(pid).or_insert(0);
                    let pos = *c;
                    *c += 1;
                    pos
                })
                .collect()
        })
    } else {
        None
    };
    let same_panel = |i: usize, j: usize| -> bool { pids.is_none_or(|ps| ps[i] == ps[j]) };
    let mut r_out = match &layout.cov_type {
        ResidualCovType::Independent => {
            let mut r = vec![vec![0.0; n]; n];
            if layout.n_by > 1 {
                let by_ids = cl.by_ids.as_ref().unwrap();
                for i in 0..n {
                    let b = by_ids[i];
                    let v = (2.0 * slice[b].clamp(-20.0, 20.0)).exp();
                    r[i][i] = v;
                }
            } else {
                for i in 0..n {
                    r[i][i] = 1.0;
                }
            }
            r
        }
        ResidualCovType::Exchangeable => {
            let max_n = layout.max_cluster_n.max(2) as f64;
            let lo = -1.0 / (max_n - 1.0) + 1e-4;
            let hi = 1.0 - 1e-4;
            let rho = lo + (hi - lo) * sigmoid(slice[0].clamp(-20.0, 20.0));
            let mut r = vec![vec![0.0; n]; n];
            for i in 0..n {
                r[i][i] = 1.0;
                for j in (i + 1)..n {
                    if same_panel(i, j) {
                        r[i][j] = rho;
                        r[j][i] = rho;
                    }
                }
            }
            r
        }
        ResidualCovType::Ar(p) => {
            let pacf: Vec<f64> = (0..*p)
                .map(|k| (slice[k].clamp(-12.0, 12.0)).tanh() * 0.9999)
                .collect();
            let t_vals = cl.t_vals.as_ref();
            let max_lag = if let Some(tv) = t_vals {
                let mut ml = *p;
                for i in 0..n {
                    for j in (i + 1)..n {
                        if !same_panel(i, j) {
                            continue;
                        }
                        let d = (tv[i] - tv[j]).abs().round() as usize;
                        if d > ml {
                            ml = d;
                        }
                    }
                }
                ml
            } else {
                n.max(*p)
            };
            let (_, acf) = pacf_to_ar_and_acf(&pacf, max_lag);
            let mut r = vec![vec![0.0; n]; n];
            for i in 0..n {
                r[i][i] = 1.0;
                for j in (i + 1)..n {
                    if !same_panel(i, j) {
                        continue;
                    }
                    let lag = if let Some(tv) = t_vals {
                        (tv[i] - tv[j]).abs().round() as usize
                    } else if let Some(ref ppos) = panel_pos {
                        ppos[j] - ppos[i]
                    } else {
                        j - i
                    };
                    let c = acf.get(lag).copied().unwrap_or(0.0);
                    r[i][j] = c;
                    r[j][i] = c;
                }
            }
            r
        }
        ResidualCovType::Ma(q) => {
            let mut ma = vec![1.0; q + 1];
            for k in 0..*q {
                ma[k + 1] = slice[k].clamp(-5.0, 5.0);
            }
            let denom: f64 = ma.iter().map(|v| v * v).sum();
            let t_vals = cl.t_vals.as_ref();
            let mut r = vec![vec![0.0; n]; n];
            for i in 0..n {
                r[i][i] = 1.0;
                for j in (i + 1)..n {
                    if !same_panel(i, j) {
                        continue;
                    }
                    let lag = if let Some(tv) = t_vals {
                        (tv[i] - tv[j]).abs().round() as usize
                    } else if let Some(ref ppos) = panel_pos {
                        ppos[j] - ppos[i]
                    } else {
                        j - i
                    };
                    let c = if lag <= *q {
                        let mut num = 0.0;
                        for idx in 0..=(*q - lag) {
                            num += ma[idx] * ma[idx + lag];
                        }
                        num / denom
                    } else {
                        0.0
                    };
                    r[i][j] = c;
                    r[j][i] = c;
                }
            }
            r
        }
        ResidualCovType::Unstructured => {
            let nt = layout.n_t;
            let mut l = vec![vec![0.0; nt]; nt];
            let mut k = 0usize;
            for i in 0..nt {
                l[i][i] = slice[k].clamp(-18.0, 18.0).exp();
                k += 1;
            }
            for i in 0..nt {
                for j in 0..i {
                    l[i][j] = slice[k].clamp(-1e6, 1e6);
                    k += 1;
                }
            }
            let full = mat_mul_t_right(&l, &l);
            let tidx = cl.t_idx.as_ref().unwrap();
            let mut r = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in i..n {
                    if i == j || same_panel(i, j) {
                        let v = full[tidx[i]][tidx[j]];
                        r[i][j] = v;
                        r[j][i] = v;
                    }
                }
            }
            r
        }
        ResidualCovType::Banded(order_opt) => {
            let nt = layout.n_t;
            let order = order_opt.unwrap_or(nt.saturating_sub(1));
            let mut full = vec![vec![0.0; nt]; nt];
            let mut k = 0usize;
            for i in 0..nt {
                full[i][i] = (2.0 * slice[k].clamp(-18.0, 18.0)).exp();
                k += 1;
            }
            for d in 1..=order.min(nt.saturating_sub(1)) {
                for i in 0..(nt - d) {
                    let c = slice[k];
                    full[i][i + d] = c;
                    full[i + d][i] = c;
                    k += 1;
                }
            }
            let tidx = cl.t_idx.as_ref().unwrap();
            let mut r = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in i..n {
                    if i == j || same_panel(i, j) {
                        let v = full[tidx[i]][tidx[j]];
                        r[i][j] = v;
                        r[j][i] = v;
                    }
                }
            }
            r
        }
        ResidualCovType::Toeplitz(order_opt) => {
            let order = order_opt.unwrap_or(1);
            let corrs: Vec<f64> = (0..order)
                .map(|k| slice[k].clamp(-12.0, 12.0).tanh() * 0.9999)
                .collect();
            let t_vals = cl.t_vals.as_ref();
            let mut r = vec![vec![0.0; n]; n];
            for i in 0..n {
                r[i][i] = 1.0;
                for j in (i + 1)..n {
                    if !same_panel(i, j) {
                        continue;
                    }
                    let lag = if let Some(tv) = t_vals {
                        (tv[i] - tv[j]).abs().round() as usize
                    } else if let Some(ref ppos) = panel_pos {
                        ppos[j] - ppos[i]
                    } else {
                        j - i
                    };
                    let c = if lag >= 1 && lag <= order { corrs[lag - 1] } else { 0.0 };
                    r[i][j] = c;
                    r[j][i] = c;
                }
            }
            r
        }
        ResidualCovType::Exponential => {
            let rho = sigmoid(slice[0].clamp(-20.0, 20.0)).clamp(1e-8, 1.0 - 1e-8);
            let t_vals = cl.t_vals.as_ref();
            let mut r = vec![vec![0.0; n]; n];
            for i in 0..n {
                r[i][i] = 1.0;
                for j in (i + 1)..n {
                    if !same_panel(i, j) {
                        continue;
                    }
                    let d = if let Some(tv) = t_vals {
                        (tv[i] - tv[j]).abs()
                    } else {
                        (j - i) as f64
                    };
                    let c = rho.powf(d);
                    r[i][j] = c;
                    r[j][i] = c;
                }
            }
            r
        }
        ResidualCovType::SpExponential
        | ResidualCovType::SpGaussian
        | ResidualCovType::SpSpherical
        | ResidualCovType::SpPower => {
            let _ = metric;
            let dmat = cl.dist_mat.as_ref().unwrap();
            let eta = if layout.nugget {
                sigmoid(slice[1].clamp(-20.0, 20.0)).clamp(0.0, 1.0 - 1e-8)
            } else {
                0.0
            };
            let mut r = vec![vec![0.0; n]; n];
            match layout.cov_type {
                ResidualCovType::SpExponential => {
                    let phi = slice[0].clamp(-20.0, 25.0).exp();
                    for i in 0..n {
                        r[i][i] = 1.0;
                        for j in (i + 1)..n {
                            if !same_panel(i, j) {
                                continue;
                            }
                            let c = (1.0 - eta) * (-dmat[i][j] / phi).exp();
                            r[i][j] = c;
                            r[j][i] = c;
                        }
                    }
                }
                ResidualCovType::SpGaussian => {
                    let phi = slice[0].clamp(-20.0, 25.0).exp();
                    for i in 0..n {
                        r[i][i] = 1.0;
                        for j in (i + 1)..n {
                            if !same_panel(i, j) {
                                continue;
                            }
                            let u = dmat[i][j] / phi;
                            let c = (1.0 - eta) * (-u * u).exp();
                            r[i][j] = c;
                            r[j][i] = c;
                        }
                    }
                }
                ResidualCovType::SpSpherical => {
                    let range = slice[0].clamp(-20.0, 25.0).exp();
                    for i in 0..n {
                        r[i][i] = 1.0;
                        for j in (i + 1)..n {
                            if !same_panel(i, j) {
                                continue;
                            }
                            let d = dmat[i][j];
                            let h = if d <= range {
                                let u = d / range;
                                (1.0 - 1.5 * u + 0.5 * u * u * u).max(0.0)
                            } else {
                                0.0
                            };
                            let c = (1.0 - eta) * h;
                            r[i][j] = c;
                            r[j][i] = c;
                        }
                    }
                }
                ResidualCovType::SpPower => {
                    let rho = sigmoid(slice[0].clamp(-20.0, 20.0)).clamp(1e-8, 1.0 - 1e-8);
                    for i in 0..n {
                        r[i][i] = 1.0;
                        for j in (i + 1)..n {
                            if !same_panel(i, j) {
                                continue;
                            }
                            let c = (1.0 - eta) * rho.powf(dmat[i][j]);
                            r[i][j] = c;
                            r[j][i] = c;
                        }
                    }
                }
                _ => unreachable!(),
            }
            r
        }
    };
    if layout.explicit_scale_param {
        let s2 = (2.0 * theta[layout.offset + layout.n_params - 1].clamp(-20.0, 20.0)).exp();
        for row in &mut r_out {
            for v in row.iter_mut() {
                *v *= s2;
            }
        }
    }
    r_out
}

/// Build cluster-level dense `Z_i` (`n_i x q_tot`) and block-diagonal `G_i` (`q_tot x q_tot`)
/// and return `(Z_i, L_G, G_i)`.
fn build_cluster_z_g(
    cl: &ClusterData,
    g_mats: &[Vec<Vec<f64>>],
) -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let n = cl.y.len();
    let mut total_q = 0usize;
    for blk in &cl.re_blocks {
        total_q += blk.sub_groups.len() * blk.q;
    }
    let mut z = vec![vec![0.0; total_q]; n];
    let mut g = vec![vec![0.0; total_q]; total_q];
    let mut lg = vec![vec![0.0; total_q]; total_q];
    let lg_mats: Vec<Vec<Vec<f64>>> = g_mats.iter().map(|gm| re_cov_sqrt(gm)).collect();

    let mut col_off = 0usize;
    for blk in &cl.re_blocks {
        let q = blk.q;
        let gm = &g_mats[blk.eq_idx];
        let lgm = &lg_mats[blk.eq_idx];
        for sg in &blk.sub_groups {
            for (r_loc, &obs_i) in sg.local_rows.iter().enumerate() {
                for j in 0..q {
                    z[obs_i][col_off + j] += sg.z[r_loc][j];
                }
            }
            for i in 0..q {
                for j in 0..q {
                    g[col_off + i][col_off + j] = gm[i][j];
                    lg[col_off + i][col_off + j] = lgm[i][j];
                }
            }
            col_off += q;
        }
    }
    (z, lg, g)
}

/// Apply `R_i^{-1}` to a matrix `A` (`n x m`). Uses fast diagonal division when `R_i` is diagonal.
struct ClusterRFactor {
    diag: Option<Vec<f64>>,
    chol: Option<Vec<Vec<f64>>>,
    logdet: f64,
}

impl ClusterRFactor {
    fn from_r(r: &[Vec<f64>], w1: &[f64], is_diag: bool) -> Option<Self> {
        let n = r.len();
        if is_diag {
            let mut d = vec![0.0; n];
            let mut ld = 0.0;
            for i in 0..n {
                let rii = r[i][i];
                let v = rii / w1[i].max(1e-15);
                if v <= 1e-15 || !v.is_finite() {
                    return None;
                }
                d[i] = v;
                // Under eq. (14) of [ME] mixed, w_i multiplies log f_1(y_i | u_j) directly,
                // so the log-determinant contribution is w_i * ln(r_ii) without -ln(w_i).
                ld += w1[i] * rii.ln();
            }
            Some(Self {
                diag: Some(d),
                chol: None,
                logdet: ld,
            })
        } else {
            let mut rw = r.to_vec();
            for i in 0..n {
                let s_i = w1[i].max(1e-15).sqrt();
                for j in 0..n {
                    let s_j = w1[j].max(1e-15).sqrt();
                    rw[i][j] /= s_i * s_j;
                }
            }
            let (l, ld) = chol_logdet(&rw)?;
            Some(Self {
                diag: None,
                chol: Some(l),
                logdet: ld,
            })
        }
    }

    fn solve_mat(&self, a: &[Vec<f64>]) -> Vec<Vec<f64>> {
        if let Some(ref d) = self.diag {
            let mut out = a.to_vec();
            for (i, row) in out.iter_mut().enumerate() {
                let inv = 1.0 / d[i];
                for v in row.iter_mut() {
                    *v *= inv;
                }
            }
            out
        } else {
            chol_solve_mat(self.chol.as_ref().unwrap(), a)
        }
    }

    fn solve_vec(&self, b: &[f64]) -> Vec<f64> {
        if let Some(ref d) = self.diag {
            b.iter().zip(d.iter()).map(|(&bi, &di)| bi / di).collect()
        } else {
            let l = self.chol.as_ref().unwrap();
            let y = solve_lower(l, b);
            solve_upper_from_lower(l, &y)
        }
    }

    fn solve_lower_vec(&self, b: &[f64]) -> Vec<f64> {
        if let Some(ref d) = self.diag {
            b.iter()
                .zip(d.iter())
                .map(|(&bi, &di)| bi / di.sqrt())
                .collect()
        } else {
            solve_lower(self.chol.as_ref().unwrap(), b)
        }
    }
}

struct EvalSummary {
    ll: f64,
    beta: Vec<f64>,
    sigma2: f64,
    phi: Vec<Vec<f64>>,
}

/// Exact bottom-up Gaussian Schur-complement reduction for a 3+ level weighted nested cluster.
/// Returns `(ld_root, q_root)` where variables are ordered `[X (0..p), -y (p)]`, so:
/// - `xt_vinv_x = q_root[0..p][0..p]`
/// - `xt_vinv_y = -q_root[0..p][p]`
/// - `yt_vinv_y = q_root[p][p]`
fn eval_weight_node(
    node: &MixedWeightNode,
    tree: &MixedWeightTree,
    cl: &ClusterData,
    lg_lvl_mats: &[Vec<Vec<f64>>],
    s2_inv: f64,
    s2_ld: f64,
) -> Option<(f64, Vec<Vec<f64>>)> {
    let p = cl.x.first().map(|r| r.len()).unwrap_or(0);
    let p1 = p + 1;
    let lvl = node.lvl_idx;
    let q_upto: usize = tree.lvl_q[..=lvl].iter().sum();
    let d_node = p1 + q_upto;
    let u_q = tree.lvl_q[lvl];
    let a_dim = d_node - u_q;

    let mut q_acc = vec![vec![0.0; d_node]; d_node];
    let mut ld_acc = 0.0;

    if node.children.is_empty() {
        let mut v = vec![0.0; d_node];
        for &a in &node.obs {
            let w1 = cl.w1[a].max(1e-12);
            for j in 0..p {
                v[j] = cl.x[a][j];
            }
            v[p] = -cl.y[a];
            let mut off = p1;
            for l in 0..=lvl {
                let zr = &tree.obs_z_by_lvl[a][l];
                for &zv in zr {
                    v[off] = zv;
                    off += 1;
                }
            }
            let scale = w1 * s2_inv;
            ld_acc += w1 * s2_ld;
            for i in 0..d_node {
                let vi = v[i] * scale;
                if vi == 0.0 {
                    continue;
                }
                for j in i..d_node {
                    q_acc[i][j] += vi * v[j];
                }
            }
        }
        for i in 0..d_node {
            for j in 0..i {
                q_acc[i][j] = q_acc[j][i];
            }
        }
    } else {
        for ch in &node.children {
            let (ld_c, q_c) = eval_weight_node(ch, tree, cl, lg_lvl_mats, s2_inv, s2_ld)?;
            ld_acc += ld_c;
            for i in 0..d_node {
                for j in 0..d_node {
                    q_acc[i][j] += q_c[i][j];
                }
            }
        }
    }

    let (ld_out, mut q_out) = if u_q == 0 {
        (ld_acc, q_acc)
    } else {
        let lg = &lg_lvl_mats[lvl];
        let mut q_uu_lg = vec![vec![0.0; u_q]; u_q];
        for i in 0..u_q {
            for k in 0..u_q {
                let qik = q_acc[a_dim + i][a_dim + k];
                if qik == 0.0 {
                    continue;
                }
                for j in 0..u_q {
                    q_uu_lg[i][j] += qik * lg[k][j];
                }
            }
        }
        let mut m = vec![vec![0.0; u_q]; u_q];
        for i in 0..u_q {
            for j in i..u_q {
                let mut s = if i == j { 1.0 } else { 0.0 };
                for k in 0..u_q {
                    s += lg[k][i] * q_uu_lg[k][j];
                }
                m[i][j] = s;
                m[j][i] = s;
            }
        }
        let (lm, ld_m) = chol_logdet(&m)?;
        let mut b = vec![vec![0.0; a_dim]; u_q];
        for i in 0..u_q {
            for k in 0..u_q {
                let lki = lg[k][i];
                if lki == 0.0 {
                    continue;
                }
                let q_row = &q_acc[a_dim + k];
                for j in 0..a_dim {
                    b[i][j] += lki * q_row[j];
                }
            }
        }
        let mut y_cols = vec![vec![0.0; u_q]; a_dim];
        let mut rhs = vec![0.0; u_q];
        for j in 0..a_dim {
            for i in 0..u_q {
                rhs[i] = b[i][j];
            }
            y_cols[j] = solve_lower(&lm, &rhs);
        }
        let mut q_aa = vec![vec![0.0; a_dim]; a_dim];
        for i in 0..a_dim {
            let yi = &y_cols[i];
            for j in i..a_dim {
                let yj = &y_cols[j];
                let mut s = 0.0;
                for k in 0..u_q {
                    s += yi[k] * yj[k];
                }
                let v = q_acc[i][j] - s;
                q_aa[i][j] = v;
                q_aa[j][i] = v;
            }
        }
        (ld_acc + ld_m, q_aa)
    };

    let w = node.w;
    if (w - 1.0).abs() > 1e-15 {
        for row in &mut q_out {
            for v in row.iter_mut() {
                *v *= w;
            }
        }
    }
    Some((ld_out * w, q_out))
}

fn build_lvl_lg_mats(tree: &MixedWeightTree, g_mats: &[Vec<Vec<f64>>]) -> Vec<Vec<Vec<f64>>> {
    let mut out = Vec::with_capacity(tree.lvl_q.len());
    for (lvl, eqs) in tree.lvl_eq_idxs.iter().enumerate() {
        let ql = tree.lvl_q[lvl];
        let mut lg = vec![vec![0.0; ql]; ql];
        let mut off = 0usize;
        for &ei in eqs {
            let lgm = re_cov_sqrt(&g_mats[ei]);
            let qe = lgm.len();
            for i in 0..qe {
                for j in 0..qe {
                    lg[off + i][off + j] = lgm[i][j];
                }
            }
            off += qe;
        }
        out.push(lg);
    }
    out
}

fn build_weight_subtree(
    lvl_idx: usize,
    local_obs: &[usize],
    cl_loc_idx: &[usize],
    row_group_ids: &[Vec<usize>],
    sg_weights: &[HashMap<usize, f64>],
    n_lvls: usize,
) -> Vec<MixedWeightNode> {
    let mut grouped: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &a in local_obs {
        let gid = row_group_ids[lvl_idx][cl_loc_idx[a]];
        grouped.entry(gid).or_default().push(a);
    }
    let is_leaf = lvl_idx + 1 >= n_lvls;
    let mut nodes = Vec::with_capacity(grouped.len());
    for (gid, list) in grouped {
        let w = sg_weights
            .get(lvl_idx)
            .and_then(|m| m.get(&gid).copied())
            .unwrap_or(1.0);
        if is_leaf {
            nodes.push(MixedWeightNode {
                lvl_idx,
                gid,
                w,
                obs: list,
                children: Vec::new(),
            });
        } else {
            let children = build_weight_subtree(
                lvl_idx + 1,
                &list,
                cl_loc_idx,
                row_group_ids,
                sg_weights,
                n_lvls,
            );
            nodes.push(MixedWeightNode {
                lvl_idx,
                gid,
                w,
                obs: Vec::new(),
                children,
            });
        }
    }
    nodes
}

fn fill_obs_eff_w(node: &MixedWeightNode, anc_w: f64, cl_w1: &[f64], out: &mut [f64]) {
    let cur_w = anc_w * node.w;
    if node.children.is_empty() {
        for &a in &node.obs {
            out[a] = cl_w1[a] * cur_w;
        }
    } else {
        for ch in &node.children {
            fill_obs_eff_w(ch, cur_w, cl_w1, out);
        }
    }
}

/// Evaluate exact profiled ML or REML log-likelihood at `theta`.
/// If `explicit_sigma2` is `Some(s2)`, evaluates unprofiled log-likelihood with fixed `sigma_e^2 = s2`
/// (and `G` scaled directly without dividing by `sigma_e^2`, used for exact OIM Hessian).
fn eval_mixed_ll(
    cache: &MixedCache,
    theta: &[f64],
    explicit_sigma2: Option<f64>,
    override_beta: Option<&[f64]>,
) -> Option<EvalSummary> {
    let p = cache.p_fe;
    let is_diag_r = matches!(cache.res_layout.cov_type, ResidualCovType::Independent);
    let g_mats: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| unpack_re_cov(lay, theta))
        .collect();

    let use_profile = cache.res_layout.has_common_scale && explicit_sigma2.is_none();
    let s2_mult = explicit_sigma2.unwrap_or(1.0);

    let mut xvx = vec![vec![0.0; p]; p];
    let mut xvy = vec![0.0; p];
    let mut yvy = 0.0;
    let mut sum_logdet = 0.0;
    let mut sum_w2 = 0.0;

    // For weighted LL accumulation with override_beta
    let mut sum_quad_override = 0.0;

    for cl in &cache.clusters {
        if let Some(ref tree) = cl.weight_tree {
            let lg_lvl_mats = build_lvl_lg_mats(tree, &g_mats);
            let (s2_inv, s2_ld) = if !use_profile && cache.res_layout.has_common_scale {
                (1.0 / s2_mult.max(1e-18), s2_mult.max(1e-18).ln())
            } else {
                (1.0, 0.0)
            };
            let (ld_root, q_root) =
                eval_weight_node(&tree.root, tree, cl, &lg_lvl_mats, s2_inv, s2_ld)?;
            sum_logdet += ld_root;
            for j in 0..p {
                xvy[j] += -q_root[j][p];
                for k in 0..p {
                    xvx[j][k] += q_root[j][k];
                }
            }
            yvy += q_root[p][p];
            if let Some(b_ov) = override_beta {
                let mut v = Vec::with_capacity(p + 1);
                v.extend_from_slice(b_ov);
                v.push(1.0);
                for i in 0..=p {
                    for j in 0..=p {
                        sum_quad_override += v[i] * q_root[i][j] * v[j];
                    }
                }
            }
            continue;
        }
        let w2 = cl.w2;
        sum_w2 += w2;
        let n = cl.y.len();
        let mut r_mat = build_cluster_r(cl, &cache.res_layout, theta, &cache.spatial_metric);
        if !use_profile && cache.res_layout.has_common_scale {
            for row in &mut r_mat {
                for v in row.iter_mut() {
                    *v *= s2_mult;
                }
            }
        }
        let rfac = ClusterRFactor::from_r(&r_mat, &cl.w1, is_diag_r)?;

        // Build X and y augmented matrix [X | y]
        let mut xy = vec![vec![0.0; p + 1]; n];
        for i in 0..n {
            for j in 0..p {
                xy[i][j] = cl.x[i][j];
            }
            xy[i][p] = cl.y[i];
        }

        let (z, lg, _g) = build_cluster_z_g(cl, &g_mats);
        let q = lg.len();
        let logdet_v: f64;
        let vinv_xy: Vec<Vec<f64>>;

        if q == 0 {
            logdet_v = rfac.logdet;
            vinv_xy = rfac.solve_mat(&xy);
        } else {
            // Square-root Woodbury: H = I_q + L_G^T Z^T R^{-1} Z L_G
            let rinv_z = rfac.solve_mat(&z);
            let rinv_xy = rfac.solve_mat(&xy);
            let zlg = mat_mul(&z, &lg);
            let rinv_zlg = mat_mul(&rinv_z, &lg);
            let mut h = mat_mul_t_left(&zlg, &rinv_zlg);
            for i in 0..q {
                h[i][i] += 1.0;
            }
            symmetrize(&mut h);
            let (lh, ld_h) = chol_logdet(&h)?;
            logdet_v = rfac.logdet + ld_h;
            let rhs = mat_mul_t_left(&zlg, &rinv_xy);
            let sol = chol_solve_mat(&lh, &rhs);
            let corr = mat_mul(&rinv_zlg, &sol);
            vinv_xy = rinv_xy
                .iter()
                .zip(corr.iter())
                .map(|(a, b)| a.iter().zip(b.iter()).map(|(x, y)| x - y).collect())
                .collect();
        }

        sum_logdet += w2 * logdet_v;
        // Accumulate w2 * [X|y]^T V^{-1} [X|y]
        for i in 0..n {
            let yi = cl.y[i];
            yvy += w2 * yi * vinv_xy[i][p];
            for j in 0..p {
                let xij = cl.x[i][j];
                if xij == 0.0 {
                    continue;
                }
                xvy[j] += w2 * xij * vinv_xy[i][p];
                for k in 0..p {
                    xvx[j][k] += w2 * xij * vinv_xy[i][k];
                }
            }
        }
        if let Some(b_ov) = override_beta {
            for i in 0..n {
                let mut ri = cl.y[i];
                for j in 0..p {
                    ri -= cl.x[i][j] * b_ov[j];
                }
                let mut vri = vinv_xy[i][p];
                for j in 0..p {
                    vri -= vinv_xy[i][j] * b_ov[j];
                }
                sum_quad_override += w2 * ri * vri;
            }
        }
    }

    let _ = sum_w2;
    symmetrize(&mut xvx);
    let (beta, phi, logdet_xvx) = if p > 0 {
        let (lx, ld_x) = chol_logdet(&xvx)?;
        let phi_m = chol_inv(&lx);
        let b = if let Some(b_ov) = override_beta {
            b_ov.to_vec()
        } else {
            mat_vec(&phi_m, &xvy)
        };
        (b, phi_m, ld_x)
    } else {
        (Vec::new(), Vec::new(), 0.0)
    };

    let q_quad = if override_beta.is_some() {
        sum_quad_override.max(1e-18)
    } else {
        let mut qv = yvy;
        for j in 0..p {
            qv -= beta[j] * xvy[j];
        }
        qv.max(1e-18)
    };

    let n_eff = cache.n_obs_eff;
    let (ll, sigma2) = if use_profile {
        if cache.reml {
            let dof = (n_eff - p as f64).max(1.0);
            let s2 = (q_quad / dof).max(1e-18);
            let val = -0.5 * (dof * TWO_PI.ln() + dof + dof * s2.ln() + sum_logdet + logdet_xvx);
            (val, s2)
        } else {
            let s2 = (q_quad / n_eff.max(1.0)).max(1e-18);
            let val = -0.5 * (n_eff * TWO_PI.ln() + n_eff + n_eff * s2.ln() + sum_logdet);
            (val, s2)
        }
    } else if cache.reml {
        let dof = (n_eff - p as f64).max(1.0);
        let val = -0.5 * (dof * TWO_PI.ln() + q_quad + sum_logdet + logdet_xvx);
        (val, explicit_sigma2.unwrap_or(1.0))
    } else {
        let val = -0.5 * (n_eff * TWO_PI.ln() + q_quad + sum_logdet);
        (val, explicit_sigma2.unwrap_or(1.0))
    };

    if !ll.is_finite() {
        return None;
    }
    let phi_out = if use_profile {
        phi.iter()
            .map(|r| r.iter().map(|&v| v * sigma2).collect())
            .collect()
    } else {
        phi
    };
    Some(EvalSummary {
        ll,
        beta,
        sigma2,
        phi: phi_out,
    })
}

// ---------------------------------------------------------------------------
// BFGS + Powell-style line-search optimizer for unconstrained `theta`
// ---------------------------------------------------------------------------

fn bfgs_maximize<F>(x0: &[f64], max_iter: usize, tol: f64, f: &F) -> (Vec<f64>, f64, usize)
where
    F: Fn(&[f64]) -> Option<f64>,
{
    let k = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x).unwrap_or(-1e300);
    if k == 0 {
        return (x, fx, 0);
    }

    let grad = |pt: &[f64]| -> Option<Vec<f64>> {
        let mut g = vec![0.0; k];
        for i in 0..k {
            let h = 1e-5 * (1.0 + pt[i].abs());
            let mut xp = pt.to_vec();
            let mut xm = pt.to_vec();
            xp[i] += h;
            xm[i] -= h;
            let fp = f(&xp)?;
            let fm = f(&xm)?;
            g[i] = (fp - fm) / (2.0 * h);
        }
        Some(g)
    };

    let mut g = match grad(&x) {
        Some(gv) => gv,
        None => return (x, fx, 0),
    };
    let mut h_inv = vec![vec![0.0; k]; k];
    for i in 0..k {
        h_inv[i][i] = 1.0;
    }

    let mut iters = 0usize;
    for iter in 0..max_iter {
        iters = iter + 1;
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < tol {
            break;
        }
        // Ascent direction d = H_inv * g
        let mut d = mat_vec(&h_inv, &g);
        let mut gd = dot(&g, &d);
        if gd <= 0.0 || !gd.is_finite() {
            d = g.clone();
            h_inv = vec![vec![0.0; k]; k];
            for i in 0..k {
                h_inv[i][i] = 1.0;
            }
            gd = dot(&g, &d);
        }
        // Limit step norm for numerical safety
        let dnorm = d.iter().map(|v| v * v).sum::<f64>().sqrt();
        if dnorm > 5.0 {
            let scale = 5.0 / dnorm;
            for v in &mut d {
                *v *= scale;
            }
            gd *= scale;
        }

        // Backtracking Armijo line search
        let mut alpha = 1.0;
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..35 {
            let cand: Vec<f64> = x
                .iter()
                .zip(d.iter())
                .map(|(xi, di)| (xi + alpha * di).clamp(-1e6, 1e6))
                .collect();
            if let Some(fc) = f(&cand) {
                if fc >= fx + 1e-4 * alpha * gd {
                    x_new = cand;
                    f_new = fc;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Try simple coordinate ascent fallback before giving up
            let mut improved = false;
            for i in 0..k {
                for &step in &[0.05, -0.05, 0.005, -0.005] {
                    let mut cand = x.clone();
                    cand[i] = (cand[i] + step).clamp(-1e6, 1e6);
                    if let Some(fc) = f(&cand) {
                        if fc > fx + 1e-10 {
                            x = cand;
                            fx = fc;
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if !improved {
                break;
            }
            if let Some(gn) = grad(&x) {
                g = gn;
            }
            continue;
        }

        let s: Vec<f64> = x_new.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let snorm = s.iter().map(|v| v * v).sum::<f64>().sqrt();
        let f_diff = (f_new - fx).abs();
        x = x_new;
        fx = f_new;
        if snorm < 1e-8 && f_diff < 1e-10 {
            break;
        }
        let g_new = match grad(&x) {
            Some(gv) => gv,
            None => break,
        };
        // BFGS update for maximization: y = g - g_new (since we maximize f, minimize -f)
        let y: Vec<f64> = g.iter().zip(g_new.iter()).map(|(a, b)| a - b).collect();
        let sy = dot(&s, &y);
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            let hy = mat_vec(&h_inv, &y);
            let yhy = dot(&y, &hy);
            let fac = (1.0 + rho * yhy) * rho;
            for i in 0..k {
                for j in 0..k {
                    h_inv[i][j] += fac * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
            symmetrize(&mut h_inv);
        }
        g = g_new;
    }
    (x, fx, iters)
}

/// Simple Nelder-Mead polish for small-dimensional spatial/residual problems.
fn nelder_mead_maximize<F>(x0: &[f64], max_iter: usize, f: &F) -> (Vec<f64>, f64)
where
    F: Fn(&[f64]) -> Option<f64>,
{
    let n = x0.len();
    if n == 0 || n > 10 {
        return (x0.to_vec(), f(x0).unwrap_or(-1e300));
    }
    let mut simplex: Vec<(Vec<f64>, f64)> = Vec::with_capacity(n + 1);
    simplex.push((x0.to_vec(), f(x0).unwrap_or(-1e300)));
    for i in 0..n {
        let mut v = x0.to_vec();
        v[i] += if v[i].abs() > 0.1 { 0.25 * v[i].abs() } else { 0.25 };
        let fv = f(&v).unwrap_or(-1e300);
        simplex.push((v, fv));
    }
    for _ in 0..max_iter {
        simplex.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let spread = (simplex[0].1 - simplex[n].1).abs();
        if spread < 1e-10 {
            break;
        }
        let mut centroid = vec![0.0; n];
        for s in simplex.iter().take(n) {
            for j in 0..n {
                centroid[j] += s.0[j];
            }
        }
        for v in &mut centroid {
            *v /= n as f64;
        }
        let xr: Vec<f64> = (0..n)
            .map(|j| (centroid[j] + (centroid[j] - simplex[n].0[j])).clamp(-1e6, 1e6))
            .collect();
        let fr = f(&xr).unwrap_or(-1e300);
        if fr > simplex[0].1 {
            let xe: Vec<f64> = (0..n)
                .map(|j| (centroid[j] + 2.0 * (xr[j] - centroid[j])).clamp(-1e6, 1e6))
                .collect();
            let fe = f(&xe).unwrap_or(-1e300);
            if fe > fr {
                simplex[n] = (xe, fe);
            } else {
                simplex[n] = (xr, fr);
            }
        } else if fr > simplex[n - 1].1 {
            simplex[n] = (xr, fr);
        } else {
            let xc: Vec<f64> = (0..n)
                .map(|j| (centroid[j] + 0.5 * (simplex[n].0[j] - centroid[j])).clamp(-1e6, 1e6))
                .collect();
            let fc = f(&xc).unwrap_or(-1e300);
            if fc > simplex[n].1 {
                simplex[n] = (xc, fc);
            } else {
                let best = simplex[0].0.clone();
                for s in simplex.iter_mut().skip(1) {
                    for j in 0..n {
                        s.0[j] = 0.5 * (best[j] + s.0[j]);
                    }
                    s.1 = f(&s.0).unwrap_or(-1e300);
                }
            }
        }
    }
    simplex.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
    simplex.into_iter().next().unwrap()
}

// ---------------------------------------------------------------------------
// Conversion between optimization metric and Stata estimation metric
// ---------------------------------------------------------------------------

/// Return `(stata_vec, eqs, names)` for all variance/residual parameters in estimation metric.
/// Stata convention:
/// - RE level `lvl` (`1_1`, `1_2`, ...): `lns<lvl>_<j>:_cons`, `atr<lvl>_<i>_<j>:_cons`
/// - Residual: `lnsig_e:_cons` (or `lnsig_e_b:_cons`), `r_ar1:_cons`, `lnphi:_cons`, etc.
fn build_est_metric_params(
    cache: &MixedCache,
    theta_opt: &[f64],
    sigma_e: f64,
) -> (Vec<f64>, Vec<String>, Vec<String>, Vec<Vec<usize>>, Vec<usize>) {
    let mut vals = Vec::new();
    let mut eqs = Vec::new();
    let mut names = Vec::new();
    let mut re_indices = Vec::with_capacity(cache.re_layouts.len());
    let mut res_indices = Vec::new();

    let s2_scale = if cache.res_layout.has_common_scale {
        sigma_e * sigma_e
    } else {
        1.0
    };
    let ln_s = if cache.res_layout.has_common_scale {
        sigma_e.max(1e-12).ln()
    } else if cache.res_layout.explicit_scale_param {
        theta_opt[cache.res_layout.offset + cache.res_layout.n_params - 1]
    } else {
        0.0
    };

    for (idx, lay) in cache.re_layouts.iter().enumerate() {
        let mut g = unpack_re_cov(lay, theta_opt);
        for row in &mut g {
            for v in row.iter_mut() {
                *v *= s2_scale;
            }
        }
        let mut idxs = Vec::new();
        let lvl = idx + 1;
        match &lay.cov_type {
            ReCovType::Identity => {
                let sd = g[0][0].max(1e-18).sqrt();
                idxs.push(vals.len());
                vals.push(sd.ln());
                eqs.push(format!("lns{lvl}_1_1"));
                names.push("_cons".to_string());
            }
            ReCovType::Independent => {
                if lay.is_r_factor {
                    let sd = g[0][0].max(1e-18).sqrt();
                    idxs.push(vals.len());
                    vals.push(sd.ln());
                    eqs.push(format!("lns{lvl}_1_1"));
                    names.push("_cons".to_string());
                } else {
                    for j in 0..lay.q {
                        let sd = g[j][j].max(1e-18).sqrt();
                        idxs.push(vals.len());
                        vals.push(sd.ln());
                        eqs.push(format!("lns{lvl}_1_{}", j + 1));
                        names.push("_cons".to_string());
                    }
                }
            }
            ReCovType::Exchangeable => {
                let sd = g[0][0].max(1e-18).sqrt();
                let rho = if lay.q > 1 && g[0][0] > 1e-18 {
                    (g[0][1] / g[0][0]).clamp(-0.999999, 0.999999)
                } else {
                    0.0
                };
                idxs.push(vals.len());
                vals.push(sd.ln());
                eqs.push(format!("lns{lvl}_1_1"));
                names.push("_cons".to_string());
                idxs.push(vals.len());
                vals.push(rho.atanh());
                eqs.push(format!("atr{lvl}_1_1_2"));
                names.push("_cons".to_string());
            }
            ReCovType::Unstructured => {
                for j in 0..lay.q {
                    let sd = g[j][j].max(1e-18).sqrt();
                    idxs.push(vals.len());
                    vals.push(sd.ln());
                    eqs.push(format!("lns{lvl}_1_{}", j + 1));
                    names.push("_cons".to_string());
                }
                for i in 0..lay.q {
                    for j in (i + 1)..lay.q {
                        let denom = (g[i][i] * g[j][j]).max(1e-24).sqrt();
                        let rho = (g[i][j] / denom).clamp(-0.999999, 0.999999);
                        idxs.push(vals.len());
                        vals.push(rho.atanh());
                        eqs.push(format!("atr{lvl}_1_{}_{}", i + 1, j + 1));
                        names.push("_cons".to_string());
                    }
                }
            }
            ReCovType::Fixed(_) | ReCovType::Pattern(_) => {
                if let Some(ref pat) = lay.pattern_mat {
                    for (k, &code) in lay.pattern_map.iter().enumerate() {
                        let mut found_diag = None;
                        let mut found_off = None;
                        for i in 0..lay.q {
                            for j in 0..lay.q {
                                if pat[i][j] == code {
                                    if i == j {
                                        found_diag = Some(g[i][i].max(1e-18).sqrt().ln());
                                    } else if found_off.is_none() {
                                        found_off = Some(g[i][j]);
                                    }
                                }
                            }
                        }
                        let v = found_diag.or(found_off).unwrap_or(theta_opt[lay.offset + k]);
                        idxs.push(vals.len());
                        vals.push(v);
                        eqs.push(format!("pat{lvl}_{}", k + 1));
                        names.push("_cons".to_string());
                    }
                } else {
                    for k in 0..lay.n_params {
                        let v = theta_opt[lay.offset + k];
                        idxs.push(vals.len());
                        vals.push(v);
                        eqs.push(format!("pat{lvl}_{}", k + 1));
                        names.push("_cons".to_string());
                    }
                }
            }
        }
        re_indices.push(idxs);
    }

    // Residual parameters
    let rl = &cache.res_layout;
    let rslice = &theta_opt[rl.offset..rl.offset + rl.n_params];
    match &rl.cov_type {
        ResidualCovType::Independent => {
            if rl.n_by > 1 {
                for b in 0..rl.n_by {
                    res_indices.push(vals.len());
                    vals.push(rslice[b]);
                    eqs.push(format!("lnsig_e_{}", b + 1));
                    names.push("_cons".to_string());
                }
            } else {
                res_indices.push(vals.len());
                vals.push(ln_s);
                eqs.push("lnsig_e".to_string());
                names.push("_cons".to_string());
            }
        }
        ResidualCovType::Exchangeable => {
            res_indices.push(vals.len());
            vals.push(ln_s);
            eqs.push("lnsig_e".to_string());
            names.push("_cons".to_string());
            let max_n = rl.max_cluster_n.max(2) as f64;
            let lo = -1.0 / (max_n - 1.0) + 1e-4;
            let rho = (lo + (1.0 - 1e-4 - lo) * sigmoid(rslice[0])).clamp(-0.999999, 0.999999);
            res_indices.push(vals.len());
            vals.push(rho.atanh());
            eqs.push("r_atr1".to_string());
            names.push("_cons".to_string());
        }
        ResidualCovType::Ar(p) => {
            let pacf: Vec<f64> = (0..*p).map(|k| rslice[k].tanh() * 0.9999).collect();
            let (phis, _) = pacf_to_ar_and_acf(&pacf, *p);
            for (k, &ph) in phis.iter().enumerate() {
                res_indices.push(vals.len());
                vals.push(ph);
                eqs.push(format!("r_phi{}", k + 1));
                names.push("_cons".to_string());
            }
            res_indices.push(vals.len());
            vals.push(ln_s);
            eqs.push("lnsig_e".to_string());
            names.push("_cons".to_string());
        }
        ResidualCovType::Ma(q) => {
            for k in 0..*q {
                res_indices.push(vals.len());
                vals.push(rslice[k]);
                eqs.push(format!("r_ma{}", k + 1));
                names.push("_cons".to_string());
            }
            res_indices.push(vals.len());
            vals.push(ln_s);
            eqs.push("lnsig_e".to_string());
            names.push("_cons".to_string());
        }
        ResidualCovType::Unstructured => {
            let nt = rl.n_t;
            let mut l = vec![vec![0.0; nt]; nt];
            let mut k = 0usize;
            for i in 0..nt {
                l[i][i] = rslice[k].exp();
                k += 1;
            }
            for i in 0..nt {
                for j in 0..i {
                    l[i][j] = rslice[k];
                    k += 1;
                }
            }
            let full = mat_mul_t_right(&l, &l);
            for i in 0..nt {
                res_indices.push(vals.len());
                vals.push(full[i][i].max(1e-18).sqrt().ln());
                eqs.push(format!("r_lns{}", i + 1));
                names.push("_cons".to_string());
            }
            for i in 0..nt {
                for j in (i + 1)..nt {
                    let denom = (full[i][i] * full[j][j]).max(1e-24).sqrt();
                    let rho = (full[i][j] / denom).clamp(-0.999999, 0.999999);
                    res_indices.push(vals.len());
                    vals.push(rho.atanh());
                    eqs.push(format!("r_atr{}_{}", i + 1, j + 1));
                    names.push("_cons".to_string());
                }
            }
        }
        ResidualCovType::Banded(order_opt) => {
            let nt = rl.n_t;
            let order = order_opt.unwrap_or(nt.saturating_sub(1));
            for i in 0..nt {
                res_indices.push(vals.len());
                vals.push(rslice[i]);
                eqs.push(format!("r_lns{}", i + 1));
                names.push("_cons".to_string());
            }
            let mut k = nt;
            for d in 1..=order.min(nt.saturating_sub(1)) {
                for i in 0..(nt - d) {
                    res_indices.push(vals.len());
                    vals.push(rslice[k]);
                    eqs.push(format!("r_cov{}_{}", i + 1, i + d + 1));
                    names.push("_cons".to_string());
                    k += 1;
                }
            }
        }
        ResidualCovType::Toeplitz(order_opt) => {
            let order = order_opt.unwrap_or(1);
            for k in 0..order {
                res_indices.push(vals.len());
                vals.push((rslice[k].tanh() * 0.9999).atanh());
                eqs.push(format!("r_atr{}", k + 1));
                names.push("_cons".to_string());
            }
            res_indices.push(vals.len());
            vals.push(ln_s);
            eqs.push("lnsig_e".to_string());
            names.push("_cons".to_string());
        }
        ResidualCovType::Exponential => {
            let rho = sigmoid(rslice[0]).clamp(1e-8, 1.0 - 1e-8);
            res_indices.push(vals.len());
            vals.push(logit_clamped(rho));
            eqs.push("r_ltrho".to_string());
            names.push("_cons".to_string());
            res_indices.push(vals.len());
            vals.push(ln_s);
            eqs.push("lnsig_e".to_string());
            names.push("_cons".to_string());
        }
        ResidualCovType::SpExponential | ResidualCovType::SpGaussian | ResidualCovType::SpSpherical => {
            res_indices.push(vals.len());
            vals.push(rslice[0]);
            eqs.push(if rl.cov_type == ResidualCovType::SpSpherical {
                "r_lnrange".to_string()
            } else {
                "r_lnphi".to_string()
            });
            names.push("_cons".to_string());
            if rl.nugget {
                res_indices.push(vals.len());
                vals.push(rslice[1]);
                eqs.push("r_ltnugget".to_string());
                names.push("_cons".to_string());
            }
            res_indices.push(vals.len());
            vals.push(ln_s);
            eqs.push("lnsig_e".to_string());
            names.push("_cons".to_string());
        }
        ResidualCovType::SpPower => {
            res_indices.push(vals.len());
            vals.push(rslice[0]);
            eqs.push("r_ltrho".to_string());
            names.push("_cons".to_string());
            if rl.nugget {
                res_indices.push(vals.len());
                vals.push(rslice[1]);
                eqs.push("r_ltnugget".to_string());
                names.push("_cons".to_string());
            }
            res_indices.push(vals.len());
            vals.push(ln_s);
            eqs.push("lnsig_e".to_string());
            names.push("_cons".to_string());
        }
    }

    (vals, eqs, names, re_indices, res_indices)
}

/// Convert Stata estimation-metric variance vector `psi` back to `(theta_opt, explicit_sigma2)`.
fn est_metric_to_theta(
    cache: &MixedCache,
    psi: &[f64],
    re_indices: &[Vec<usize>],
    res_indices: &[usize],
) -> Option<(Vec<f64>, f64)> {
    let mut theta = cache.theta_opt.clone();
    let rl = &cache.res_layout;

    // Residual
    let mut sigma_e = 1.0;
    match &rl.cov_type {
        ResidualCovType::Independent => {
            if rl.n_by > 1 {
                for b in 0..rl.n_by {
                    theta[rl.offset + b] = psi[res_indices[b]];
                }
            } else {
                sigma_e = psi[res_indices[0]].clamp(-18.0, 18.0).exp();
            }
        }
        ResidualCovType::Exchangeable => {
            sigma_e = psi[res_indices[0]].clamp(-18.0, 18.0).exp();
            let rho = psi[res_indices[1]].tanh();
            let max_n = rl.max_cluster_n.max(2) as f64;
            let lo = -1.0 / (max_n - 1.0) + 1e-4;
            let p = ((rho - lo) / (1.0 - 1e-4 - lo)).clamp(1e-6, 1.0 - 1e-6);
            theta[rl.offset] = logit_clamped(p);
        }
        ResidualCovType::Ar(p) => {
            let phis: Vec<f64> = (0..*p).map(|k| psi[res_indices[k]]).collect();
            let pacf = ar_to_pacf(&phis);
            for k in 0..*p {
                theta[rl.offset + k] = (pacf[k] / 0.9999).clamp(-0.9999, 0.9999).atanh();
            }
            sigma_e = psi[res_indices[*p]].clamp(-18.0, 18.0).exp();
        }
        ResidualCovType::Ma(q) => {
            for k in 0..*q {
                theta[rl.offset + k] = psi[res_indices[k]];
            }
            sigma_e = psi[res_indices[*q]].clamp(-18.0, 18.0).exp();
        }
        ResidualCovType::Unstructured => {
            let nt = rl.n_t;
            let sds: Vec<f64> = (0..nt).map(|i| psi[res_indices[i]].clamp(-18.0, 18.0).exp()).collect();
            let mut full = vec![vec![0.0; nt]; nt];
            for i in 0..nt {
                full[i][i] = sds[i] * sds[i];
            }
            let mut k = nt;
            for i in 0..nt {
                for j in (i + 1)..nt {
                    let rho = psi[res_indices[k]].tanh().clamp(-0.9999, 0.9999);
                    let c = rho * sds[i] * sds[j];
                    full[i][j] = c;
                    full[j][i] = c;
                    k += 1;
                }
            }
            let l = cholesky_lower_mat(&full)?;
            let mut idx = 0usize;
            for i in 0..nt {
                theta[rl.offset + idx] = l[i][i].max(1e-18).ln();
                idx += 1;
            }
            for i in 0..nt {
                for j in 0..i {
                    theta[rl.offset + idx] = l[i][j];
                    idx += 1;
                }
            }
        }
        ResidualCovType::Banded(_) => {
            for (k, &ri) in res_indices.iter().enumerate() {
                theta[rl.offset + k] = psi[ri];
            }
        }
        ResidualCovType::Toeplitz(order_opt) => {
            let order = order_opt.unwrap_or(1);
            for k in 0..order {
                theta[rl.offset + k] = (psi[res_indices[k]].tanh() / 0.9999)
                    .clamp(-0.9999, 0.9999)
                    .atanh();
            }
            sigma_e = psi[res_indices[order]].clamp(-18.0, 18.0).exp();
        }
        ResidualCovType::Exponential => {
            theta[rl.offset] = psi[res_indices[0]];
            sigma_e = psi[res_indices[1]].clamp(-18.0, 18.0).exp();
        }
        ResidualCovType::SpExponential
        | ResidualCovType::SpGaussian
        | ResidualCovType::SpSpherical
        | ResidualCovType::SpPower => {
            theta[rl.offset] = psi[res_indices[0]];
            if rl.nugget {
                theta[rl.offset + 1] = psi[res_indices[1]];
                sigma_e = psi[res_indices[2]].clamp(-18.0, 18.0).exp();
            } else {
                sigma_e = psi[res_indices[1]].clamp(-18.0, 18.0).exp();
            }
        }
    }

    if rl.explicit_scale_param {
        theta[rl.offset + rl.n_params - 1] = sigma_e.max(1e-12).ln();
        sigma_e = 1.0;
    }

    // RE blocks (stored UNSCALED in `theta` when `explicit_sigma2` is passed!)
    for (idx, lay) in cache.re_layouts.iter().enumerate() {
        let idxs = &re_indices[idx];
        match &lay.cov_type {
            ReCovType::Identity => {
                theta[lay.offset] = psi[idxs[0]];
            }
            ReCovType::Independent => {
                if lay.is_r_factor {
                    theta[lay.offset] = psi[idxs[0]];
                } else {
                    for j in 0..lay.q {
                        theta[lay.offset + j] = psi[idxs[j]];
                    }
                }
            }
            ReCovType::Exchangeable => {
                theta[lay.offset] = psi[idxs[0]];
                let rho = psi[idxs[1]].tanh();
                let lo = if lay.q > 1 {
                    -1.0 / (lay.q as f64 - 1.0) + 1e-4
                } else {
                    -0.9999
                };
                let p = ((rho - lo) / (1.0 - 1e-4 - lo)).clamp(1e-6, 1.0 - 1e-6);
                theta[lay.offset + 1] = logit_clamped(p);
            }
            ReCovType::Unstructured => {
                let q = lay.q;
                let sds: Vec<f64> = (0..q).map(|j| psi[idxs[j]].clamp(-18.0, 18.0).exp()).collect();
                let mut g = vec![vec![0.0; q]; q];
                for j in 0..q {
                    g[j][j] = sds[j] * sds[j];
                }
                let mut k = q;
                for i in 0..q {
                    for j in (i + 1)..q {
                        let rho = psi[idxs[k]].tanh().clamp(-0.9999, 0.9999);
                        let c = rho * sds[i] * sds[j];
                        g[i][j] = c;
                        g[j][i] = c;
                        k += 1;
                    }
                }
                let l = cholesky_lower_mat(&g)?;
                let mut p_idx = 0usize;
                for i in 0..q {
                    theta[lay.offset + p_idx] = l[i][i].max(1e-18).ln();
                    p_idx += 1;
                }
                for i in 0..q {
                    for j in 0..i {
                        theta[lay.offset + p_idx] = l[i][j];
                        p_idx += 1;
                    }
                }
            }
            ReCovType::Fixed(_) | ReCovType::Pattern(_) => {
                for k in 0..lay.n_params {
                    theta[lay.offset + k] = psi[idxs[k]];
                }
            }
        }
    }

    Some((theta, sigma_e * sigma_e))
}

/// Compute numerical OIM Hessian in Stata estimation metric `(beta, est_metric_params)`
/// and return full `vcov` (`k x k`).
fn compute_oim_vcov(
    cache: &MixedCache,
    beta: &[f64],
    psi_est: &[f64],
    re_indices: &[Vec<usize>],
    res_indices: &[usize],
) -> Vec<Vec<f64>> {
    let kf = beta.len();
    let kr = psi_est.len();
    let k = kf + kr;

    let eval_psi = |p_vec: &[f64]| -> Option<f64> {
        let (th, s2) = est_metric_to_theta(cache, p_vec, re_indices, res_indices)?;
        eval_mixed_ll(cache, &th, Some(s2), None).map(|ev| ev.ll)
    };

    // For FE block, exact Hessian wrt beta is `-X' V^{-1} X` (orthogonal to variance params
    // in expectation and exact for linear mixed models!).
    let mut info = vec![vec![0.0; k]; k];
    if kf > 0 {
        let phi_inv = invert_matrix(&cache.phi_fe).unwrap_or_else(|_| pinv_symmetric(&cache.phi_fe, 1e-12));
        for i in 0..kf {
            for j in 0..kf {
                info[i][j] = phi_inv[i][j];
            }
        }
    }

    if kr > 0 {
        let f0 = eval_psi(psi_est).unwrap_or(0.0);
        // Optimal central-difference step for 2nd derivatives in IEEE 754 f64: eps^(1/4) ≈ 1.2e-4
        let h_vec: Vec<f64> = psi_est
            .iter()
            .map(|&v| 2e-4 * (1.0 + v.abs()))
            .collect();
        for i in 0..kr {
            let hi = h_vec[i];
            let mut pp = psi_est.to_vec();
            let mut pm = psi_est.to_vec();
            pp[i] += hi;
            pm[i] -= hi;
            if let (Some(fp), Some(fm)) = (eval_psi(&pp), eval_psi(&pm)) {
                let d2 = (fp - 2.0 * f0 + fm) / (hi * hi);
                info[kf + i][kf + i] = (-d2).max(0.0);
            }
            for j in (i + 1)..kr {
                let hj = h_vec[j];
                let mut ppp = psi_est.to_vec();
                let mut ppm = psi_est.to_vec();
                let mut pmp = psi_est.to_vec();
                let mut pmm = psi_est.to_vec();
                ppp[i] += hi; ppp[j] += hj;
                ppm[i] += hi; ppm[j] -= hj;
                pmp[i] -= hi; pmp[j] += hj;
                pmm[i] -= hi; pmm[j] -= hj;
                if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) =
                    (eval_psi(&ppp), eval_psi(&ppm), eval_psi(&pmp), eval_psi(&pmm))
                {
                    let d2 = (fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                    info[kf + i][kf + j] = -d2;
                    info[kf + j][kf + i] = -d2;
                }
            }
        }
    }

    // Invert variance-component block safely
    let mut vcov = vec![vec![0.0; k]; k];
    for i in 0..kf {
        for j in 0..kf {
            vcov[i][j] = cache.phi_fe[i][j];
        }
    }
    if kr > 0 {
        let mut r_info = vec![vec![0.0; kr]; kr];
        for i in 0..kr {
            for j in 0..kr {
                r_info[i][j] = info[kf + i][kf + j];
            }
        }
        symmetrize(&mut r_info);
        let r_inv = invert_matrix(&r_info).unwrap_or_else(|_| pinv_symmetric(&r_info, 1e-10));
        for i in 0..kr {
            for j in 0..kr {
                vcov[kf + i][kf + j] = r_inv[i][j];
            }
        }
    }
    symmetrize(&mut vcov);
    vcov
}

/// Cluster-level unprofiled log-likelihood for sandwich score calculation.
fn eval_single_cluster_ll(
    cl: &ClusterData,
    cache: &MixedCache,
    theta: &[f64],
    s2: f64,
    beta: &[f64],
) -> Option<f64> {
    let is_diag_r = matches!(cache.res_layout.cov_type, ResidualCovType::Independent);
    let g_mats: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| unpack_re_cov(lay, theta))
        .collect();
    if let Some(ref tree) = cl.weight_tree {
        let lg_lvl_mats = build_lvl_lg_mats(tree, &g_mats);
        let s2_safe = s2.max(1e-18);
        let (ld_root, q_root) =
            eval_weight_node(&tree.root, tree, cl, &lg_lvl_mats, 1.0 / s2_safe, s2_safe.ln())?;
        let p = beta.len();
        let mut v = Vec::with_capacity(p + 1);
        v.extend_from_slice(beta);
        v.push(1.0);
        let mut quad = 0.0;
        for i in 0..=p {
            for j in 0..=p {
                quad += v[i] * q_root[i][j] * v[j];
            }
        }
        let sw_eff: f64 = tree.obs_eff_w.iter().sum();
        return Some(-0.5 * (sw_eff * TWO_PI.ln() + ld_root + quad));
    }
    let n = cl.y.len();
    let p = beta.len();
    let mut r_mat = build_cluster_r(cl, &cache.res_layout, theta, &cache.spatial_metric);
    if cache.res_layout.has_common_scale {
        for row in &mut r_mat {
            for v in row.iter_mut() {
                *v *= s2;
            }
        }
    }
    let rfac = ClusterRFactor::from_r(&r_mat, &cl.w1, is_diag_r)?;
    let mut res = vec![0.0; n];
    for i in 0..n {
        let mut xb = 0.0;
        for j in 0..p {
            xb += cl.x[i][j] * beta[j];
        }
        res[i] = cl.y[i] - xb;
    }
    let (z, lg, _) = build_cluster_z_g(cl, &g_mats);
    let q = lg.len();
    let (ld_v, vinv_r) = if q == 0 {
        (rfac.logdet, rfac.solve_vec(&res))
    } else {
        let rinv_z = rfac.solve_mat(&z);
        let rinv_r = rfac.solve_vec(&res);
        let zlg = mat_mul(&z, &lg);
        let rinv_zlg = mat_mul(&rinv_z, &lg);
        let mut h = mat_mul_t_left(&zlg, &rinv_zlg);
        for i in 0..q {
            h[i][i] += 1.0;
        }
        symmetrize(&mut h);
        let (lh, ld_h) = chol_logdet(&h)?;
        let rhs = mat_t_vec(&zlg, &rinv_r);
        let y_h = solve_lower(&lh, &rhs);
        let sol_h = solve_upper_from_lower(&lh, &y_h);
        let corr = mat_vec(&rinv_zlg, &sol_h);
        (
            rfac.logdet + ld_h,
            rinv_r.iter().zip(corr.iter()).map(|(a, b)| a - b).collect(),
        )
    };
    let quad = dot(&res, &vinv_r);
    let sw1: f64 = cl.w1.iter().sum();
    Some(-0.5 * cl.w2 * (sw1 * TWO_PI.ln() + ld_v + quad))
}

/// Full cluster-robust sandwich VCE for both fixed effects AND variance components.
fn compute_robust_full_vcov(
    cache: &MixedCache,
    vcov_oim: &[Vec<f64>],
    beta: &[f64],
    psi_est: &[f64],
    re_indices: &[Vec<usize>],
    res_indices: &[usize],
    clustvar_ids: Option<&[usize]>,
) -> (Vec<Vec<f64>>, usize) {
    let kf = beta.len();
    let kr = psi_est.len();
    let k = kf + kr;
    if k == 0 {
        return (Vec::new(), cache.clusters.len());
    }
    let h_vec: Vec<f64> = psi_est.iter().map(|&v| 1e-5 * (1.0 + v.abs())).collect();
    let mut th_p = Vec::with_capacity(kr);
    let mut th_m = Vec::with_capacity(kr);
    for r in 0..kr {
        let mut pp = psi_est.to_vec();
        let mut pm = psi_est.to_vec();
        pp[r] += h_vec[r];
        pm[r] -= h_vec[r];
        th_p.push(est_metric_to_theta(cache, &pp, re_indices, res_indices));
        th_m.push(est_metric_to_theta(cache, &pm, re_indices, res_indices));
    }

    let is_diag_r = matches!(cache.res_layout.cov_type, ResidualCovType::Independent);
    let (th0, s20) = match est_metric_to_theta(cache, psi_est, re_indices, res_indices) {
        Some(v) => v,
        None => return (vcov_oim.to_vec(), cache.clusters.len()),
    };
    let g_mats: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| unpack_re_cov(lay, &th0))
        .collect();

    let mut scores_by_cluster: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for (ci, cl) in cache.clusters.iter().enumerate() {
        let c_id = clustvar_ids
            .and_then(|ids| ids.get(cl.local_idx[0]).copied())
            .unwrap_or(ci);
        let entry = scores_by_cluster.entry(c_id).or_insert_with(|| vec![0.0; k]);

        // FE score
        if let Some(ref tree) = cl.weight_tree {
            let lg_lvl_mats = build_lvl_lg_mats(tree, &g_mats);
            let s2_safe = s20.max(1e-18);
            if let Some((_, q_root)) =
                eval_weight_node(&tree.root, tree, cl, &lg_lvl_mats, 1.0 / s2_safe, s2_safe.ln())
            {
                let mut v = Vec::with_capacity(kf + 1);
                v.extend_from_slice(beta);
                v.push(1.0);
                for j in 0..kf {
                    let mut g = 0.0;
                    for k in 0..=kf {
                        g -= q_root[j][k] * v[k];
                    }
                    entry[j] += g;
                }
            }
        } else {
        let n = cl.y.len();
        let mut r_mat = build_cluster_r(cl, &cache.res_layout, &th0, &cache.spatial_metric);
        if cache.res_layout.has_common_scale {
            for row in &mut r_mat {
                for v in row.iter_mut() {
                    *v *= s20;
                }
            }
        }
        if let Some(rfac) = ClusterRFactor::from_r(&r_mat, &cl.w1, is_diag_r) {
            let mut res = vec![0.0; n];
            for i in 0..n {
                let mut xb = 0.0;
                for j in 0..kf {
                    xb += cl.x[i][j] * beta[j];
                }
                res[i] = cl.y[i] - xb;
            }
            let (z, lg, _) = build_cluster_z_g(cl, &g_mats);
            let q = lg.len();
            let vinv_r = if q == 0 {
                rfac.solve_vec(&res)
            } else {
                let rinv_z = rfac.solve_mat(&z);
                let rinv_r = rfac.solve_vec(&res);
                let zlg = mat_mul(&z, &lg);
                let rinv_zlg = mat_mul(&rinv_z, &lg);
                let mut h = mat_mul_t_left(&zlg, &rinv_zlg);
                for i in 0..q {
                    h[i][i] += 1.0;
                }
                symmetrize(&mut h);
                if let Some((lh, _)) = chol_logdet(&h) {
                    let rhs = mat_t_vec(&zlg, &rinv_r);
                    let y = solve_lower(&lh, &rhs);
                    let sol = solve_upper_from_lower(&lh, &y);
                    let corr = mat_vec(&rinv_zlg, &sol);
                    rinv_r.iter().zip(corr.iter()).map(|(a, b)| a - b).collect()
                } else {
                    rinv_r
                }
            };
            let sc_fe = mat_t_vec(&cl.x, &vinv_r);
            for j in 0..kf {
                entry[j] += cl.w2 * sc_fe[j];
            }
        }
        }

        // Variance-parameter scores
        for r in 0..kr {
            if let (Some((ref tp, sp)), Some((ref tm, sm))) = (&th_p[r], &th_m[r]) {
                if let (Some(fp), Some(fm)) = (
                    eval_single_cluster_ll(cl, cache, tp, *sp, beta),
                    eval_single_cluster_ll(cl, cache, tm, *sm, beta),
                ) {
                    entry[kf + r] += (fp - fm) / (2.0 * h_vec[r]);
                }
            }
        }
    }

    let n_clust = scores_by_cluster.len().max(1);
    let m_adj = if n_clust > 1 {
        n_clust as f64 / (n_clust - 1) as f64
    } else {
        1.0
    };
    let mut meat = vec![vec![0.0; k]; k];
    for sc in scores_by_cluster.values() {
        for i in 0..k {
            for j in 0..k {
                meat[i][j] += m_adj * sc[i] * sc[j];
            }
        }
    }
    let tmp = mat_mul(vcov_oim, &meat);
    let mut sand = mat_mul(&tmp, vcov_oim);
    symmetrize(&mut sand);
    (sand, n_clust)
}

// ---------------------------------------------------------------------------
// Exact Satterthwaite & Kenward–Roger DF engine (REML)
// ---------------------------------------------------------------------------

struct NaturalVarDeriv {
    /// For each cluster, the `n_i x n_i` derivative matrix `dV_i / dpsi_r`
    dv_re_eq: Option<usize>,
    /// Row/col inside RE block `G_eq`
    re_i: usize,
    re_j: usize,
    /// Or residual derivative index (`by_idx` for independent by, or `0` for homogeneous)
    res_by_idx: Option<usize>,
    /// Or general finite-difference perturbation index into `theta_opt`
    theta_fd_idx: Option<usize>,
}

fn build_natural_derivs(cache: &MixedCache) -> Vec<NaturalVarDeriv> {
    let mut derivs = Vec::new();
    for lay in &cache.re_layouts {
        match &lay.cov_type {
            ReCovType::Identity => {
                derivs.push(NaturalVarDeriv {
                    dv_re_eq: Some(lay.eq_idx),
                    re_i: 0,
                    re_j: 0,
                    res_by_idx: None,
                    theta_fd_idx: None,
                });
            }
            ReCovType::Independent => {
                if lay.is_r_factor {
                    derivs.push(NaturalVarDeriv {
                        dv_re_eq: Some(lay.eq_idx),
                        re_i: 0,
                        re_j: 0,
                        res_by_idx: None,
                        theta_fd_idx: None,
                    });
                } else {
                    for j in 0..lay.q {
                        derivs.push(NaturalVarDeriv {
                            dv_re_eq: Some(lay.eq_idx),
                            re_i: j,
                            re_j: j,
                            res_by_idx: None,
                            theta_fd_idx: None,
                        });
                    }
                }
            }
            ReCovType::Exchangeable => {
                derivs.push(NaturalVarDeriv {
                    dv_re_eq: Some(lay.eq_idx),
                    re_i: 0,
                    re_j: 0,
                    res_by_idx: None,
                    theta_fd_idx: None,
                });
                derivs.push(NaturalVarDeriv {
                    dv_re_eq: Some(lay.eq_idx),
                    re_i: 0,
                    re_j: 1,
                    res_by_idx: None,
                    theta_fd_idx: None,
                });
            }
            ReCovType::Unstructured => {
                for j in 0..lay.q {
                    derivs.push(NaturalVarDeriv {
                        dv_re_eq: Some(lay.eq_idx),
                        re_i: j,
                        re_j: j,
                        res_by_idx: None,
                        theta_fd_idx: None,
                    });
                }
                for i in 0..lay.q {
                    for j in (i + 1)..lay.q {
                        derivs.push(NaturalVarDeriv {
                            dv_re_eq: Some(lay.eq_idx),
                            re_i: i,
                            re_j: j,
                            res_by_idx: None,
                            theta_fd_idx: None,
                        });
                    }
                }
            }
            ReCovType::Fixed(_) | ReCovType::Pattern(_) => {
                for k in 0..lay.n_params {
                    derivs.push(NaturalVarDeriv {
                        dv_re_eq: None,
                        re_i: 0,
                        re_j: 0,
                        res_by_idx: None,
                        theta_fd_idx: Some(lay.offset + k),
                    });
                }
            }
        }
    }

    match &cache.res_layout.cov_type {
        ResidualCovType::Independent => {
            if cache.res_layout.n_by > 1 {
                for b in 0..cache.res_layout.n_by {
                    derivs.push(NaturalVarDeriv {
                        dv_re_eq: None,
                        re_i: 0,
                        re_j: 0,
                        res_by_idx: Some(b),
                        theta_fd_idx: None,
                    });
                }
            } else {
                derivs.push(NaturalVarDeriv {
                    dv_re_eq: None,
                    re_i: 0,
                    re_j: 0,
                    res_by_idx: Some(0),
                    theta_fd_idx: None,
                });
            }
        }
        _ => {
            for k in 0..cache.res_layout.n_params {
                derivs.push(NaturalVarDeriv {
                    dv_re_eq: None,
                    re_i: 0,
                    re_j: 0,
                    res_by_idx: None,
                    theta_fd_idx: Some(cache.res_layout.offset + k),
                });
            }
            if cache.res_layout.has_common_scale {
                derivs.push(NaturalVarDeriv {
                    dv_re_eq: None,
                    re_i: 0,
                    re_j: 0,
                    res_by_idx: Some(0),
                    theta_fd_idx: None,
                });
            }
        }
    }
    derivs
}

fn eval_cluster_v(
    cl: &ClusterData,
    cache: &MixedCache,
    theta_opt: &[f64],
    sigma_e: f64,
) -> Vec<Vec<f64>> {
    let n = cl.y.len();
    let s2 = if cache.res_layout.has_common_scale {
        sigma_e * sigma_e
    } else {
        1.0
    };
    let mut r = build_cluster_r(cl, &cache.res_layout, theta_opt, &cache.spatial_metric);
    for i in 0..n {
        for j in 0..n {
            r[i][j] *= s2 / (cl.w1[i].max(1e-15).sqrt() * cl.w1[j].max(1e-15).sqrt());
        }
    }
    let g_mats: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| unpack_re_cov(lay, theta_opt))
        .collect();
    for blk in &cl.re_blocks {
        let gm = &g_mats[blk.eq_idx];
        let q = blk.q;
        for sg in &blk.sub_groups {
            let m = sg.local_rows.len();
            for a in 0..m {
                let ra = sg.local_rows[a];
                for b in 0..m {
                    let rb = sg.local_rows[b];
                    let mut val = 0.0;
                    for gi in 0..q {
                        for gj in 0..q {
                            val += sg.z[a][gi] * gm[gi][gj] * sg.z[b][gj] * s2;
                        }
                    }
                    r[ra][rb] += val;
                }
            }
        }
    }
    symmetrize(&mut r);
    r
}

fn eval_cluster_dv(
    cl: &ClusterData,
    cache: &MixedCache,
    d: &NaturalVarDeriv,
    theta_opt: &[f64],
    sigma_e: f64,
) -> Vec<Vec<f64>> {
    let n = cl.y.len();
    let mut dv = vec![vec![0.0; n]; n];
    if let Some(eq_idx) = d.dv_re_eq {
        let lay = &cache.re_layouts[eq_idx];
        for blk in &cl.re_blocks {
            if blk.eq_idx != eq_idx {
                continue;
            }
            let q = blk.q;
            for sg in &blk.sub_groups {
                let m = sg.local_rows.len();
                match &lay.cov_type {
                    ReCovType::Identity => {
                        for a in 0..m {
                            let ra = sg.local_rows[a];
                            for b in 0..m {
                                let rb = sg.local_rows[b];
                                let mut s = 0.0;
                                for j in 0..q {
                                    s += sg.z[a][j] * sg.z[b][j];
                                }
                                dv[ra][rb] += s;
                            }
                        }
                    }
                    ReCovType::Exchangeable => {
                        for a in 0..m {
                            let ra = sg.local_rows[a];
                            for b in 0..m {
                                let rb = sg.local_rows[b];
                                let mut s = 0.0;
                                if d.re_i == d.re_j {
                                    for j in 0..q {
                                        s += sg.z[a][j] * sg.z[b][j];
                                    }
                                } else {
                                    for gi in 0..q {
                                        for gj in 0..q {
                                            if gi != gj {
                                                s += sg.z[a][gi] * sg.z[b][gj];
                                            }
                                        }
                                    }
                                }
                                dv[ra][rb] += s;
                            }
                        }
                    }
                    ReCovType::Independent if lay.is_r_factor => {
                        for a in 0..m {
                            let ra = sg.local_rows[a];
                            for b in 0..m {
                                let rb = sg.local_rows[b];
                                let mut s = 0.0;
                                for j in 0..q {
                                    s += sg.z[a][j] * sg.z[b][j];
                                }
                                dv[ra][rb] += s;
                            }
                        }
                    }
                    _ => {
                        let gi = d.re_i;
                        let gj = d.re_j;
                        for a in 0..m {
                            let ra = sg.local_rows[a];
                            for b in 0..m {
                                let rb = sg.local_rows[b];
                                if gi == gj {
                                    dv[ra][rb] += sg.z[a][gi] * sg.z[b][gi];
                                } else {
                                    dv[ra][rb] +=
                                        sg.z[a][gi] * sg.z[b][gj] + sg.z[a][gj] * sg.z[b][gi];
                                }
                            }
                        }
                    }
                }
            }
        }
    } else if let Some(b_idx) = d.res_by_idx {
        if matches!(cache.res_layout.cov_type, ResidualCovType::Independent) {
            if cache.res_layout.n_by > 1 {
                let by_ids = cl.by_ids.as_ref().unwrap();
                for i in 0..n {
                    if by_ids[i] == b_idx {
                        dv[i][i] = 1.0 / cl.w1[i].max(1e-15);
                    }
                }
            } else {
                for i in 0..n {
                    dv[i][i] = 1.0 / cl.w1[i].max(1e-15);
                }
            }
        } else {
            let r = build_cluster_r(cl, &cache.res_layout, theta_opt, &cache.spatial_metric);
            for i in 0..n {
                for j in 0..n {
                    dv[i][j] = r[i][j] / (cl.w1[i].max(1e-15).sqrt() * cl.w1[j].max(1e-15).sqrt());
                }
            }
        }
    } else if let Some(k) = d.theta_fd_idx {
        let h = 1e-5 * (1.0 + theta_opt[k].abs());
        let mut tp = theta_opt.to_vec();
        let mut tm = theta_opt.to_vec();
        tp[k] += h;
        tm[k] -= h;
        let vp = eval_cluster_v(cl, cache, &tp, sigma_e);
        let vm = eval_cluster_v(cl, cache, &tm, sigma_e);
        for i in 0..n {
            for j in 0..n {
                dv[i][j] = (vp[i][j] - vm[i][j]) / (2.0 * h);
            }
        }
    }
    symmetrize(&mut dv);
    dv
}

pub struct KrSattState {
    pub phi: Vec<Vec<f64>>,
    pub phi_kr: Vec<Vec<f64>>,
    pub w_cov: Vec<Vec<f64>>,
    pub p_mats: Vec<Vec<Vec<f64>>>,
    pub d_phi: Vec<Vec<Vec<f64>>>,
}

fn compute_kr_satt_state(cache: &MixedCache, use_oim: bool) -> KrSattState {
    let p = cache.p_fe;
    let derivs = build_natural_derivs(cache);
    let r_dim = derivs.len();
    let phi = cache.phi_fe.clone();

    let mut p_mats = vec![vec![vec![0.0; p]; p]; r_dim];
    let mut q_mats = vec![vec![vec![vec![0.0; p]; p]; r_dim]; r_dim];
    let mut ie = vec![vec![0.0; r_dim]; r_dim];

    let beta_hat: Option<Vec<f64>> = if use_oim {
        let mut xvinv_y = vec![0.0; p];
        for cl in &cache.clusters {
            let v = eval_cluster_v(cl, cache, &cache.theta_opt, cache.sigma_e);
            if let Some((lv, _)) = chol_logdet(&v) {
                let vinv = chol_inv(&lv);
                let vinv_y = mat_vec(&vinv, &cl.y);
                let xy = mat_t_vec(&cl.x, &vinv_y);
                for j in 0..p {
                    xvinv_y[j] += xy[j];
                }
            }
        }
        Some(mat_vec(&phi, &xvinv_y))
    } else {
        None
    };
    let mut br = if use_oim {
        vec![vec![0.0; p]; r_dim]
    } else {
        Vec::new()
    };
    let mut quad = if use_oim {
        vec![vec![0.0; r_dim]; r_dim]
    } else {
        Vec::new()
    };

    for cl in &cache.clusters {
        let v = eval_cluster_v(cl, cache, &cache.theta_opt, cache.sigma_e);
        let Some((lv, _)) = chol_logdet(&v) else {
            continue;
        };
        let vinv = chol_inv(&lv);
        let vinv_x = mat_mul(&vinv, &cl.x);
        let dvs: Vec<Vec<Vec<f64>>> = derivs
            .iter()
            .map(|d| eval_cluster_dv(cl, cache, d, &cache.theta_opt, cache.sigma_e))
            .collect();
        let vinv_dvs: Vec<Vec<Vec<f64>>> = dvs.iter().map(|dv| mat_mul(&vinv, dv)).collect();
        let vinv_e_opt = beta_hat.as_ref().map(|bh| {
            let xb = mat_vec(&cl.x, bh);
            let resid: Vec<f64> = cl.y.iter().zip(xb.iter()).map(|(&y, &f)| y - f).collect();
            mat_vec(&vinv, &resid)
        });
        let dve_list: Vec<Vec<f64>> = if let Some(ref ve) = vinv_e_opt {
            dvs.iter().map(|dv| mat_vec(dv, ve)).collect()
        } else {
            Vec::new()
        };

        for r in 0..r_dim {
            let dv_vinv_x = mat_mul(&dvs[r], &vinv_x);
            let pr = mat_mul_t_left(&vinv_x, &dv_vinv_x);
            for i in 0..p {
                for j in 0..p {
                    p_mats[r][i][j] += pr[i][j];
                }
            }
            if let Some(dve_r) = dve_list.get(r) {
                let xb_r = mat_t_vec(&vinv_x, dve_r);
                for j in 0..p {
                    br[r][j] += xb_r[j];
                }
                let vinv_dve_r = mat_vec(&vinv, dve_r);
                for s in r..r_dim {
                    quad[r][s] += dot(&dve_list[s], &vinv_dve_r);
                }
            }
            for s in r..r_dim {
                let prod = mat_mul(&vinv_dvs[r], &vinv_dvs[s]);
                let tr_val = trace(&prod);
                ie[r][s] += 0.5 * tr_val;
                let qs = mat_mul_t_left(&vinv_x, &mat_mul(&dvs[r], &mat_mul(&vinv, &mat_mul(&dvs[s], &vinv_x))));
                for i in 0..p {
                    for j in 0..p {
                        q_mats[r][s][i][j] += qs[i][j];
                    }
                }
            }
        }
    }

    for r in 0..r_dim {
        for s in 0..r {
            ie[r][s] = ie[s][r];
            if use_oim {
                quad[r][s] = quad[s][r];
            }
            for i in 0..p {
                for j in 0..p {
                    q_mats[r][s][i][j] = q_mats[s][r][j][i];
                }
            }
        }
    }

    // Complete exact REML expected information:
    // I_E[r,s] = 0.5*tr(V^{-1} dV_r V^{-1} dV_s) - tr(Phi Q_rs) + 0.5*tr(Phi P_r Phi P_s)
    for r in 0..r_dim {
        let phi_pr = mat_mul(&phi, &p_mats[r]);
        for s in r..r_dim {
            let phi_qrs = mat_mul(&phi, &q_mats[r][s]);
            let phi_ps = mat_mul(&phi, &p_mats[s]);
            let prps = mat_mul(&phi_pr, &phi_ps);
            ie[r][s] += -trace(&phi_qrs) + 0.5 * trace(&prps);
            ie[s][r] = ie[r][s];
        }
    }

    let info_mat = if use_oim {
        let mut io = vec![vec![0.0; r_dim]; r_dim];
        for r in 0..r_dim {
            let phi_br = mat_vec(&phi, &br[r]);
            for s in r..r_dim {
                let y_p_dv2_p_y = quad[r][s] - dot(&br[s], &phi_br);
                io[r][s] = y_p_dv2_p_y - ie[r][s];
                io[s][r] = io[r][s];
            }
        }
        if chol_logdet(&io).is_some() {
            io
        } else {
            ie
        }
    } else {
        ie
    };

    let w_cov = invert_matrix(&info_mat).unwrap_or_else(|_| pinv_symmetric(&info_mat, 1e-10));

    // Lambda = sum_{r,s} W_{rs} (Q_{rs} - P_r Phi P_s)
    let mut lambda = vec![vec![0.0; p]; p];
    for r in 0..r_dim {
        let pr_phi = mat_mul(&p_mats[r], &phi);
        for s in 0..r_dim {
            let wrs = w_cov[r][s];
            if wrs.abs() < 1e-18 {
                continue;
            }
            let pr_phi_ps = mat_mul(&pr_phi, &p_mats[s]);
            for i in 0..p {
                for j in 0..p {
                    lambda[i][j] += wrs * (q_mats[r][s][i][j] - pr_phi_ps[i][j]);
                }
            }
        }
    }
    let mut phi_kr = mat_mul(&phi, &mat_mul(&lambda, &phi));
    for i in 0..p {
        for j in 0..p {
            phi_kr[i][j] = phi[i][j] + 2.0 * phi_kr[i][j];
        }
    }
    symmetrize(&mut phi_kr);

    let d_phi: Vec<Vec<Vec<f64>>> = p_mats
        .iter()
        .map(|pr| {
            let mut m = mat_mul(&phi, &mat_mul(pr, &phi));
            for row in &mut m {
                for v in row.iter_mut() {
                    *v = -*v;
                }
            }
            m
        })
        .collect();

    KrSattState {
        phi,
        phi_kr,
        w_cov,
        p_mats,
        d_phi,
    }
}

/// Compute exact denominator DF and scale factor `(ddf, scale_f, use_v_kr)` for a linear contrast `L` (`q x p`).
pub fn compute_linear_contrast_df(
    m: &MeFittedModel,
    l_mat: &[Vec<f64>],
    method_override: Option<DfMethod>,
) -> Option<(f64, f64)> {
    let cache = m.mixed_cache.as_ref()?;
    let method = method_override.or(m.df_method)?;
    let q = l_mat.len();
    if q == 0 {
        return None;
    }
    match method {
        DfMethod::Residual => {
            let df = (cache.n_obs_eff - cache.p_fe as f64).max(1.0);
            Some((df, 1.0))
        }
        DfMethod::Repeated => {
            let p = cache.p_fe;
            let named_lvls: Vec<usize> = m
                .ivars
                .iter()
                .enumerate()
                .filter_map(|(i, v)| {
                    if v != "_all" && i < m.row_group_ids.len() && i < m.groups.len() {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
            if m.is_crossed || named_lvls.len() != 1 {
                return None;
            }
            let lvl = named_lvls[0];
            let g_ids = &m.row_group_ids[lvl];
            let mut loc_map: HashMap<usize, (usize, usize)> = HashMap::new();
            for (ci, cl) in cache.clusters.iter().enumerate() {
                for (pos, &li) in cl.local_idx.iter().enumerate() {
                    loc_map.insert(li, (ci, pos));
                }
            }
            let mut is_between = vec![false; p];
            for j in 0..p {
                let mut seen: HashMap<usize, f64> = HashMap::new();
                let mut is_const = true;
                for (&li, &(ci, pos)) in &loc_map {
                    let gid = g_ids[li];
                    let v = cache.clusters[ci].x[pos][j];
                    if let Some(&prev) = seen.get(&gid) {
                        if (prev - v).abs() > 1e-10 {
                            is_const = false;
                            break;
                        }
                    } else {
                        seen.insert(gid, v);
                    }
                }
                is_between[j] = is_const;
            }
            let g_n = m.groups[lvl].n_groups as f64;
            let p_between = is_between.iter().filter(|&&b| b).count() as f64;
            let p_within = p as f64 - p_between;
            let df_between = (g_n - p_between).max(1.0);
            let df_within = (cache.n_obs_eff - g_n - p_within).max(1.0);
            let mut min_df = f64::INFINITY;
            for j in 0..p {
                let involved = l_mat
                    .iter()
                    .any(|row| row.get(j).copied().unwrap_or(0.0).abs() > 1e-12);
                if involved {
                    let d = if is_between[j] { df_between } else { df_within };
                    if d < min_df {
                        min_df = d;
                    }
                }
            }
            let df = if min_df.is_finite() { min_df } else { df_within };
            Some((df.max(1.0), 1.0))
        }
        DfMethod::Anova => {
            // Containment DF method: assign each FE term to the finest containing random-slope
            // stratum, or else the coarsest named level at which it is constant, or residual.
            let term_var_set = |name: &str| -> std::collections::BTreeSet<String> {
                let mut set = std::collections::BTreeSet::new();
                if name == "_cons" || name.is_empty() {
                    return set;
                }
                for part in name.split('#') {
                    let pt = part.trim();
                    if pt.is_empty() || pt == "_cons" {
                        continue;
                    }
                    let base = if let Some((_, rhs)) = pt.split_once('.') {
                        rhs.trim()
                    } else {
                        pt
                    };
                    if !base.is_empty() {
                        set.insert(base.to_ascii_lowercase());
                    }
                }
                set
            };
            let p = cache.p_fe;
            let named_lvls: Vec<usize> = m
                .ivars
                .iter()
                .enumerate()
                .filter_map(|(i, v)| {
                    if v != "_all" && i < m.row_group_ids.len() && i < m.groups.len() {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
            let n_named = named_lvls.len();
            let mut loc_map: HashMap<usize, (usize, usize)> = HashMap::new();
            for (ci, cl) in cache.clusters.iter().enumerate() {
                for (pos, &li) in cl.local_idx.iter().enumerate() {
                    loc_map.insert(li, (ci, pos));
                }
            }
            // Collect random slopes & R.varname strata `(named_pos, var_set, key, re_dim)`
            let mut slope_terms: Vec<(usize, std::collections::BTreeSet<String>, String)> = Vec::new();
            let mut slope_dims: HashMap<(usize, String), usize> = HashMap::new();
            let mut slope_vs_map: HashMap<(usize, String), std::collections::BTreeSet<String>> = HashMap::new();
            for (eq_idx, sp) in m.re_specs.iter().enumerate() {
                if let Some(ref rv) = sp.r_var {
                    let mut vs = std::collections::BTreeSet::new();
                    vs.insert(rv.to_ascii_lowercase());
                    let sk = rv.to_ascii_lowercase();
                    let n_pos = if sp.is_all {
                        0usize
                    } else {
                        named_lvls
                            .iter()
                            .position(|&li| m.ivars[li].eq_ignore_ascii_case(&sp.level_var))
                            .unwrap_or(0)
                    };
                    let mut r_keys = std::collections::HashSet::new();
                    for cl in &cache.clusters {
                        for blk in &cl.re_blocks {
                            if blk.eq_idx == eq_idx {
                                for sg in &blk.sub_groups {
                                    if !sg.r_key_strings.is_empty() {
                                        for rk in &sg.r_key_strings {
                                            r_keys.insert(rk.clone());
                                        }
                                    } else {
                                        r_keys.insert(
                                            sg.key.rsplit_once('\x1f').map(|(_, r)| r.to_string()).unwrap_or_else(|| sg.key.clone()),
                                        );
                                    }
                                }
                            }
                        }
                    }
                    let k_r = r_keys.len().max(1);
                    let dim_r = if m.has_intercept { k_r.saturating_sub(1).max(1) } else { k_r };
                    let key_pair = (n_pos, sk.clone());
                    *slope_dims.entry(key_pair.clone()).or_insert(0) += dim_r;
                    slope_vs_map.entry(key_pair).or_insert(vs.clone());
                    if !slope_terms.iter().any(|(np, _, k)| *np == n_pos && k == &sk) {
                        slope_terms.push((n_pos, vs, sk));
                    }
                    continue;
                }
                if sp.is_all {
                    continue;
                }
                let Some(n_pos) = named_lvls
                    .iter()
                    .position(|&li| m.ivars[li].eq_ignore_ascii_case(&sp.level_var))
                else {
                    continue;
                };
                if let Some(tnames) = m.re_term_names.get(eq_idx) {
                    for tn in tnames {
                        if tn == "_cons" {
                            continue;
                        }
                        let vs = term_var_set(tn);
                        if !vs.is_empty() {
                            let sk = vs.iter().cloned().collect::<Vec<_>>().join("#");
                            let key_pair = (n_pos, sk.clone());
                            *slope_dims.entry(key_pair.clone()).or_insert(0) += 1;
                            slope_vs_map.entry(key_pair).or_insert_with(|| vs.clone());
                            if !slope_terms.iter().any(|(np, _, k)| *np == n_pos && k == &sk) {
                                slope_terms.push((n_pos, vs, sk));
                            }
                        }
                    }
                }
            }
            // Assign each non-omitted FE column `j` to stratum `(n_pos, stratum_key)`.
            // Intercept stratum uses key `"_cons"`; residual uses `(n_named, "_resid")`.
            let mut col_stratum: Vec<(usize, String)> = Vec::with_capacity(p);
            let mut stratum_counts: HashMap<(usize, String), usize> = HashMap::new();
            for j in 0..p {
                let orig_j = cache.non_omitted_fe_idx.get(j).copied().unwrap_or(j);
                let fe_name = m.fe_names.get(orig_j).map(|s| s.as_str()).unwrap_or("");
                let fe_vs = term_var_set(fe_name);
                let mut best_slope: Option<(usize, String)> = None;
                if !fe_vs.is_empty() {
                    for (s_pos, s_vs, s_key) in &slope_terms {
                        if fe_vs.is_subset(s_vs) {
                            if best_slope.as_ref().is_none_or(|(bp, _)| *s_pos > *bp) {
                                best_slope = Some((*s_pos, s_key.clone()));
                            }
                        }
                    }
                }
                let strat = if let Some(sl) = best_slope {
                    sl
                } else {
                    let mut const_pos: Option<usize> = None;
                    for (n_pos, &lvl) in named_lvls.iter().enumerate() {
                        let g_ids = &m.row_group_ids[lvl];
                        let mut seen: HashMap<usize, f64> = HashMap::new();
                        let mut is_const = true;
                        for (&li, &(ci, pos)) in &loc_map {
                            let gid = g_ids[li];
                            let v = cache.clusters[ci].x[pos][j];
                            if let Some(&prev) = seen.get(&gid) {
                                if (prev - v).abs() > 1e-10 {
                                    is_const = false;
                                    break;
                                }
                            } else {
                                seen.insert(gid, v);
                            }
                        }
                        if is_const {
                            const_pos = Some(n_pos);
                            break;
                        }
                    }
                    match const_pos {
                        Some(cp) => (cp, "_cons".to_string()),
                        None => (n_named, "_resid".to_string()),
                    }
                };
                *stratum_counts.entry(strat.clone()).or_insert(0) += 1;
                col_stratum.push(strat);
            }
            // Compute denominator DF for each stratum; sum slope_extra_df across ALL slope strata
            // (including random slopes absent from the fixed-effects equation).
            let mut stratum_df: HashMap<(usize, String), f64> = HashMap::new();
            let mut slope_extra_df = 0.0;
            for (strat, &cnt) in &stratum_counts {
                let (s_pos, ref s_key) = *strat;
                if s_pos >= n_named || s_key != "_cons" {
                    continue;
                }
                let g_here = m.groups[named_lvls[s_pos]].n_groups as f64;
                let g_parent = if s_pos == 0 {
                    0.0
                } else {
                    m.groups[named_lvls[s_pos - 1]].n_groups as f64
                };
                stratum_df.insert(strat.clone(), (g_here - g_parent - cnt as f64).max(1.0));
            }
            for (s_pos, _, s_key) in &slope_terms {
                if *s_pos >= n_named {
                    continue;
                }
                let key_pair = (*s_pos, s_key.clone());
                let g_here = m.groups[named_lvls[*s_pos]].n_groups as f64;
                let g_parent_slope = slope_terms
                    .iter()
                    .filter(|(op, _, ok)| *op < *s_pos && ok == s_key)
                    .map(|(op, _, _)| m.groups[named_lvls[*op]].n_groups as f64)
                    .fold(0.0_f64, f64::max);
                let d_r = slope_dims.get(&key_pair).copied().unwrap_or(1) as f64;
                let extra = d_r * (g_here - g_parent_slope).max(0.0);
                slope_extra_df += extra;
                let cnt = stratum_counts.get(&key_pair).copied().unwrap_or(0) as f64;
                stratum_df.insert(key_pair, (extra - cnt).max(1.0));
            }
            let g_finest = if n_named > 0 {
                m.groups[named_lvls[n_named - 1]].n_groups as f64
            } else {
                0.0
            };
            let p_resid = stratum_counts
                .get(&(n_named, "_resid".to_string()))
                .copied()
                .unwrap_or(0) as f64;
            let resid_df = (cache.n_obs_eff - g_finest - slope_extra_df - p_resid).max(1.0);
            stratum_df.insert((n_named, "_resid".to_string()), resid_df);

            let mut min_df = f64::INFINITY;
            for j in 0..p {
                let involved = l_mat
                    .iter()
                    .any(|row| row.get(j).copied().unwrap_or(0.0).abs() > 1e-12);
                if involved {
                    let d = stratum_df.get(&col_stratum[j]).copied().unwrap_or(resid_df);
                    if d < min_df {
                        min_df = d;
                    }
                }
            }
            let df = if min_df.is_finite() { min_df } else { resid_df };
            Some((df.max(1.0), 1.0))
        }
        DfMethod::Satterthwaite | DfMethod::Kroger => {
            let st = compute_kr_satt_state(cache, m.df_use_oim);
            let r_dim = st.w_cov.len();
            let phi_use = if method == DfMethod::Kroger {
                &st.phi_kr
            } else {
                &st.phi
            };
            let l_phi_lt = mat_mul(l_mat, &mat_mul_t_right(phi_use, l_mat));
            if q == 1 {
                let l = &l_mat[0];
                let l_phi0_lt = mat_mul(l_mat, &mat_mul_t_right(&st.phi, l_mat));
                let num = l_phi0_lt[0][0];
                let mut g = vec![0.0; r_dim];
                for r in 0..r_dim {
                    let dl = mat_vec(&st.d_phi[r], l);
                    g[r] = dot(l, &dl);
                }
                let wg = mat_vec(&st.w_cov, &g);
                let den = dot(&g, &wg).max(1e-18);
                let ddf = (2.0 * num * num / den).clamp(1.0, (cache.n_obs_eff - cache.p_fe as f64).max(1.0));
                return Some((ddf, 1.0));
            }
            if method == DfMethod::Satterthwaite {
                let mut sym = l_phi_lt;
                symmetrize(&mut sym);
                let (evals, evecs) = jacobi_eigen_symmetric(&sym);
                let mut e_sum = 0.0;
                for m_idx in 0..q {
                    if evals[m_idx] <= 1e-14 {
                        continue;
                    }
                    // p_m^T L
                    let mut c = vec![0.0; cache.p_fe];
                    for i in 0..q {
                        for j in 0..cache.p_fe {
                            c[j] += evecs[i][m_idx] * l_mat[i][j];
                        }
                    }
                    let mut g = vec![0.0; r_dim];
                    for r in 0..r_dim {
                        let dc = mat_vec(&st.d_phi[r], &c);
                        g[r] = dot(&c, &dc);
                    }
                    let wg = mat_vec(&st.w_cov, &g);
                    let den = dot(&g, &wg).max(1e-18);
                    let vm = (2.0 * evals[m_idx] * evals[m_idx] / den).max(2.01);
                    e_sum += vm / (vm - 2.0);
                }
                let qf = q as f64;
                let ddf = if e_sum > qf + 1e-9 {
                    (2.0 * e_sum / (e_sum - qf)).max(1.0)
                } else {
                    (cache.n_obs_eff - cache.p_fe as f64).max(1.0)
                };
                Some((ddf, 1.0))
            } else {
                // Exact Kenward-Roger (1997) eq. (5)-(6)
                let l_phi0_lt = mat_mul(l_mat, &mat_mul_t_right(&st.phi, l_mat));
                let l_phi0_lt_inv = invert_matrix(&l_phi0_lt)
                    .unwrap_or_else(|_| pinv_symmetric(&l_phi0_lt, 1e-10));
                let t_mat = mat_mul_t_left(l_mat, &mat_mul(&l_phi0_lt_inv, l_mat));
                let tp = mat_mul(&t_mat, &st.phi);
                let mut tr_vec = vec![0.0; r_dim];
                let mut tppr_mats = Vec::with_capacity(r_dim);
                for r in 0..r_dim {
                    let m_r = mat_mul(&tp, &mat_mul(&st.p_mats[r], &st.phi));
                    tr_vec[r] = trace(&m_r);
                    tppr_mats.push(m_r);
                }
                let mut a1 = 0.0;
                let mut a2 = 0.0;
                for r in 0..r_dim {
                    for s in 0..r_dim {
                        let wrs = st.w_cov[r][s];
                        if wrs.abs() < 1e-18 {
                            continue;
                        }
                        a1 += wrs * tr_vec[r] * tr_vec[s];
                        let prod = mat_mul(&tppr_mats[r], &tppr_mats[s]);
                        a2 += wrs * trace(&prod);
                    }
                }
                let qf = q as f64;
                let b_val = (a1 + 6.0 * a2) / (2.0 * qf);
                let e_star = 1.0 / (1.0 - a2 / qf).max(1e-6);
                let g_val = if a2.abs() > 1e-14 {
                    ((qf + 1.0) * a1 - (qf + 4.0) * a2) / ((qf + 2.0) * a2)
                } else {
                    0.0
                };
                let denom_c = 3.0 * qf + 2.0 * (1.0 - g_val);
                let c1 = g_val / denom_c;
                let c2 = (qf - g_val) / denom_c;
                let c3 = (qf + 2.0 - g_val) / denom_c;
                let v_star = (2.0 / qf)
                    * (1.0 + c1 * b_val)
                    / ((1.0 - c2 * b_val).powi(2) * (1.0 - c3 * b_val)).max(1e-12);
                let rho_kr = v_star / (2.0 * e_star * e_star);
                let ddf_den = qf * rho_kr - 1.0;
                let ddf = if ddf_den > 1e-6 {
                    (4.0 + (qf + 2.0) / ddf_den).clamp(1.0, (cache.n_obs_eff - cache.p_fe as f64).max(1.0))
                } else {
                    (cache.n_obs_eff - cache.p_fe as f64).max(1.0)
                };
                let scale = if ddf > 2.0 {
                    (ddf / (ddf - 2.0)) / e_star
                } else {
                    1.0
                };
                Some((ddf, scale))
            }
        }
    }
}

pub fn compute_df_for_method(
    m: &MeFittedModel,
    method: DfMethod,
) -> Option<(Vec<f64>, Option<Vec<Vec<f64>>>, Option<f64>, Option<f64>)> {
    let cache = m.mixed_cache.as_ref()?;
    let p = cache.p_fe;
    if p == 0 {
        return Some((Vec::new(), None, None, None));
    }
    let st_opt = matches!(method, DfMethod::Satterthwaite | DfMethod::Kroger)
        .then(|| compute_kr_satt_state(cache, m.df_use_oim));
    let v_kr = if method == DfMethod::Kroger {
        st_opt.as_ref().map(|s| s.phi_kr.clone())
    } else {
        None
    };

    let mut df_vec = Vec::with_capacity(p);
    for j in 0..p {
        let mut l = vec![0.0; p];
        l[j] = 1.0;
        let (d, _) = compute_linear_contrast_df(m, &[l], Some(method))?;
        df_vec.push(d);
    }

    // Overall model F test (all non-intercept FE columns)
    let non_cons: Vec<usize> = (0..p)
        .filter(|&j| {
            let idx = cache.non_omitted_fe_idx[j];
            m.fe_names.get(idx).map(|s| s.as_str()) != Some("_cons")
        })
        .collect();
    let (f_stat, ddf_m) = if !non_cons.is_empty() {
        let mut l_mat = vec![vec![0.0; p]; non_cons.len()];
        for (r, &j) in non_cons.iter().enumerate() {
            l_mat[r][j] = 1.0;
        }
        let v_use = v_kr.as_ref().unwrap_or(&cache.phi_fe);
        let lb: Vec<f64> = non_cons.iter().map(|&j| m.beta[cache.non_omitted_fe_idx[j]]).collect();
        let l_v_lt = mat_mul(&l_mat, &mat_mul_t_right(v_use, &l_mat));
        let l_v_inv = invert_matrix(&l_v_lt).unwrap_or_else(|_| pinv_symmetric(&l_v_lt, 1e-10));
        let qf = non_cons.len() as f64;
        let raw_f = dot(&lb, &mat_vec(&l_v_inv, &lb)) / qf;
        let (ddf, sc) = compute_linear_contrast_df(m, &l_mat, Some(method)).unwrap_or((cache.n_obs_eff - p as f64, 1.0));
        (Some(raw_f * sc), Some(ddf))
    } else {
        (None, None)
    };

    Some((df_vec, v_kr, f_stat, ddf_m))
}

// ---------------------------------------------------------------------------
// BLUPs, Fitted Values, Residuals, Rstandard & Within-Cluster Covariance
// ---------------------------------------------------------------------------

/// Compute BLUPs `u_i` and posterior SDs `reses` for every cluster & RE block.
/// Returns `(eb_means, eb_ses)` indexed by `[re_eq_idx][subgroup_global_idx][term_idx]`.
pub fn compute_mixed_blups(
    m: &MeFittedModel,
) -> (Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>) {
    let cache = match m.mixed_cache.as_ref() {
        Some(c) => c,
        None => return (Vec::new(), Vec::new()),
    };
    let n_eq = cache.re_layouts.len();
    let mut blups: Vec<Vec<Vec<f64>>> = vec![Vec::new(); n_eq];
    let mut ses: Vec<Vec<Vec<f64>>> = vec![Vec::new(); n_eq];

    let is_diag_r = matches!(cache.res_layout.cov_type, ResidualCovType::Independent);
    let g_mats: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| unpack_re_cov(lay, &cache.theta_opt))
        .collect();
    let s2 = if cache.res_layout.has_common_scale {
        cache.sigma_e * cache.sigma_e
    } else {
        1.0
    };

    let beta_act: Vec<f64> = cache
        .non_omitted_fe_idx
        .iter()
        .map(|&j| m.beta[j])
        .collect();

    for cl in &cache.clusters {
        if let Some(ref tree) = cl.weight_tree {
            // Exact two-pass conditional BLUP & posterior SD solver for 3+ level weighted nested models.
            let g_scaled: Vec<Vec<Vec<f64>>> = g_mats
                .iter()
                .map(|gm| gm.iter().map(|row| row.iter().map(|v| v * s2).collect()).collect())
                .collect();
            let lg_lvl_mats = build_lvl_lg_mats(tree, &g_scaled);
            let n = cl.y.len();
            let mut res = vec![0.0; n];
            for i in 0..n {
                let mut xb = 0.0;
                for j in 0..beta_act.len() {
                    xb += cl.x[i][j] * beta_act[j];
                }
                res[i] = cl.y[i] - xb;
            }
            struct NodeSol {
                lvl_idx: usize,
                gid: usize,
                a_mat: Vec<Vec<f64>>,
                d_vec: Vec<f64>,
                s_mat: Vec<Vec<f64>>,
                children: Vec<NodeSol>,
            }
            fn blup_down_up(
                node: &MixedWeightNode,
                tree: &MixedWeightTree,
                cl: &ClusterData,
                res: &[f64],
                lg_lvl_mats: &[Vec<Vec<f64>>],
                s2_inv: f64,
            ) -> Option<(Vec<Vec<f64>>, NodeSol)> {
                let lvl = node.lvl_idx;
                let q_upto: usize = tree.lvl_q[..=lvl].iter().sum();
                let u_q = tree.lvl_q[lvl];
                let q_anc = q_upto - u_q;
                let d_node = q_upto + 1; // [u_0..u_lvl, 1]
                let a_dim = q_anc + 1;   // [u_0..u_{lvl-1}, 1]
                let mut q_acc = vec![vec![0.0; d_node]; d_node];
                let mut ch_sols = Vec::new();
                if node.children.is_empty() {
                    let mut v = vec![0.0; d_node];
                    for &a in &node.obs {
                        let w1 = cl.w1[a].max(1e-12);
                        let mut off = 0usize;
                        for l in 0..=lvl {
                            for &zv in &tree.obs_z_by_lvl[a][l] {
                                v[off] = zv;
                                off += 1;
                            }
                        }
                        v[q_upto] = -res[a];
                        let sc = w1 * s2_inv;
                        for i in 0..d_node {
                            let vi = v[i] * sc;
                            if vi == 0.0 { continue; }
                            for j in i..d_node {
                                q_acc[i][j] += vi * v[j];
                            }
                        }
                    }
                    for i in 0..d_node {
                        for j in 0..i { q_acc[i][j] = q_acc[j][i]; }
                    }
                } else {
                    for ch in &node.children {
                        let (qc, sc) = blup_down_up(ch, tree, cl, res, lg_lvl_mats, s2_inv)?;
                        ch_sols.push(sc);
                        for i in 0..d_node {
                            for j in 0..d_node { q_acc[i][j] += qc[i][j]; }
                        }
                    }
                }
                // Extract Q_uu, Q_uA, Q_AA where `1` is at index `q_upto` (NOT `q_anc`!)
                let a_idxs: Vec<usize> = (0..q_anc).chain(std::iter::once(q_upto)).collect();
                let mut a_mat = vec![vec![0.0; q_anc]; u_q];
                let mut d_vec = vec![0.0; u_q];
                let mut s_mat = vec![vec![0.0; u_q]; u_q];
                let mut q_aa = vec![vec![0.0; a_dim]; a_dim];
                if u_q == 0 {
                    for i in 0..a_dim {
                        for j in 0..a_dim { q_aa[i][j] = q_acc[a_idxs[i]][a_idxs[j]]; }
                    }
                } else {
                    let lg = &lg_lvl_mats[lvl];
                    let mut q_uu_lg = vec![vec![0.0; u_q]; u_q];
                    for i in 0..u_q {
                        for k in 0..u_q {
                            let qik = q_acc[q_anc + i][q_anc + k];
                            if qik == 0.0 { continue; }
                            for j in 0..u_q { q_uu_lg[i][j] += qik * lg[k][j]; }
                        }
                    }
                    let mut m_mat = vec![vec![0.0; u_q]; u_q];
                    for i in 0..u_q {
                        for j in i..u_q {
                            let mut s = if i == j { 1.0 } else { 0.0 };
                            for k in 0..u_q { s += lg[k][i] * q_uu_lg[k][j]; }
                            m_mat[i][j] = s;
                            m_mat[j][i] = s;
                        }
                    }
                    let (lm, _) = chol_logdet(&m_mat)?;
                    let m_inv = chol_inv(&lm);
                    // B = L_G^T Q_uA (u_q x a_dim)
                    let mut b_mat = vec![vec![0.0; a_dim]; u_q];
                    for i in 0..u_q {
                        for k in 0..u_q {
                            let lki = lg[k][i];
                            if lki == 0.0 { continue; }
                            for j in 0..a_dim { b_mat[i][j] += lki * q_acc[q_anc + k][a_idxs[j]]; }
                        }
                    }
                    let minv_b = mat_mul(&m_inv, &b_mat);
                    let k_mat = mat_mul(lg, &minv_b);
                    for i in 0..u_q {
                        for j in 0..q_anc { a_mat[i][j] = -k_mat[i][j]; }
                        d_vec[i] = -k_mat[i][q_anc];
                    }
                    let lg_minv = mat_mul(lg, &m_inv);
                    s_mat = mat_mul_t_right(&lg_minv, lg);
                    // Reduced Q_AA = Q_AA - B^T M^{-1} B
                    for i in 0..a_dim {
                        for j in i..a_dim {
                            let mut sub = 0.0;
                            for k in 0..u_q { sub += b_mat[k][i] * minv_b[k][j]; }
                            let v = q_acc[a_idxs[i]][a_idxs[j]] - sub;
                            q_aa[i][j] = v;
                            q_aa[j][i] = v;
                        }
                    }
                }
                let w = node.w;
                if (w - 1.0).abs() > 1e-15 {
                    for row in &mut q_aa {
                        for v in row.iter_mut() { *v *= w; }
                    }
                }
                Some((
                    q_aa,
                    NodeSol {
                        lvl_idx: lvl,
                        gid: node.gid,
                        a_mat,
                        d_vec,
                        s_mat,
                        children: ch_sols,
                    },
                ))
            }
            fn blup_propagate(
                sol: &NodeSol,
                mu_anc: &[f64],
                sig_anc: &[Vec<f64>],
                out: &mut HashMap<(usize, usize), (Vec<f64>, Vec<f64>)>,
            ) {
                let q_anc = mu_anc.len();
                let u_q = sol.d_vec.len();
                let mut mu_u = sol.d_vec.clone();
                for i in 0..u_q {
                    for j in 0..q_anc { mu_u[i] += sol.a_mat[i][j] * mu_anc[j]; }
                }
                let a_sig = mat_mul(&sol.a_mat, sig_anc);
                let mut sig_uu = sol.s_mat.clone();
                for i in 0..u_q {
                    for j in 0..u_q {
                        let mut s = 0.0;
                        for k in 0..q_anc { s += a_sig[i][k] * sol.a_mat[j][k]; }
                        sig_uu[i][j] += s;
                    }
                }
                let se_u: Vec<f64> = (0..u_q).map(|i| sig_uu[i][i].max(0.0).sqrt()).collect();
                out.insert((sol.lvl_idx, sol.gid), (mu_u.clone(), se_u));
                if !sol.children.is_empty() {
                    let q_new = q_anc + u_q;
                    let mut mu_next = Vec::with_capacity(q_new);
                    mu_next.extend_from_slice(mu_anc);
                    mu_next.extend_from_slice(&mu_u);
                    let mut sig_next = vec![vec![0.0; q_new]; q_new];
                    for i in 0..q_anc {
                        for j in 0..q_anc { sig_next[i][j] = sig_anc[i][j]; }
                    }
                    for i in 0..u_q {
                        for j in 0..q_anc {
                            let c = a_sig[i][j];
                            sig_next[q_anc + i][j] = c;
                            sig_next[j][q_anc + i] = c;
                        }
                        for j in 0..u_q { sig_next[q_anc + i][q_anc + j] = sig_uu[i][j]; }
                    }
                    for ch in &sol.children {
                        blup_propagate(ch, &mu_next, &sig_next, out);
                    }
                }
            }
            if let Some((_, root_sol)) = blup_down_up(&tree.root, tree, cl, &res, &lg_lvl_mats, 1.0 / s2.max(1e-18)) {
                let mut node_res: HashMap<(usize, usize), (Vec<f64>, Vec<f64>)> = HashMap::new();
                blup_propagate(&root_sol, &[], &[], &mut node_res);
                let mut eq_off = vec![0usize; n_eq];
                let mut eq_lvl = vec![0usize; n_eq];
                for (li, eqs) in tree.lvl_eq_idxs.iter().enumerate() {
                    let mut off = 0usize;
                    for &ei in eqs {
                        eq_lvl[ei] = li;
                        eq_off[ei] = off;
                        off += cache.re_layouts[ei].q;
                    }
                }
                for blk in &cl.re_blocks {
                    let li = eq_lvl[blk.eq_idx];
                    let off = eq_off[blk.eq_idx];
                    let bq = blk.q;
                    for sg in &blk.sub_groups {
                        let local_a = sg.local_rows[0];
                        let loc_i = cl.local_idx[local_a];
                        let gid = m.row_group_ids[li][loc_i];
                        if let Some((mu_l, se_l)) = node_res.get(&(li, gid)) {
                            blups[blk.eq_idx].push(mu_l[off..off + bq].to_vec());
                            ses[blk.eq_idx].push(se_l[off..off + bq].to_vec());
                        } else {
                            blups[blk.eq_idx].push(vec![0.0; bq]);
                            ses[blk.eq_idx].push(vec![0.0; bq]);
                        }
                    }
                }
            }
            continue;
        }
        let n = cl.y.len();
        let mut r_mat = build_cluster_r(cl, &cache.res_layout, &cache.theta_opt, &cache.spatial_metric);
        if cache.res_layout.has_common_scale {
            for row in &mut r_mat {
                for v in row.iter_mut() {
                    *v *= s2;
                }
            }
        }
        let g_scaled: Vec<Vec<Vec<f64>>> = g_mats
            .iter()
            .map(|gm| gm.iter().map(|row| row.iter().map(|v| v * s2).collect()).collect())
            .collect();
        let Some(rfac) = ClusterRFactor::from_r(&r_mat, &cl.w1, is_diag_r) else {
            continue;
        };
        let (z, lg, g_full) = build_cluster_z_g(cl, &g_scaled);
        let q = lg.len();
        if q == 0 {
            continue;
        }
        let mut res = vec![0.0; n];
        for i in 0..n {
            let mut xb = 0.0;
            for j in 0..beta_act.len() {
                xb += cl.x[i][j] * beta_act[j];
            }
            res[i] = cl.y[i] - xb;
        }
        // Compute V_i^{-1} directly via Woodbury
        let rinv_z = rfac.solve_mat(&z);
        let rinv_r = rfac.solve_vec(&res);
        let zlg = mat_mul(&z, &lg);
        let rinv_zlg = mat_mul(&rinv_z, &lg);
        let mut h = mat_mul_t_left(&zlg, &rinv_zlg);
        for i in 0..q {
            h[i][i] += 1.0;
        }
        symmetrize(&mut h);
        let Some((lh, _)) = chol_logdet(&h) else {
            continue;
        };
        let rhs = mat_t_vec(&zlg, &rinv_r);
        let y_h = solve_lower(&lh, &rhs);
        let sol_h = solve_upper_from_lower(&lh, &y_h);
        let corr = mat_vec(&rinv_zlg, &sol_h);
        let vinv_r: Vec<f64> = rinv_r.iter().zip(corr.iter()).map(|(a, b)| a - b).collect();

        let zt_vr = mat_t_vec(&z, &vinv_r);
        let u_vec = mat_vec(&g_full, &zt_vr);

        // Conditional variance of u: G - G Z^T V^{-1} Z G
        let rinv_z_g = mat_mul(&rinv_z, &g_full);
        let rhs_zg = mat_mul_t_left(&zlg, &rinv_z_g);
        let sol_zg = chol_solve_mat(&lh, &rhs_zg);
        let corr_zg = mat_mul(&rinv_zlg, &sol_zg);
        let vinv_z_g: Vec<Vec<f64>> = rinv_z_g
            .iter()
            .zip(corr_zg.iter())
            .map(|(a, b)| a.iter().zip(b.iter()).map(|(x, y)| x - y).collect())
            .collect();
        let gz_vinv_zg = mat_mul(&g_full, &mat_mul_t_left(&z, &vinv_z_g));

        let mut off = 0usize;
        for blk in &cl.re_blocks {
            let bq = blk.q;
            for _sg in &blk.sub_groups {
                let u_sg: Vec<f64> = (0..bq).map(|j| u_vec[off + j]).collect();
                let se_sg: Vec<f64> = (0..bq)
                    .map(|j| (g_full[off + j][off + j] - gz_vinv_zg[off + j][off + j]).max(0.0).sqrt())
                    .collect();
                blups[blk.eq_idx].push(u_sg);
                ses[blk.eq_idx].push(se_sg);
                off += bq;
            }
        }
    }

    (blups, ses)
}

/// Compute within-cluster marginal covariance matrix `V_i` (`n_i x n_i`) for cluster index `ci`.
pub fn compute_cluster_wcov(m: &MeFittedModel, ci: usize) -> Option<(String, Vec<usize>, Vec<Vec<f64>>)> {
    let cache = m.mixed_cache.as_ref()?;
    let cl = cache.clusters.get(ci)?;
    let v = eval_cluster_v(cl, cache, &cache.theta_opt, cache.sigma_e);
    Some((cl.id_label.clone(), cl.rows.clone(), v))
}

pub fn compute_cluster_g(m: &MeFittedModel, ci: usize) -> Option<crate::matrix::StataMatrix> {
    let cache = m.mixed_cache.as_ref()?;
    let cl = cache.clusters.get(ci)?;
    let s2 = if cache.res_layout.has_common_scale {
        cache.sigma_e * cache.sigma_e
    } else {
        1.0
    };
    let g_mats: Vec<Vec<Vec<f64>>> = cache
        .re_layouts
        .iter()
        .map(|lay| unpack_re_cov(lay, &cache.theta_opt))
        .collect();
    let total_q: usize = cl
        .re_blocks
        .iter()
        .map(|blk| blk.sub_groups.len() * blk.q)
        .sum();
    let mut data = vec![0.0; total_q * total_q];
    let mut names = Vec::with_capacity(total_q);
    let mut eqs = Vec::with_capacity(total_q);
    let mut offset = 0usize;
    for blk in &cl.re_blocks {
        let gm = &g_mats[blk.eq_idx];
        let q = blk.q;
        let eq_lbl = m.re_covs.get(blk.eq_idx).map(|r| r.label.as_str()).unwrap_or("");
        let tnames = m.re_covs.get(blk.eq_idx).map(|r| &r.term_names);
        for _sg in &blk.sub_groups {
            for a in 0..q {
                let tn = tnames
                    .and_then(|t| t.get(a))
                    .map(|s| s.as_str())
                    .unwrap_or("_cons");
                names.push(tn.to_string());
                eqs.push(eq_lbl.to_string());
                for b in 0..q {
                    data[(offset + a) * total_q + (offset + b)] = gm[a][b] * s2;
                }
            }
            offset += q;
        }
    }
    Some(crate::matrix::StataMatrix {
        rows: total_q,
        cols: total_q,
        data,
        row_names: names.clone(),
        col_names: names,
        row_eqs: eqs.clone(),
        col_eqs: eqs,
    })
}

pub enum MixedPredictMode {
    Xb,
    Stdp,
    Fitted { relevel: Option<String> },
    Residuals { relevel: Option<String> },
    Rstandard { relevel: Option<String> },
    Reffects { relevel: Option<String> },
    Reses { relevel: Option<String> },
}

/// Compute predictions for `mixed` over all rows of `dataset` (or sample mask).
/// Returns list of `(var_label, values_len_n_dataset)`.
pub fn predict_mixed(
    m: &MeFittedModel,
    dataset: &Dataset,
    mode: &MixedPredictMode,
) -> Result<Vec<(String, Vec<Option<f64>>)>, String> {
    let cache = m
        .mixed_cache
        .as_ref()
        .ok_or_else(|| rc_err(301, "mixed model state unavailable"))?;
    let n_total = dataset.row_count();
    let beta_act: Vec<f64> = cache
        .non_omitted_fe_idx
        .iter()
        .map(|&j| m.beta[j])
        .collect();

    // Helper: evaluate xb at a dataset row
    let eval_xb = |row_idx: usize| -> Option<f64> {
        let row = &dataset.rows[row_idx];
        let mut s = 0.0;
        let mut k = 0usize;
        for (j, term) in m.x_terms.iter().enumerate() {
            if !cache.non_omitted_fe_idx.contains(&j) {
                continue;
            }
            let v = term.eval(row)?;
            s += v * beta_act[k];
            k += 1;
        }
        if m.has_intercept {
            let cons_pos = m.x_terms.len();
            if cache.non_omitted_fe_idx.contains(&cons_pos) {
                s += beta_act[k];
            }
        }
        Some(s)
    };

    let eval_x_vec = |row_idx: usize| -> Option<Vec<f64>> {
        let row = &dataset.rows[row_idx];
        let mut out = Vec::with_capacity(beta_act.len());
        for (j, term) in m.x_terms.iter().enumerate() {
            if !cache.non_omitted_fe_idx.contains(&j) {
                continue;
            }
            out.push(term.eval(row)?);
        }
        if m.has_intercept {
            let cons_pos = m.x_terms.len();
            if cache.non_omitted_fe_idx.contains(&cons_pos) {
                out.push(1.0);
            }
        }
        Some(out)
    };

    match mode {
        MixedPredictMode::Xb => {
            let vals: Vec<Option<f64>> = (0..n_total).map(eval_xb).collect();
            Ok(vec![("Linear prediction, fixed portion".to_string(), vals)])
        }
        MixedPredictMode::Stdp => {
            let v_use = m.v_kr.as_ref().unwrap_or(&cache.phi_fe);
            let vals: Vec<Option<f64>> = (0..n_total)
                .map(|r| {
                    let xv = eval_x_vec(r)?;
                    let vx = mat_vec(v_use, &xv);
                    Some(dot(&xv, &vx).max(0.0).sqrt())
                })
                .collect();
            Ok(vec![("S.E. of linear prediction".to_string(), vals)])
        }
        MixedPredictMode::Fitted { relevel }
        | MixedPredictMode::Residuals { relevel }
        | MixedPredictMode::Rstandard { relevel } => {
            let max_eq_idx = if let Some(rl) = relevel {
                let target = rl.to_ascii_lowercase();
                m.re_specs
                    .iter()
                    .rposition(|sp| sp.level_var.to_ascii_lowercase() == target)
                    .ok_or_else(|| rc_err(198, format!("level {rl} not found in model")))?
            } else {
                m.re_specs.len().saturating_sub(1)
            };
            let (blups, _) = compute_mixed_blups(m);
            let n_eq = m.re_specs.len();
            // Build key -> u_sg lookup per equation (completely independent of fit-time row indices!)
            let mut eq_key_to_u: Vec<HashMap<String, Vec<f64>>> = vec![HashMap::new(); n_eq];
            let mut eq_r_col_map: Vec<HashMap<String, HashMap<String, usize>>> =
                vec![HashMap::new(); n_eq];
            let mut sg_cursor = vec![0usize; n_eq];
            for cl in &cache.clusters {
                for blk in &cl.re_blocks {
                    for sg in &blk.sub_groups {
                        let sg_id = sg_cursor[blk.eq_idx];
                        sg_cursor[blk.eq_idx] += 1;
                        if let Some(u_sg) = blups.get(blk.eq_idx).and_then(|v| v.get(sg_id)) {
                            eq_key_to_u[blk.eq_idx].insert(sg.key.clone(), u_sg.clone());
                            if !sg.r_key_strings.is_empty() {
                                let cmap: HashMap<String, usize> = sg
                                    .r_key_strings
                                    .iter()
                                    .enumerate()
                                    .map(|(j, ks)| (ks.clone(), j))
                                    .collect();
                                eq_r_col_map[blk.eq_idx].insert(sg.key.clone(), cmap);
                            }
                        }
                    }
                }
            }
            // Resolve live column indices for `m.ivars`, `sp.r_var`, and `depvar`
            let lvl_cols: Vec<Option<usize>> = m
                .ivars
                .iter()
                .map(|nm| {
                    if nm.eq_ignore_ascii_case("_all") {
                        None
                    } else {
                        dataset.column_index(nm).ok()
                    }
                })
                .collect();
            let eq_lvl_idx: Vec<usize> = m
                .re_specs
                .iter()
                .map(|sp| {
                    m.ivars
                        .iter()
                        .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
                        .unwrap_or(0)
                })
                .collect();
            let eq_r_cols: Vec<Option<usize>> = m
                .re_specs
                .iter()
                .map(|sp| sp.r_var.as_deref().and_then(|rv| dataset.column_index(rv).ok()))
                .collect();
            let live_y_col = m.depvars.first().and_then(|nm| dataset.column_index(nm).ok());
            let any_is_all = m.re_specs.iter().any(|sp| sp.is_all);
            let cluster_var_col = if any_is_all {
                None
            } else {
                lvl_cols.first().copied().flatten()
            };
            let live_cluster_key = |row: &[Cell]| -> String {
                if let Some(tc) = cluster_var_col {
                    match &row[tc] {
                        Cell::Number(v) => format!("n:{:020.6}", v + 1e12),
                        Cell::String(s) => format!("s:{s}"),
                        Cell::Missing | Cell::ExtendedMissing(_) => ".".to_string(),
                    }
                } else {
                    "_all".to_string()
                }
            };
            let live_level_key = |row: &[Cell], li: usize| -> String {
                if lvl_cols[li].is_none() {
                    return "_all".to_string();
                }
                let mut key = String::new();
                for prev in 0..=li {
                    if prev > 0 {
                        key.push('\x1f');
                    }
                    if let Some(c) = lvl_cols[prev] {
                        key.push_str(&cell_key(&row[c]));
                    } else {
                        key.push_str("_all");
                    }
                }
                key
            };

            let mut zu = vec![Some(0.0); n_total];
            for (r, zu_r) in zu.iter_mut().enumerate() {
                let row = &dataset.rows[r];
                let mut s = 0.0;
                let mut row_ok = true;
                for eq_idx in 0..=max_eq_idx.min(n_eq.saturating_sub(1)) {
                    let sp = &m.re_specs[eq_idx];
                    if let Some(rc) = eq_r_cols[eq_idx] {
                        let ck = live_cluster_key(row);
                        let rk = cell_key(&row[rc]);
                        if sp.cov_type == ReCovType::Exchangeable && !eq_r_col_map[eq_idx].is_empty() {
                            if let (Some(u_sg), Some(cmap)) = (
                                eq_key_to_u[eq_idx].get(&ck),
                                eq_r_col_map[eq_idx].get(&ck),
                            ) {
                                if let Some(&cj) = cmap.get(&rk) {
                                    s += u_sg.get(cj).copied().unwrap_or(0.0);
                                }
                            } else {
                                let full_k = format!("{ck}\x1f{rk}");
                                if let Some(u_sg) = eq_key_to_u[eq_idx].get(&full_k) {
                                    s += u_sg.first().copied().unwrap_or(0.0);
                                }
                            }
                        } else {
                            let full_k = format!("{ck}\x1f{rk}");
                            if let Some(u_sg) = eq_key_to_u[eq_idx].get(&full_k) {
                                s += u_sg.first().copied().unwrap_or(0.0);
                            }
                        }
                    } else {
                        let add_cons = m
                            .re_term_names
                            .get(eq_idx)
                            .and_then(|v| v.last())
                            .map(|s| s.as_str())
                            == Some("_cons");
                        let mut zv = Vec::new();
                        for t in &m.re_terms[eq_idx] {
                            let Some(val) = t.eval(row) else {
                                row_ok = false;
                                break;
                            };
                            zv.push(val);
                        }
                        if !row_ok {
                            break;
                        }
                        if add_cons {
                            zv.push(1.0);
                        }
                        let lk = live_level_key(row, eq_lvl_idx[eq_idx]);
                        if let Some(u_sg) = eq_key_to_u[eq_idx].get(&lk) {
                            for (j, &zval) in zv.iter().enumerate() {
                                s += zval * u_sg.get(j).copied().unwrap_or(0.0);
                            }
                        }
                    }
                }
                *zu_r = if row_ok { Some(s) } else { None };
            }
            let is_res = matches!(mode, MixedPredictMode::Residuals { .. });
            let is_rstd = matches!(mode, MixedPredictMode::Rstandard { .. });
            if !is_res && !is_rstd {
                let vals: Vec<Option<f64>> = (0..n_total)
                    .map(|r| Some(eval_xb(r)? + zu[r]?))
                    .collect();
                return Ok(vec![("Fitted values, fixed + random".to_string(), vals)]);
            }
            let mut vals = vec![None; n_total];
            if is_res {
                if let Some(yc) = live_y_col {
                    for r in 0..n_total {
                        if let (Some(y), Some(xb), Some(zv)) = (dataset.rows[r][yc].as_number(), eval_xb(r), zu[r]) {
                            vals[r] = Some(y - xb - zv);
                        }
                    }
                }
                Ok(vec![("Residuals".to_string(), vals)])
            } else {
                let is_diag_r = matches!(cache.res_layout.cov_type, ResidualCovType::Independent);
                let s2 = if cache.res_layout.has_common_scale {
                    cache.sigma_e * cache.sigma_e
                } else {
                    1.0
                };
                if let Some(yc) = live_y_col {
                    let mut in_sample_w1: HashMap<usize, f64> = HashMap::new();
                    for cl in &cache.clusters {
                        for (a, &orig_r) in cl.rows.iter().enumerate() {
                            if let Some(&w) = cl.w1.get(a) {
                                in_sample_w1.insert(orig_r, w);
                            }
                        }
                    }
                    let w1_expr_opt = m
                        .wexp
                        .as_deref()
                        .map(|we| we.trim().trim_start_matches('=').trim().to_string())
                        .filter(|s| !s.is_empty());
                    let eval_live_w1 = |r: usize| -> f64 {
                        if let Some(&w) = in_sample_w1.get(&r) {
                            return w.max(1e-15);
                        }
                        if let Some(ref wexpr) = w1_expr_opt {
                            let env = crate::expression::EvalEnv::row(dataset, r, "", std::path::Path::new("."));
                            if let Ok(Cell::Number(v)) = crate::expression::evaluate(wexpr, &env) {
                                if v.is_finite() && v > 0.0 {
                                    return v;
                                }
                            }
                        }
                        1.0
                    };
                    if is_diag_r && cache.res_layout.n_by <= 1 {
                        let sd_e = if cache.res_layout.explicit_scale_param {
                            cache.theta_opt[cache.res_layout.offset + cache.res_layout.n_params - 1]
                                .clamp(-20.0, 20.0)
                                .exp()
                        } else {
                            s2.max(1e-18).sqrt()
                        };
                        for r in 0..n_total {
                            if let (Some(y), Some(xb), Some(zv)) = (dataset.rows[r][yc].as_number(), eval_xb(r), zu[r]) {
                                let w1 = eval_live_w1(r);
                                vals[r] = Some((y - xb - zv) * w1.sqrt() / sd_e);
                            }
                        }
                    } else {
                        // Resolve live residual auxiliary columns
                        let live_by_col = cache
                            .by_col
                            .and_then(|_| m.resid.as_ref()?.spec.by_var.as_deref())
                            .and_then(|bv| dataset.column_index(bv).ok());
                        let live_t_col = cache
                            .t_col
                            .and_then(|_| m.resid.as_ref()?.spec.t_var.as_deref())
                            .and_then(|tv| dataset.column_index(tv).ok());
                        let live_coord_cols: Vec<usize> = m
                            .resid
                            .as_ref()
                            .map(|res| {
                                res.spec
                                    .coordinates
                                    .iter()
                                    .filter_map(|cv| dataset.column_index(cv).ok())
                                    .collect()
                            })
                            .unwrap_or_default();
                        let by_lbl_map: HashMap<String, usize> = cache
                            .by_labels
                            .iter()
                            .enumerate()
                            .map(|(i, s)| (s.clone(), i))
                            .collect();
                        let mut live_clusters: BTreeMap<String, Vec<usize>> = BTreeMap::new();
                        let res_lvl_idx_opt = lvl_cols.iter().rposition(|c| c.is_some());
                        for r in 0..n_total {
                            if dataset.rows[r][yc].as_number().is_none() || eval_xb(r).is_none() || zu[r].is_none() {
                                continue;
                            }
                            let ck = match res_lvl_idx_opt {
                                Some(rli) => live_level_key(&dataset.rows[r], rli),
                                None => "_all".to_string(),
                            };
                            live_clusters.entry(ck).or_default().push(r);
                        }
                        for (_, mut live_rows) in live_clusters {
                            if let Some(tc) = live_t_col {
                                live_rows.sort_by(|&a, &b| {
                                    let ta = dataset.rows[a][tc].as_number().unwrap_or(0.0);
                                    let tb = dataset.rows[b][tc].as_number().unwrap_or(0.0);
                                    ta.total_cmp(&tb)
                                });
                            }
                            let n = live_rows.len();
                            let w1_vec: Vec<f64> = live_rows
                                .iter()
                                .map(|&r| eval_live_w1(r))
                                .collect();
                            let raw_r: Vec<f64> = live_rows
                                .iter()
                                .map(|&r| {
                                    let y = dataset.rows[r][yc].as_number().unwrap();
                                    let xb = eval_xb(r).unwrap();
                                    y - xb - zu[r].unwrap()
                                })
                                .collect();
                            let t_vals = live_t_col.map(|tc| {
                                live_rows
                                    .iter()
                                    .map(|&r| dataset.rows[r][tc].as_number().unwrap_or(0.0))
                                    .collect::<Vec<_>>()
                            });
                            let t_idx = live_t_col.map(|tc| {
                                live_rows
                                    .iter()
                                    .map(|&r| {
                                        let v = dataset.rows[r][tc].as_number().unwrap_or(0.0);
                                        cache
                                            .t_levels
                                            .iter()
                                            .position(|&tl| (tl - v).abs() < 1e-12)
                                            .unwrap_or(0)
                                    })
                                    .collect::<Vec<_>>()
                            });
                            let by_ids = live_by_col.map(|bc| {
                                live_rows
                                    .iter()
                                    .map(|&r| {
                                        let v = dataset.rows[r][bc].as_number().unwrap_or(0.0);
                                        let lbl = value_label_for(dataset, bc, v);
                                        by_lbl_map.get(&lbl).copied().unwrap_or(0)
                                    })
                                    .collect::<Vec<_>>()
                            });
                            let dist_mat = if !live_coord_cols.is_empty() {
                                let coords: Vec<Vec<f64>> = live_rows
                                    .iter()
                                    .map(|&r| {
                                        live_coord_cols
                                            .iter()
                                            .map(|&cc| dataset.rows[r][cc].as_number().unwrap_or(0.0))
                                            .collect()
                                    })
                                    .collect();
                                let mut dm = vec![vec![0.0; n]; n];
                                for i in 0..n {
                                    for j in (i + 1)..n {
                                        let d = spatial_distance(
                                            &coords[i],
                                            &coords[j],
                                            &cache.spatial_metric,
                                        );
                                        dm[i][j] = d;
                                        dm[j][i] = d;
                                    }
                                }
                                Some(dm)
                            } else {
                                None
                            };
                            let tmp_cl = ClusterData {
                                id_label: String::new(),
                                id_num: None,
                                rows: live_rows.clone(),
                                local_idx: Vec::new(),
                                y: vec![0.0; n],
                                x: Vec::new(),
                                w1: w1_vec,
                                w2: 1.0,
                                t_vals,
                                t_idx,
                                by_ids,
                                dist_mat,
                                res_panel_ids: None,
                                re_blocks: Vec::new(),
                                weight_tree: None,
                            };
                            let mut r_mat = build_cluster_r(
                                &tmp_cl,
                                &cache.res_layout,
                                &cache.theta_opt,
                                &cache.spatial_metric,
                            );
                            if cache.res_layout.has_common_scale {
                                for row in &mut r_mat {
                                    for v in row.iter_mut() {
                                        *v *= s2;
                                    }
                                }
                            }
                            if let Some(rfac) = ClusterRFactor::from_r(&r_mat, &tmp_cl.w1, is_diag_r) {
                                let rstd = rfac.solve_lower_vec(&raw_r);
                                for (i, &ds_row) in live_rows.iter().enumerate() {
                                    vals[ds_row] = Some(rstd[i]);
                                }
                            }
                        }
                    }
                }
                Ok(vec![("Standardized residuals".to_string(), vals)])
            }
        }
        MixedPredictMode::Reffects { relevel } | MixedPredictMode::Reses { relevel } => {
            let is_se = matches!(mode, MixedPredictMode::Reses { .. });
            let (blups, ses) = compute_mixed_blups(m);
            let target_eqs: Vec<usize> = if let Some(rl) = relevel {
                let tl = rl.to_ascii_lowercase();
                m.re_specs
                    .iter()
                    .enumerate()
                    .filter(|(_, sp)| sp.level_var.to_ascii_lowercase() == tl)
                    .map(|(i, _)| i)
                    .collect()
            } else {
                (0..m.re_specs.len()).collect()
            };
            if target_eqs.is_empty() {
                return Err(rc_err(198, "relevel() not found in model"));
            }
            let lvl_cols: Vec<Option<usize>> = m
                .ivars
                .iter()
                .map(|nm| {
                    if nm.eq_ignore_ascii_case("_all") {
                        None
                    } else {
                        dataset.column_index(nm).ok()
                    }
                })
                .collect();
            let any_is_all = m.re_specs.iter().any(|sp| sp.is_all);
            let cluster_var_col = if any_is_all {
                None
            } else {
                lvl_cols.first().copied().flatten()
            };
            let live_cluster_key = |row: &[Cell]| -> String {
                if let Some(tc) = cluster_var_col {
                    match &row[tc] {
                        Cell::Number(v) => format!("n:{:020.6}", v + 1e12),
                        Cell::String(s) => format!("s:{s}"),
                        Cell::Missing | Cell::ExtendedMissing(_) => ".".to_string(),
                    }
                } else {
                    "_all".to_string()
                }
            };
            let mut out = Vec::new();
            for &eq_idx in &target_eqs {
                let sp = &m.re_specs[eq_idx];
                let lvl_name = &sp.level_var;
                let tnames = &m.re_term_names[eq_idx];
                let q = tnames.len();
                let mut cols_vals: Vec<Vec<Option<f64>>> = vec![vec![None; n_total]; q];
                let mut key_to_vec: HashMap<String, Vec<f64>> = HashMap::new();
                let mut r_col_map: HashMap<String, HashMap<String, usize>> = HashMap::new();
                let mut sg_cursor = 0usize;
                for cl in &cache.clusters {
                    for blk in &cl.re_blocks {
                        if blk.eq_idx != eq_idx {
                            continue;
                        }
                        for sg in &blk.sub_groups {
                            let src = if is_se { &ses[eq_idx] } else { &blups[eq_idx] };
                            if let Some(u_sg) = src.get(sg_cursor) {
                                key_to_vec.insert(sg.key.clone(), u_sg.clone());
                                if !sg.r_key_strings.is_empty() {
                                    let cmap: HashMap<String, usize> = sg
                                        .r_key_strings
                                        .iter()
                                        .enumerate()
                                        .map(|(j, ks)| (ks.clone(), j))
                                        .collect();
                                    r_col_map.insert(sg.key.clone(), cmap);
                                }
                            }
                            sg_cursor += 1;
                        }
                    }
                }
                let li = m
                    .ivars
                    .iter()
                    .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
                    .unwrap_or(0);
                let live_r_col = sp.r_var.as_deref().and_then(|rv| dataset.column_index(rv).ok());
                for r in 0..n_total {
                    let row = &dataset.rows[r];
                    if let Some(rc) = live_r_col {
                        let ck = live_cluster_key(row);
                        let rk = cell_key(&row[rc]);
                        if sp.cov_type == ReCovType::Exchangeable && !r_col_map.is_empty() {
                            if let (Some(u_sg), Some(cmap)) =
                                (key_to_vec.get(&ck), r_col_map.get(&ck))
                            {
                                if let Some(&cj) = cmap.get(&rk) {
                                    if let Some(&val) = u_sg.get(cj) {
                                        cols_vals[0][r] = Some(val);
                                    }
                                }
                            } else {
                                let fk = format!("{ck}\x1f{rk}");
                                if let Some(u_sg) = key_to_vec.get(&fk) {
                                    if let Some(&val) = u_sg.first() {
                                        cols_vals[0][r] = Some(val);
                                    }
                                }
                            }
                        } else {
                            let fk = format!("{ck}\x1f{rk}");
                            if let Some(u_sg) = key_to_vec.get(&fk) {
                                if let Some(&val) = u_sg.first() {
                                    cols_vals[0][r] = Some(val);
                                }
                            }
                        }
                    } else {
                        let key = if lvl_cols[li].is_none() {
                            "_all".to_string()
                        } else {
                            let mut k = String::new();
                            for prev in 0..=li {
                                if prev > 0 {
                                    k.push('\x1f');
                                }
                                if let Some(c) = lvl_cols[prev] {
                                    k.push_str(&cell_key(&row[c]));
                                } else {
                                    k.push_str("_all");
                                }
                            }
                            k
                        };
                        if let Some(u_sg) = key_to_vec.get(&key) {
                            for j in 0..q.min(u_sg.len()) {
                                cols_vals[j][r] = Some(u_sg[j]);
                            }
                        }
                    }
                }
                for (j, tn) in tnames.iter().enumerate() {
                    let lbl = if is_se {
                        format!("BLUP r.e. std. err. for {lvl_name}: {tn}")
                    } else {
                        format!("BLUP r.e. for {lvl_name}: {tn}")
                    };
                    out.push((lbl, cols_vals[j].clone()));
                }
            }
            Ok(out)
        }
    }
}

// ---------------------------------------------------------------------------
// Main `mixed` fitting entrypoint
// ---------------------------------------------------------------------------

fn value_label_for(dataset: &Dataset, col: usize, val: f64) -> String {
    let lbl_name = &dataset.variables[col].value_label;
    if !lbl_name.is_empty() {
        if let Some(set) = dataset.value_labels.iter().find(|s| s.name() == lbl_name) {
            let target = val.round() as i32;
            if let Some(entry) = set.entries().iter().find(|e| e.value() == target) {
                return entry.label().to_string();
            }
        }
    }
    if (val - val.round()).abs() < 1e-9 {
        format!("{}", val.round() as i64)
    } else {
        format!("{val}")
    }
}

fn cell_key(c: &Cell) -> String {
    match c {
        Cell::Number(v) => {
            if (*v - v.round()).abs() < 1e-9 {
                format!("{}", v.round() as i64)
            } else {
                format!("{v}")
            }
        }
        Cell::String(s) => s.clone(),
        Cell::Missing | Cell::ExtendedMissing(_) => ".".to_string(),
    }
}

fn percentile_sorted(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return 1.0;
    }
    let idx = ((p / 100.0) * (sorted.len() as f64 - 1.0)).clamp(0.0, (sorted.len() - 1) as f64);
    let lo = idx.floor() as usize;
    let hi = idx.ceil() as usize;
    let frac = idx - lo as f64;
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

pub fn fit_mixed_model(
    dataset: &Dataset,
    parsed: &ParsedMeCommand,
    sample_mask: &[bool],
    named_matrices: &HashMap<String, Matrix>,
    cmdline: &str,
    fe_weights_opt: Option<&[Option<f64>]>,
    re_weights_by_eq: &[Option<Vec<Option<f64>>>],
    svy_info: Option<&super::glmm::SvyGlmmInfo>,
) -> Result<MeFittedModel, String> {
    let is_svy = svy_info.is_some();
    if is_svy && parsed.reml {
        return Err(rc_err(198, "svy: mixed does not allow reml"));
    }
    if parsed.df_method.is_some() {
        if !parsed.reml {
            return Err(rc_err(198, "dfmethod() requires reml estimation"));
        }
        if fe_weights_opt.is_some() || re_weights_by_eq.iter().any(|o| o.is_some()) || is_svy {
            return Err(rc_err(198, "dfmethod() may not be combined with weights"));
        }
        if parsed.vce != MeVce::Oim {
            return Err(rc_err(198, "dfmethod() requires vce(oim)"));
        }
    }
    if parsed.dftable.is_some() && parsed.df_method.is_none() {
        return Err(rc_err(198, "dftable() requires dfmethod()"));
    }
    if matches!(
        parsed.residual_cov.cov_type,
        ResidualCovType::Unstructured | ResidualCovType::Banded(_)
    ) && parsed.residual_cov.t_var.is_none()
    {
        return Err(rc_err(198, "residuals(unstructured/banded) requires t(varname)"));
    }
    if parsed.residual_cov.cov_type.is_spatial() && parsed.residual_cov.coordinates.is_empty() {
        return Err(rc_err(198, "spatial residuals structure requires coordinates(varlist)"));
    }
    // 1. Parse depvar + FE RHS
    let fe_tokens: Vec<String> = parsed
        .fe_varlist
        .split_whitespace()
        .map(|s| s.to_string())
        .collect();
    if fe_tokens.is_empty() {
        return Err(rc_err(100, "varlist required"));
    }
    let depvar_name = fe_tokens[0].clone();
    let depvar_col = dataset.column_index(&depvar_name)?;
    let fe_rhs_tokens = &fe_tokens[1..];

    // Identify required columns for listwise deletion
    let mut required_cols = vec![depvar_col];
    for sp in &parsed.re_levels {
        if !sp.is_all {
            required_cols.push(dataset.column_index(&sp.level_var)?);
        }
    }
    if let Some(ref tv) = parsed.residual_cov.t_var {
        required_cols.push(dataset.column_index(tv)?);
    }
    if let Some(ref bv) = parsed.residual_cov.by_var {
        required_cols.push(dataset.column_index(bv)?);
    }
    for cv in &parsed.residual_cov.coordinates {
        required_cols.push(dataset.column_index(cv)?);
    }
    if let Some(ref cv) = parsed.clustvar {
        required_cols.push(dataset.column_index(cv)?);
    }
    if let Some(svy) = svy_info {
        if let Some(pc) = svy.psu_col {
            required_cols.push(pc);
        }
        if let Some(sc) = svy.strata_col {
            required_cols.push(sc);
        }
    }

    let fe_is_fw = matches!(parsed.fe_weight.as_ref().map(|(wt, _)| wt.as_str()), Some("fweight"));
    let any_re_fw = parsed.re_levels.iter().any(|sp| sp.fweight.is_some());
    let validate_weight = |v: f64, is_fw: bool| -> Result<bool, String> {
        if v < 0.0 {
            return Err(rc_err(402, "negative weights encountered"));
        }
        if v == 0.0 {
            return Ok(false);
        }
        if is_fw && (v - v.round()).abs() > 1e-6 {
            return Err(rc_err(401, "may not use noninteger frequency weights"));
        }
        Ok(true)
    };

    // Preliminary sample rows (before checking FE/RE RHS missingness)
    let mut prelim_rows: Vec<usize> = Vec::new();
    for r in 0..dataset.row_count() {
        if !sample_mask.get(r).copied().unwrap_or(false) {
            continue;
        }
        if !required_cols
            .iter()
            .all(|&c| !matches!(dataset.rows[r][c], Cell::Missing | Cell::ExtendedMissing(_)))
        {
            continue;
        }
        if dataset.rows[r][depvar_col].as_number().is_none() {
            continue;
        }
        if let Some(ws) = fe_weights_opt {
            let Some(wv) = ws.get(r).and_then(|v| *v) else {
                continue;
            };
            if !validate_weight(wv, fe_is_fw)? {
                continue;
            }
        }
        let mut re_w_ok = true;
        for (eq_idx, ws_opt) in re_weights_by_eq.iter().enumerate() {
            if let Some(ref ws) = ws_opt {
                let Some(wv) = ws.get(r).and_then(|v| *v) else {
                    re_w_ok = false;
                    break;
                };
                let eq_is_fw = parsed
                    .re_levels
                    .get(eq_idx)
                    .is_some_and(|sp| sp.fweight.is_some());
                if !validate_weight(wv, eq_is_fw)? {
                    re_w_ok = false;
                    break;
                }
            }
        }
        if !re_w_ok {
            continue;
        }
        prelim_rows.push(r);
    }
    if prelim_rows.is_empty() {
        return Err(rc_err(2000, "no observations"));
    }

    // 2. Expand FE design terms
    let has_intercept = !parsed.fe_noconstant;
    let (x_term_names, x_terms) =
        expand_rhs_design_with_cons(dataset, fe_rhs_tokens, &prelim_rows, has_intercept)?;

    // Determine which RE equations drop their implicit `_cons` when multiple equations
    // share the same `level_var` (block-diagonal specification).
    let re_drop_implicit_cons: Vec<bool> = (0..parsed.re_levels.len())
        .map(|idx| {
            let sp = &parsed.re_levels[idx];
            if sp.r_var.is_some() || sp.re_vars.is_empty() || sp.noconstant {
                return false;
            }
            let has_int_only_same_lvl = parsed.re_levels.iter().enumerate().any(|(j, other)| {
                j != idx
                    && other.r_var.is_none()
                    && other.re_vars.is_empty()
                    && !other.noconstant
                    && other.level_var.eq_ignore_ascii_case(&sp.level_var)
            });
            if has_int_only_same_lvl {
                return true;
            }
            parsed.re_levels[..idx].iter().any(|prev| {
                prev.r_var.is_none()
                    && !prev.re_vars.is_empty()
                    && !prev.noconstant
                    && prev.level_var.eq_ignore_ascii_case(&sp.level_var)
            })
        })
        .collect();

    // Expand RE design terms per equation
    let mut re_term_names: Vec<Vec<String>> = Vec::new();
    let mut re_terms: Vec<Vec<DesignTerm>> = Vec::new();
    for (idx, sp) in parsed.re_levels.iter().enumerate() {
        if let Some(ref rvar) = sp.r_var {
            let rv_col = dataset.column_index(rvar)?;
            let _ = rv_col;
            re_term_names.push(vec![format!("R.{rvar}")]);
            re_terms.push(Vec::new());
        } else {
            let add_cons = !sp.noconstant && !re_drop_implicit_cons[idx];
            let (mut tnames, tlist) =
                expand_rhs_design_with_cons(dataset, &sp.re_vars, &prelim_rows, !sp.noconstant)?;
            if add_cons {
                tnames.push("_cons".to_string());
            }
            if tnames.is_empty()
                && parsed.residual_cov.cov_type == ResidualCovType::Independent
                && parsed.residual_cov.by_var.is_none()
            {
                return Err(rc_err(
                    198,
                    "random-effects equation has no variables and noconstant was specified",
                ));
            }
            re_term_names.push(tnames);
            re_terms.push(tlist);
        }
    }

    // Final listwise sample rows (post covariate deletion for full design; then apply subpop if present)
    let full_svy_rows: Vec<usize> = prelim_rows
        .into_iter()
        .filter(|&r| {
            let row = &dataset.rows[r];
            let fe_ok = x_terms.iter().all(|t| t.eval(row).is_some());
            let re_ok = re_terms
                .iter()
                .all(|tl| tl.iter().all(|t| t.eval(row).is_some()));
            fe_ok && re_ok
        })
        .collect();
    let sample_rows: Vec<usize> = if let Some(sm) = svy_info.and_then(|s| s.subpop_mask.as_deref()) {
        let sr: Vec<usize> = full_svy_rows
            .iter()
            .copied()
            .filter(|&r| sm.get(r).copied().unwrap_or(false))
            .collect();
        if sr.is_empty() {
            return Err(rc_err(2000, "no observations in subpopulation"));
        }
        sr
    } else {
        full_svy_rows.clone()
    };
    let n_obs = sample_rows.len();
    if n_obs == 0 {
        return Err(rc_err(2000, "no observations"));
    }

    let mut final_mask = vec![false; dataset.row_count()];
    for &r in &sample_rows {
        final_mask[r] = true;
    }

    // 3. Detect collinear / zero-variance FE columns
    let p_raw = x_term_names.len() + if has_intercept { 1 } else { 0 };
    let mut fe_names = x_term_names.clone();
    if has_intercept {
        fe_names.push("_cons".to_string());
    }
    let mut x_raw = vec![vec![0.0; p_raw]; n_obs];
    for (i, &r) in sample_rows.iter().enumerate() {
        let row = &dataset.rows[r];
        for (j, t) in x_terms.iter().enumerate() {
            x_raw[i][j] = t.eval(row).unwrap_or(0.0);
        }
        if has_intercept {
            x_raw[i][x_terms.len()] = 1.0;
        }
    }
    let mut x_omitted = vec![false; p_raw];
    let mut x_omitted_reasons: Vec<Option<String>> = vec![None; p_raw];
    // Mark empty / zero columns and detect collinearity with sequential Gram-Schmidt
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut non_omitted_fe_idx = Vec::new();
    for j in 0..p_raw {
        let col: Vec<f64> = x_raw.iter().map(|r| r[j]).collect();
        let orig_norm: f64 = col.iter().map(|v| v * v).sum::<f64>().sqrt();
        if orig_norm < 1e-12 {
            x_omitted[j] = true;
            x_omitted_reasons[j] = Some("empty".to_string());
            continue;
        }
        let mut proj = col;
        for b in &basis {
            let d = dot(&proj, b);
            for (v, bv) in proj.iter_mut().zip(b.iter()) {
                *v -= d * bv;
            }
        }
        let res_norm: f64 = proj.iter().map(|v| v * v).sum::<f64>().sqrt();
        if res_norm < 1e-7 * orig_norm {
            x_omitted[j] = true;
            x_omitted_reasons[j] = Some("omitted".to_string());
        } else {
            for v in &mut proj {
                *v /= res_norm;
            }
            basis.push(proj);
            non_omitted_fe_idx.push(j);
        }
    }
    let p_fe = non_omitted_fe_idx.len();

    // 4. Build nesting hierarchy (`ivars`) and `groups`
    let mut ivars: Vec<String> = Vec::new();
    let mut ivar_cols: Vec<Option<usize>> = Vec::new();
    let mut re_eq_is_all = Vec::new();
    for sp in &parsed.re_levels {
        re_eq_is_all.push(sp.is_all);
        if !ivars.iter().any(|x| x.eq_ignore_ascii_case(&sp.level_var)) {
            ivars.push(sp.level_var.clone());
            ivar_cols.push(if sp.is_all {
                None
            } else {
                Some(dataset.column_index(&sp.level_var)?)
            });
        }
    }

    let is_crossed = parsed.re_levels.iter().any(|sp| sp.r_var.is_some());
    let any_is_all = parsed.re_levels.iter().any(|sp| sp.is_all);
    let top_level_var = if any_is_all {
        "_all".to_string()
    } else {
        ivars.first().cloned().unwrap_or_else(|| "_all".to_string())
    };
    let top_var_col = if any_is_all {
        None
    } else {
        ivar_cols.first().copied().flatten()
    };

    // Build path-keyed group summaries for each unique level
    let mut groups: Vec<MeGroupSummary> = Vec::new();
    let mut row_group_ids: Vec<Vec<usize>> = vec![vec![0; n_obs]; ivars.len()];
    let mut group_keys: Vec<Vec<String>> = vec![Vec::new(); ivars.len()];
    for lvl_idx in 0..ivars.len() {
        let mut key_to_id: BTreeMap<String, usize> = BTreeMap::new();
        let mut counts: Vec<usize> = Vec::new();
        for (i, &r) in sample_rows.iter().enumerate() {
            let key = if ivars[lvl_idx].eq_ignore_ascii_case("_all") {
                "_all".to_string()
            } else {
                let mut k = String::new();
                for prev in 0..=lvl_idx {
                    if prev > 0 {
                        k.push('\x1f');
                    }
                    if let Some(c) = ivar_cols[prev] {
                        k.push_str(&cell_key(&dataset.rows[r][c]));
                    } else {
                        k.push_str("_all");
                    }
                }
                k
            };
            let gid = if let Some(&id) = key_to_id.get(&key) {
                counts[id] += 1;
                id
            } else {
                let id = counts.len();
                key_to_id.insert(key.clone(), id);
                group_keys[lvl_idx].push(key);
                counts.push(1);
                id
            };
            row_group_ids[lvl_idx][i] = gid;
        }
        let n_g = counts.len();
        let min_c = counts.iter().copied().min().unwrap_or(0);
        let max_c = counts.iter().copied().max().unwrap_or(0);
        let avg_c = n_obs as f64 / n_g.max(1) as f64;
        groups.push(MeGroupSummary {
            name: ivars[lvl_idx].clone(),
            n_groups: n_g,
            min: min_c,
            avg: avg_c,
            max: max_c,
        });
    }

    // Residual ancillary columns
    let t_col = match parsed.residual_cov.t_var {
        Some(ref tv) => Some(dataset.column_index(tv)?),
        None => None,
    };
    let by_col = match parsed.residual_cov.by_var {
        Some(ref bv) => Some(dataset.column_index(bv)?),
        None => None,
    };
    let coord_cols: Vec<usize> = parsed
        .residual_cov
        .coordinates
        .iter()
        .map(|cv| dataset.column_index(cv))
        .collect::<Result<Vec<_>, _>>()?;

    let mut t_levels: Vec<f64> = Vec::new();
    let mut t_map: HashMap<u64, usize> = HashMap::new();
    if let Some(tc) = t_col {
        let mut vals: Vec<f64> = sample_rows
            .iter()
            .filter_map(|&r| dataset.rows[r][tc].as_number())
            .collect();
        vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        for v in vals {
            if t_levels.last().is_none_or(|&last| (last - v).abs() > 1e-12) {
                t_map.insert(v.to_bits(), t_levels.len());
                t_levels.push(v);
            }
        }
        // Check duplicate time values within the lowest-level named residual panels
        if !matches!(parsed.residual_cov.cov_type, ResidualCovType::Independent) {
            let mut seen_pt: HashMap<usize, Vec<f64>> = HashMap::new();
            let res_lvl_idx_opt = ivars.iter().rposition(|v| v != "_all");
            let panel_ids = res_lvl_idx_opt.and_then(|idx| row_group_ids.get(idx));
            for (i, &r) in sample_rows.iter().enumerate() {
                if let Some(tv) = dataset.rows[r][tc].as_number() {
                    let pid = panel_ids.map(|v| v[i]).unwrap_or(0);
                    let list = seen_pt.entry(pid).or_default();
                    if list.iter().any(|&prev| (prev - tv).abs() < 1e-12) {
                        return Err(rc_err(
                            459,
                            "time variable has duplicate values within residual panels",
                        ));
                    }
                    list.push(tv);
                }
            }
        }
    }

    let mut by_labels: Vec<String> = Vec::new();
    let mut by_val_to_id: BTreeMap<String, usize> = BTreeMap::new();
    if let Some(bc) = by_col {
        let mut by_raw: Vec<(f64, String)> = Vec::new();
        for &r in &sample_rows {
            if let Some(v) = dataset.rows[r][bc].as_number() {
                by_raw.push((v, value_label_for(dataset, bc, v)));
            }
        }
        by_raw.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        for (v, lbl) in by_raw {
            let k = format!("{:.12}", v);
            by_val_to_id.entry(k).or_insert_with(|| {
                let id = by_labels.len();
                by_labels.push(lbl);
                id
            });
        }
    }

    // 5. Partition `sample_rows` into independent topmost clusters
    let mut cluster_map: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, &r) in sample_rows.iter().enumerate() {
        let key = if let Some(tc) = top_var_col {
            match &dataset.rows[r][tc] {
                Cell::Number(v) => format!("n:{:020.6}", v + 1e12),
                Cell::String(s) => format!("s:{s}"),
                Cell::Missing | Cell::ExtendedMissing(_) => ".".to_string(),
            }
        } else {
            "_all".to_string()
        };
        cluster_map.entry(key).or_default().push(i);
    }

    if parsed.residual_cov.by_var.is_some()
        && parsed.residual_cov.cov_type != ResidualCovType::Independent
    {
        return Err(rc_err(
            198,
            "residuals(..., by()) is only supported with residuals(independent)",
        ));
    }
    if parsed.df_method == Some(DfMethod::Repeated) {
        let n_named = ivars.iter().filter(|v| v.as_str() != "_all").count();
        if is_crossed || n_named != 1 {
            return Err(rc_err(
                198,
                "dfmethod(repeated) is only allowed for two-level nested models",
            ));
        }
    }

    // Reject iweight on mixed, and reject reml with vce(robust|cluster|svy) or weights
    if matches!(parsed.fe_weight.as_ref().map(|(wt, _)| wt.as_str()), Some("iweight"))
        || parsed.re_levels.iter().any(|sp| sp.iweight.is_some())
    {
        return Err(rc_err(101, "iweights not allowed with mixed"));
    }
    let any_weight_present = parsed.fe_weight.is_some()
        || re_weights_by_eq.iter().any(|o| o.is_some())
        || is_svy;
    if parsed.reml {
        if is_svy || matches!(parsed.vce, MeVce::Robust | MeVce::Cluster) {
            return Err(rc_err(198, "vce(robust/cluster) not allowed with reml"));
        }
        if any_weight_present {
            return Err(rc_err(198, "weights not allowed with reml"));
        }
    }

    // Weight-type consistency validation across all levels
    let mut wtype_set: Option<&str> = None;
    if let Some((ref wt, _)) = parsed.fe_weight {
        wtype_set = Some(wt.as_str());
    }
    if is_svy {
        if let Some(wt) = wtype_set {
            if wt != "pweight" {
                return Err(rc_err(198, "may not mix different weight types across levels"));
            }
        }
        wtype_set = Some("pweight");
    }
    for sp in &parsed.re_levels {
        let cnt = sp.fweight.is_some() as u8 + sp.pweight.is_some() as u8 + sp.iweight.is_some() as u8;
        if cnt > 1 {
            return Err(rc_err(198, "only one weight option allowed per random-effects level"));
        }
        let eq_wt = if sp.fweight.is_some() {
            Some("fweight")
        } else if sp.pweight.is_some() {
            Some("pweight")
        } else if sp.iweight.is_some() {
            Some("iweight")
        } else {
            None
        };
        if let Some(wt) = eq_wt {
            if let Some(prev) = wtype_set {
                if prev != wt {
                    return Err(rc_err(198, "may not mix different weight types across levels"));
                }
            } else {
                wtype_set = Some(wt);
            }
        }
    }

    // Level-1 and higher-level weights (inspect ALL RE equations, not just the first!)
    let (wtype, wexp) = match parsed.fe_weight {
        Some((ref wt, ref wv)) => (Some(wt.clone()), Some(format!("= {wv}"))),
        None => (None, None),
    };
    let is_fweight = fe_is_fw || any_re_fw;
    let mut top_re_w_eq: Option<usize> = None;
    let mut deeper_re_w_eqs: Vec<usize> = Vec::new();
    let mut lvl_w_eq: Vec<Option<usize>> = vec![None; ivars.len()];
    for (eq_idx, ws_opt) in re_weights_by_eq.iter().enumerate() {
        if ws_opt.is_none() {
            continue;
        }
        let sp = &parsed.re_levels[eq_idx];
        let li = ivars
            .iter()
            .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
            .unwrap_or(0);
        if lvl_w_eq[li].is_none() {
            lvl_w_eq[li] = Some(eq_idx);
        }
        if li == 0 && top_re_w_eq.is_none() {
            top_re_w_eq = Some(eq_idx);
        } else if li > 0 {
            deeper_re_w_eqs.push(eq_idx);
        }
    }
    let has_deeper_weights = !deeper_re_w_eqs.is_empty();
    let is_diag_r_fit = parsed.residual_cov.cov_type == ResidualCovType::Independent;
    if has_deeper_weights {
        if is_crossed || !is_diag_r_fit || parsed.residual_cov.by_var.is_some() {
            return Err(rc_err(
                198,
                "weights on intermediate levels require nested models with independent homogeneous residuals",
            ));
        }
        if parsed.pwscale.is_some() {
            return Err(rc_err(
                198,
                "pwscale() not supported with weights on three or more levels",
            ));
        }
    }
    let mut sg_weights: Vec<HashMap<usize, f64>> = vec![HashMap::new(); ivars.len()];
    if has_deeper_weights {
        for (li, eq_opt) in lvl_w_eq.iter().enumerate() {
            if let Some(ei) = *eq_opt {
                if let Some(ref ws) = re_weights_by_eq[ei] {
                    for (i, &r) in sample_rows.iter().enumerate() {
                        let gid = row_group_ids[li][i];
                        let wv = ws.get(r).and_then(|v| *v).unwrap_or(1.0).max(1e-12);
                        sg_weights[li].entry(gid).or_insert(wv);
                    }
                }
            }
        }
    }
    let re_w2_opt = top_re_w_eq.and_then(|ei| re_weights_by_eq[ei].as_deref());
    let has_w1 = fe_weights_opt.is_some();
    let has_w2 = re_w2_opt.is_some();
    let is_pweight = is_svy
        || matches!(wtype.as_deref(), Some("pweight"))
        || parsed.re_levels.iter().any(|sp| sp.pweight.is_some());
    let has_weights = has_w1 || has_w2 || has_deeper_weights;
    let res_lvl_idx_opt = ivars.iter().rposition(|v| v != "_all");

    let mut higher_weights: Vec<(String, String)> = Vec::new();
    for sp in &parsed.re_levels {
        if let Some(ref w) = sp.pweight {
            higher_weights.push(("pweight".to_string(), w.clone()));
        } else if let Some(ref w) = sp.fweight {
            higher_weights.push(("fweight".to_string(), w.clone()));
        } else if let Some(ref w) = sp.iweight {
            higher_weights.push(("iweight".to_string(), w.clone()));
        }
    }

    let mut clusters: Vec<ClusterData> = Vec::with_capacity(cluster_map.len());
    let mut all_pairwise_dists: Vec<f64> = Vec::new();
    let mut n_obs_eff = 0.0;
    let mut w1_sum = 0.0;
    let mut eq_r_key_counts: Vec<usize> = vec![0; parsed.re_levels.len()];

    for (cl_key, loc_indices) in cluster_map {
        let n = loc_indices.len();
        let rows: Vec<usize> = loc_indices.iter().map(|&li| sample_rows[li]).collect();
        let id_label = if let Some(tc) = top_var_col {
            cell_key(&dataset.rows[rows[0]][tc])
        } else {
            "_all".to_string()
        };
        let id_num = top_var_col.and_then(|tc| dataset.rows[rows[0]][tc].as_number());
        let y: Vec<f64> = rows
            .iter()
            .map(|&r| dataset.rows[r][depvar_col].as_number().unwrap())
            .collect();
        let x: Vec<Vec<f64>> = loc_indices
            .iter()
            .map(|&li| non_omitted_fe_idx.iter().map(|&j| x_raw[li][j]).collect())
            .collect();

        let raw_w1: Vec<f64> = if has_w1 {
            rows.iter()
                .map(|&r| {
                    fe_weights_opt
                        .and_then(|ws| ws.get(r).and_then(|v| *v))
                        .unwrap_or(1.0)
                        .max(1e-12)
                })
                .collect()
        } else {
            vec![1.0; n]
        };
        let raw_w2 = if let Some(ws) = re_w2_opt {
            ws.get(rows[0]).and_then(|v| *v).unwrap_or(1.0).max(1e-12)
        } else {
            1.0
        };
        // Apply `pwscale(size|effective|gk)` only when explicitly specified on 2-level pweights
        let (w1, w2) = if let Some(pws) = parsed.pwscale {
            if is_crossed || ivars.len() != 1 || !is_pweight || !has_w1 || !has_w2 {
                return Err(rc_err(
                    198,
                    "pwscale() is only allowed for two-level models with pweights",
                ));
            }
            match pws {
                PwScale::Size => {
                    let s: f64 = raw_w1.iter().sum();
                    let scale = n as f64 / s.max(1e-15);
                    (raw_w1.iter().map(|v| v * scale).collect(), raw_w2)
                }
                PwScale::Effective => {
                    let s: f64 = raw_w1.iter().sum();
                    let s2: f64 = raw_w1.iter().map(|v| v * v).sum();
                    let scale = s / s2.max(1e-15);
                    (raw_w1.iter().map(|v| v * scale).collect(), raw_w2)
                }
                PwScale::Gk => {
                    let s: f64 = raw_w1.iter().sum();
                    let mean_wij = (s / n as f64) * raw_w2;
                    (vec![1.0; n], mean_wij)
                }
            }
        } else if has_w1 {
            (raw_w1, raw_w2)
        } else {
            (vec![1.0; n], raw_w2)
        };
        let sw1: f64 = w1.iter().sum();
        if !has_deeper_weights {
            w1_sum += w2 * sw1;
            n_obs_eff += if has_weights { w2 * sw1 } else { n as f64 };
        }

        let t_vals = t_col.map(|tc| {
            rows.iter()
                .map(|&r| dataset.rows[r][tc].as_number().unwrap_or(0.0))
                .collect::<Vec<_>>()
        });
        let t_idx = t_vals.as_ref().map(|tv| {
            tv.iter()
                .map(|v| {
                    t_map
                        .get(&v.to_bits())
                        .copied()
                        .unwrap_or_else(|| {
                            t_levels
                                .iter()
                                .position(|&x| (x - v).abs() < 1e-12)
                                .unwrap_or(0)
                        })
                })
                .collect::<Vec<_>>()
        });
        let by_ids = by_col.map(|bc| {
            rows.iter()
                .map(|&r| {
                    let v = dataset.rows[r][bc].as_number().unwrap_or(0.0);
                    by_val_to_id.get(&format!("{:.12}", v)).copied().unwrap_or(0)
                })
                .collect::<Vec<_>>()
        });

        let dist_mat = if !coord_cols.is_empty() {
            let coords: Vec<Vec<f64>> = rows
                .iter()
                .map(|&r| {
                    coord_cols
                        .iter()
                        .map(|&cc| dataset.rows[r][cc].as_number().unwrap_or(0.0))
                        .collect()
                })
                .collect();
            let mut dm = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in (i + 1)..n {
                    let d = spatial_distance(&coords[i], &coords[j], &parsed.residual_cov.metric);
                    dm[i][j] = d;
                    dm[j][i] = d;
                    if d > 0.0 {
                        all_pairwise_dists.push(d);
                    }
                }
            }
            Some(dm)
        } else {
            None
        };

        // Build RE blocks inside this cluster
        let mut re_blocks = Vec::with_capacity(parsed.re_levels.len());
        for (eq_idx, sp) in parsed.re_levels.iter().enumerate() {
            let lvl_idx = ivars
                .iter()
                .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
                .unwrap();
            if let Some(ref rvar) = sp.r_var {
                let rv_col = dataset.column_index(rvar)?;
                let mut local_by_r: BTreeMap<String, Vec<usize>> = BTreeMap::new();
                for (a, &r) in rows.iter().enumerate() {
                    let rk = cell_key(&dataset.rows[r][rv_col]);
                    local_by_r.entry(rk).or_default().push(a);
                }
                let q = local_by_r.len().max(1);
                if q > eq_r_key_counts[eq_idx] {
                    eq_r_key_counts[eq_idx] = q;
                }
                if sp.cov_type == ReCovType::Exchangeable && q > 1 {
                    // Single subgroup with q indicator columns sharing exchangeable covariance
                    let mut z_mat = vec![vec![0.0; q]; n];
                    for (col_j, (_, idxs)) in local_by_r.iter().enumerate() {
                        for &a in idxs {
                            z_mat[a][col_j] = 1.0;
                        }
                    }
                    re_blocks.push(ClusterReBlock {
                        eq_idx,
                        q,
                        sub_groups: vec![SubGroupRef {
                            local_rows: (0..n).collect(),
                            z: z_mat,
                            r_keys: (0..q).collect(),
                            key: cl_key.clone(),
                            r_key_strings: local_by_r.keys().cloned().collect(),
                        }],
                    });
                } else {
                    // Identity / independent scalar random effect per R.var category
                    let mut sgs = Vec::new();
                    for (rk, idxs) in local_by_r {
                        let m = idxs.len();
                        sgs.push(SubGroupRef {
                            local_rows: idxs,
                            z: vec![vec![1.0]; m],
                            r_keys: vec![0],
                            key: format!("{cl_key}\x1f{rk}"),
                            r_key_strings: Vec::new(),
                        });
                    }
                    re_blocks.push(ClusterReBlock {
                        eq_idx,
                        q: 1,
                        sub_groups: sgs,
                    });
                }
            } else {
                let q = re_term_names[eq_idx].len();
                let add_cons = !sp.noconstant && !re_drop_implicit_cons[eq_idx];
                let mut by_sg: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
                for (a, &li) in loc_indices.iter().enumerate() {
                    let gid = row_group_ids[lvl_idx][li];
                    by_sg.entry(gid).or_default().push(a);
                }
                let mut sgs = Vec::new();
                for (gid, idxs) in by_sg {
                    let mut z_mat = Vec::with_capacity(idxs.len());
                    for &a in &idxs {
                        let row = &dataset.rows[rows[a]];
                        let mut zr = Vec::with_capacity(q);
                        for t in &re_terms[eq_idx] {
                            zr.push(t.eval(row).unwrap_or(0.0));
                        }
                        if add_cons {
                            zr.push(1.0);
                        }
                        z_mat.push(zr);
                    }
                    sgs.push(SubGroupRef {
                        local_rows: idxs,
                        z: z_mat,
                        r_keys: Vec::new(),
                        key: group_keys[lvl_idx][gid].clone(),
                        r_key_strings: Vec::new(),
                    });
                }
                re_blocks.push(ClusterReBlock {
                    eq_idx,
                    q,
                    sub_groups: sgs,
                });
            }
        }

        let res_panel_ids = if ivars.len() > 1 {
            res_lvl_idx_opt.and_then(|rli| {
                row_group_ids
                    .get(rli)
                    .map(|lvl_ids| loc_indices.iter().map(|&li| lvl_ids[li]).collect())
            })
        } else {
            None
        };

        let weight_tree = if has_deeper_weights && !ivars.is_empty() {
            let n_lvls = ivars.len();
            let mut lvl_eq_idxs: Vec<Vec<usize>> = vec![Vec::new(); n_lvls];
            let mut lvl_q: Vec<usize> = vec![0; n_lvls];
            for (eq_idx, sp) in parsed.re_levels.iter().enumerate() {
                let li = ivars
                    .iter()
                    .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
                    .unwrap_or(0);
                lvl_eq_idxs[li].push(eq_idx);
                lvl_q[li] += re_term_names[eq_idx].len();
            }
            let mut obs_z_by_lvl: Vec<Vec<Vec<f64>>> = (0..n)
                .map(|_| (0..n_lvls).map(|l| vec![0.0; lvl_q[l]]).collect())
                .collect();
            let mut eq_off = vec![0usize; parsed.re_levels.len()];
            for l in 0..n_lvls {
                let mut off = 0usize;
                for &ei in &lvl_eq_idxs[l] {
                    eq_off[ei] = off;
                    off += re_term_names[ei].len();
                }
            }
            for blk in &re_blocks {
                let sp = &parsed.re_levels[blk.eq_idx];
                let li = ivars
                    .iter()
                    .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
                    .unwrap_or(0);
                let off = eq_off[blk.eq_idx];
                for sg in &blk.sub_groups {
                    for (r_loc, &obs_a) in sg.local_rows.iter().enumerate() {
                        for j in 0..blk.q {
                            obs_z_by_lvl[obs_a][li][off + j] += sg.z[r_loc][j];
                        }
                    }
                }
            }
            let all_local: Vec<usize> = (0..n).collect();
            let roots = build_weight_subtree(
                0,
                &all_local,
                &loc_indices,
                &row_group_ids,
                &sg_weights,
                n_lvls,
            );
            let root = roots.into_iter().next().unwrap();
            let mut obs_eff_w = vec![0.0; n];
            fill_obs_eff_w(&root, 1.0, &w1, &mut obs_eff_w);
            let eff_sum: f64 = obs_eff_w.iter().sum();
            w1_sum += eff_sum;
            n_obs_eff += eff_sum;
            Some(MixedWeightTree {
                root,
                obs_z_by_lvl,
                obs_eff_w,
                lvl_eq_idxs,
                lvl_q,
            })
        } else {
            None
        };

        clusters.push(ClusterData {
            id_label,
            id_num,
            rows,
            local_idx: loc_indices,
            y,
            x,
            w1,
            w2,
            t_vals,
            t_idx,
            by_ids,
            dist_mat,
            res_panel_ids,
            re_blocks,
            weight_tree,
        });
    }

    // 6. Build parameter layouts & sensible initial values
    let mut re_layouts = Vec::new();
    let mut theta_init = Vec::new();
    let mut offset = 0usize;
    for (eq_idx, sp) in parsed.re_levels.iter().enumerate() {
        let is_r_exch = sp.r_var.is_some() && sp.cov_type == ReCovType::Exchangeable;
        let q = if is_r_exch {
            eq_r_key_counts[eq_idx].max(1)
        } else if sp.r_var.is_some() {
            1
        } else {
            re_term_names[eq_idx].len()
        };
        let is_r_factor = sp.r_var.is_some();
        let eff_cov = if sp.cov_type == ReCovType::Exchangeable && q <= 1 {
            ReCovType::Independent
        } else {
            sp.cov_type.clone()
        };
        let (n_params, fixed_mat, pattern_mat, pattern_map) = match &eff_cov {
            ReCovType::Identity => (1, None, None, Vec::new()),
            ReCovType::Independent => (if is_r_factor { 1 } else { q }, None, None, Vec::new()),
            ReCovType::Exchangeable => (2, None, None, Vec::new()),
            ReCovType::Unstructured => (q * (q + 1) / 2, None, None, Vec::new()),
            ReCovType::Fixed(mname) => {
                let mat = named_matrices
                    .get(mname)
                    .or_else(|| named_matrices.get(&mname.to_ascii_lowercase()))
                    .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
                if mat.rows != q || mat.cols != q {
                    return Err(rc_err(
                        503,
                        format!("conformability error: matrix {mname} must be {q}x{q}, got {}x{}", mat.rows, mat.cols),
                    ));
                }
                let mut gm = vec![vec![0.0; q]; q];
                let mut pm = vec![vec![0i32; q]; q];
                let mut codes = Vec::new();
                let mut next_free = -1i32;
                for i in 0..q {
                    for j in i..q {
                        let vij = mat.data[i * mat.cols + j];
                        let vji = mat.data[j * mat.cols + i];
                        let val = if i == j {
                            vij
                        } else if !vij.is_finite() || !vji.is_finite() {
                            if vij.is_finite() && vij != 0.0 {
                                vij
                            } else if vji.is_finite() && vji != 0.0 {
                                vji
                            } else {
                                f64::NAN
                            }
                        } else if vji != 0.0 {
                            vji
                        } else {
                            vij
                        };
                        if val.is_finite() {
                            gm[i][j] = val;
                            gm[j][i] = val;
                        } else {
                            let code = next_free;
                            next_free -= 1;
                            pm[i][j] = code;
                            pm[j][i] = code;
                            codes.push(code);
                        }
                    }
                }
                if codes.is_empty() {
                    (0, Some(gm), None, Vec::new())
                } else {
                    (codes.len(), Some(gm), Some(pm), codes)
                }
            }
            ReCovType::Pattern(mname) => {
                let mat = named_matrices
                    .get(mname)
                    .or_else(|| named_matrices.get(&mname.to_ascii_lowercase()))
                    .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
                if mat.rows != q || mat.cols != q {
                    return Err(rc_err(
                        503,
                        format!("conformability error: matrix {mname} must be {q}x{q}, got {}x{}", mat.rows, mat.cols),
                    ));
                }
                let mut pm = vec![vec![0i32; q]; q];
                let mut codes = Vec::new();
                let mut next_free = -1i32;
                for i in 0..q {
                    for j in i..q {
                        let vij = mat.data[i * mat.cols + j];
                        let vji = mat.data[j * mat.cols + i];
                        let code = if i == j {
                            if vij.is_finite() {
                                vij.round() as i32
                            } else {
                                let c = next_free;
                                next_free -= 1;
                                c
                            }
                        } else if !vij.is_finite() || !vji.is_finite() {
                            if vij.is_finite() && vij.round() as i32 != 0 {
                                vij.round() as i32
                            } else if vji.is_finite() && vji.round() as i32 != 0 {
                                vji.round() as i32
                            } else {
                                let c = next_free;
                                next_free -= 1;
                                c
                            }
                        } else {
                            let cji = vji.round() as i32;
                            let cij = vij.round() as i32;
                            if cji != 0 { cji } else { cij }
                        };
                        pm[i][j] = code;
                        pm[j][i] = code;
                        if code != 0 && !codes.contains(&code) {
                            codes.push(code);
                        }
                    }
                }
                codes.sort();
                (codes.len(), None, Some(pm), codes)
            }
        };
        // Initial values: moderate positive variance ratio (0.3 * sigma_e^2)
        match &eff_cov {
            ReCovType::Identity | ReCovType::Independent => {
                for _ in 0..n_params {
                    theta_init.push(-0.6);
                }
            }
            ReCovType::Exchangeable => {
                theta_init.push(-0.6);
                theta_init.push(0.0);
            }
            ReCovType::Unstructured => {
                for _ in 0..q {
                    theta_init.push(-0.6);
                }
                theta_init.extend(std::iter::repeat_n(0.0, q * (q - 1) / 2));
            }
            ReCovType::Fixed(_) | ReCovType::Pattern(_) => {
                if let Some(ref pat) = pattern_mat {
                    for &code in &pattern_map {
                        let is_diag = (0..q).any(|d| pat[d][d] == code);
                        theta_init.push(if is_diag { -0.3 } else { 0.0 });
                    }
                } else {
                    for _ in 0..n_params {
                        theta_init.push(-0.3);
                    }
                }
            }
        }
        re_layouts.push(ReParamLayout {
            eq_idx,
            q,
            cov_type: eff_cov,
            is_r_factor,
            offset,
            n_params,
            fixed_mat,
            pattern_mat,
            pattern_map,
        });
        offset += n_params;
    }

    let n_by = by_labels.len().max(1);
    let n_t = t_levels.len().max(1);
    let rcov_raw = &parsed.residual_cov;
    // Validate integer t() for ar/ma/toeplitz
    if matches!(
        rcov_raw.cov_type,
        ResidualCovType::Ar(_) | ResidualCovType::Ma(_) | ResidualCovType::Toeplitz(_)
    ) {
        if let Some(tc) = t_col {
            for &r in &sample_rows {
                if let Some(tv) = dataset.rows[r][tc].as_number() {
                    if (tv - tv.round()).abs() > 1e-9 {
                        return Err(rc_err(
                            459,
                            "time variable must take integer values for ar/ma/toeplitz residuals",
                        ));
                    }
                }
            }
        }
    }
    // Resolve default orders for banded and toeplitz
    let resolved_res_cov = match rcov_raw.cov_type {
        ResidualCovType::Banded(None) => ResidualCovType::Banded(Some(n_t.saturating_sub(1))),
        ResidualCovType::Toeplitz(None) => {
            let mut max_lag = 1usize;
            for cl in &clusters {
                if let Some(ref tv) = cl.t_vals {
                    for i in 0..tv.len() {
                        for j in (i + 1)..tv.len() {
                            if let Some(ref pids) = cl.res_panel_ids {
                                if pids[i] != pids[j] { continue; }
                            }
                            let d = (tv[i] - tv[j]).abs().round() as usize;
                            if d > max_lag { max_lag = d; }
                        }
                    }
                }
            }
            ResidualCovType::Toeplitz(Some(max_lag))
        }
        ref other => other.clone(),
    };
    let mut rcov_owned = rcov_raw.clone();
    rcov_owned.cov_type = resolved_res_cov;
    let rcov = &rcov_owned;
    let has_fixed_re = re_layouts
        .iter()
        .any(|l| matches!(l.cov_type, ReCovType::Fixed(_)));
    let base_has_common_scale = !matches!(
        rcov.cov_type,
        ResidualCovType::Unstructured | ResidualCovType::Banded(_)
    ) && !(matches!(rcov.cov_type, ResidualCovType::Independent) && n_by > 1);
    let explicit_scale_param = has_fixed_re && base_has_common_scale;
    let has_common_scale = base_has_common_scale && !has_fixed_re;

    let mut res_n_params = match &rcov.cov_type {
        ResidualCovType::Independent => if n_by > 1 { n_by } else { 0 },
        ResidualCovType::Exchangeable | ResidualCovType::Exponential => 1,
        ResidualCovType::Ar(p) => *p,
        ResidualCovType::Ma(q) => *q,
        ResidualCovType::Unstructured => n_t * (n_t + 1) / 2,
        ResidualCovType::Banded(k_opt) => {
            let k = k_opt.unwrap_or(n_t.saturating_sub(1));
            let mut cnt = n_t;
            for d in 1..=k.min(n_t.saturating_sub(1)) {
                cnt += n_t - d;
            }
            cnt
        }
        ResidualCovType::Toeplitz(k_opt) => k_opt.unwrap_or(1),
        ResidualCovType::SpExponential
        | ResidualCovType::SpGaussian
        | ResidualCovType::SpSpherical
        | ResidualCovType::SpPower => 1 + if rcov.nugget { 1 } else { 0 },
    };
    if explicit_scale_param {
        res_n_params += 1;
    }

    all_pairwise_dists.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    // Rough residual SD from OLS for unprofiled init
    let y_mean: f64 = clusters.iter().flat_map(|c| c.y.iter()).sum::<f64>() / n_obs.max(1) as f64;
    let y_var: f64 = clusters
        .iter()
        .flat_map(|c| c.y.iter())
        .map(|y| (y - y_mean).powi(2))
        .sum::<f64>()
        / n_obs.max(1) as f64;
    let init_lns = (y_var.max(1e-6).sqrt()).ln();

    match &rcov.cov_type {
        ResidualCovType::Independent => {
            for _ in 0..res_n_params {
                theta_init.push(init_lns);
            }
        }
        ResidualCovType::Exchangeable => theta_init.push(0.0),
        ResidualCovType::Ar(p) => {
            for k in 0..*p {
                theta_init.push(if k == 0 { 0.3 } else { 0.0 });
            }
        }
        ResidualCovType::Ma(q) => {
            theta_init.extend(std::iter::repeat_n(0.1, *q));
        }
        ResidualCovType::Unstructured => {
            theta_init.extend(std::iter::repeat_n(init_lns, n_t));
            theta_init.extend(std::iter::repeat_n(0.0, n_t * (n_t - 1) / 2));
        }
        ResidualCovType::Banded(_) => {
            theta_init.extend(std::iter::repeat_n(init_lns, n_t));
            theta_init.extend(std::iter::repeat_n(0.0, res_n_params.saturating_sub(n_t)));
        }
        ResidualCovType::Toeplitz(k_opt) => {
            theta_init.extend(std::iter::repeat_n(0.0, k_opt.unwrap_or(1)));
        }
        ResidualCovType::Exponential => theta_init.push(logit_clamped(0.5)),
        ResidualCovType::SpExponential
        | ResidualCovType::SpGaussian
        | ResidualCovType::SpSpherical => {
            let d_star = if let Some(pt) = rcov.distptile0 {
                percentile_sorted(&all_pairwise_dists, pt)
            } else {
                percentile_sorted(&all_pairwise_dists, 25.0)
            };
            let init_scale = rcov
                .phi0
                .or(rcov.init_range)
                .unwrap_or(match rcov.cov_type {
                    ResidualCovType::SpGaussian => (d_star / 3.0).max(1e-3),
                    ResidualCovType::SpSpherical => d_star.max(1e-3),
                    _ => d_star.max(1e-3),
                });
            theta_init.push(init_scale.ln());
            if rcov.nugget {
                let n0 = rcov.nugget0.or(rcov.init_nugget).unwrap_or(0.2);
                theta_init.push(logit_clamped(n0));
            }
        }
        ResidualCovType::SpPower => {
            theta_init.push(logit_clamped(0.5));
            if rcov.nugget {
                let n0 = rcov.nugget0.or(rcov.init_nugget).unwrap_or(0.2);
                theta_init.push(logit_clamped(n0));
            }
        }
    }

    let max_cluster_n = clusters
        .iter()
        .map(|c| {
            if let Some(ref pids) = c.res_panel_ids {
                let mut cnts: HashMap<usize, usize> = HashMap::new();
                for &pid in pids {
                    *cnts.entry(pid).or_insert(0) += 1;
                }
                cnts.into_values().max().unwrap_or(1)
            } else {
                c.y.len()
            }
        })
        .max()
        .unwrap_or(2)
        .max(2);
    if explicit_scale_param && !matches!(rcov.cov_type, ResidualCovType::Independent) {
        theta_init.push(init_lns);
    }
    let res_layout = ResParamLayout {
        cov_type: rcov.cov_type.clone(),
        n_by,
        n_t,
        nugget: rcov.nugget,
        offset,
        n_params: res_n_params,
        has_common_scale,
        max_cluster_n,
        explicit_scale_param,
    };

    let has_random_structure = !re_layouts.is_empty()
        || !matches!(rcov.cov_type, ResidualCovType::Independent)
        || n_by > 1;

    let mut cache = MixedCache {
        clusters,
        re_layouts,
        res_layout,
        t_levels,
        by_labels,
        theta_opt: theta_init.clone(),
        n_obs_eff,
        p_fe,
        reml: parsed.reml,
        has_weights,
        is_pweight,
        non_omitted_fe_idx: non_omitted_fe_idx.clone(),
        top_level_var,
        by_col,
        t_col,
        coord_cols,
        spatial_metric: rcov.metric.clone(),
        y_col: depvar_col,
        re_eq_is_all,
        has_random_structure,
        top_var_col,
        w1_sum,
        sigma_e: 1.0,
        phi_fe: vec![vec![0.0; p_fe]; p_fe],
        nat_dim: 0,
    };

    // 7. Optimize ML / REML (multi-start for spatial structures)
    let opt_tol = parsed
        .nrtolerance
        .or(parsed.tolerance)
        .or(parsed.ltolerance)
        .unwrap_or(1e-6);
    let obj = |th: &[f64]| -> Option<f64> { eval_mixed_ll(&cache, th, None, None).map(|e| e.ll) };
    let max_iter = parsed.iterate.unwrap_or(200);
    let (mut best_theta, mut best_ll, mut iters) = bfgs_maximize(&theta_init, max_iter, opt_tol, &obj);

    if cache.res_layout.cov_type.is_spatial() && !all_pairwise_dists.is_empty() {
        let off = cache.res_layout.offset;
        for &pct in &[10.0, 25.0, 50.0, 75.0] {
            let mut start = best_theta.clone();
            let d_s = percentile_sorted(&all_pairwise_dists, pct).max(1e-3);
            start[off] = d_s.ln();
            let (cand_t, cand_ll, ci) = bfgs_maximize(&start, max_iter, 1e-6, &obj);
            iters += ci;
            if cand_ll > best_ll {
                best_theta = cand_t;
                best_ll = cand_ll;
            }
        }
    }
    if best_theta.len() <= 8 {
        let (nm_t, nm_ll) = nelder_mead_maximize(&best_theta, 600, &obj);
        if nm_ll > best_ll {
            best_theta = nm_t;
            best_ll = nm_ll;
        }
        // Final BFGS polish
        let (p_t, p_ll, pi) = bfgs_maximize(&best_theta, 120, 1e-7, &obj);
        iters += pi;
        if p_ll >= best_ll {
            best_theta = p_t;
        }
    }

    cache.theta_opt = best_theta.clone();
    let final_ev = eval_mixed_ll(&cache, &best_theta, None, None)
        .ok_or_else(|| rc_err(430, "convergence not achieved"))?;
    cache.sigma_e = final_ev.sigma2.max(1e-18).sqrt();
    cache.phi_fe = final_ev.phi.clone();
    let ll = final_ev.ll;

    // 8. Expand FE beta back to `p_raw` (with 0 for omitted columns)
    let mut beta_full = vec![0.0; p_raw];
    for (k, &j) in non_omitted_fe_idx.iter().enumerate() {
        beta_full[j] = final_ev.beta[k];
    }

    // 9. Compute estimation-metric params and OIM VCE
    let (psi_est, psi_eqs, psi_names, re_b_idxs_rel, res_b_idxs_rel) =
        build_est_metric_params(&cache, &best_theta, cache.sigma_e);
    let mut b_full = final_ev.beta.clone();
    let mut b_eqs: Vec<String> = vec![depvar_name.clone(); p_fe];
    let mut b_names: Vec<String> = non_omitted_fe_idx
        .iter()
        .map(|&j| fe_names[j].clone())
        .collect();
    b_full.extend(psi_est.iter().copied());
    b_eqs.extend(psi_eqs);
    b_names.extend(psi_names);

    let vcov_oim = compute_oim_vcov(&cache, &final_ev.beta, &psi_est, &re_b_idxs_rel, &res_b_idxs_rel);
    let (vcov, vce_eff, clustvar_eff, n_clust) = if is_svy {
        let svy = svy_info.unwrap();
        let k_tot = final_ev.beta.len() + psi_est.len();
        let kf = final_ev.beta.len();
        let kr = psi_est.len();
        let h_vec: Vec<f64> = psi_est.iter().map(|&v| 1e-5 * (1.0 + v.abs())).collect();
        let th_p: Vec<_> = (0..kr)
            .map(|r| {
                let mut pp = psi_est.to_vec();
                pp[r] += h_vec[r];
                est_metric_to_theta(&cache, &pp, &re_b_idxs_rel, &res_b_idxs_rel)
            })
            .collect();
        let th_m: Vec<_> = (0..kr)
            .map(|r| {
                let mut pm = psi_est.to_vec();
                pm[r] -= h_vec[r];
                est_metric_to_theta(&cache, &pm, &re_b_idxs_rel, &res_b_idxs_rel)
            })
            .collect();
        let (th0, s20) = est_metric_to_theta(&cache, &psi_est, &re_b_idxs_rel, &res_b_idxs_rel)
            .unwrap_or_else(|| (cache.theta_opt.clone(), cache.sigma_e * cache.sigma_e));
        let g_mats: Vec<Vec<Vec<f64>>> = cache
            .re_layouts
            .iter()
            .map(|lay| unpack_re_cov(lay, &th0))
            .collect();
        let is_diag_r = matches!(cache.res_layout.cov_type, ResidualCovType::Independent);
        if top_var_col.is_some() {
            for cl in &cache.clusters {
                if let Some(&r0) = cl.rows.first() {
                    let sk0 = svy.strata_keys.get(r0).map(|s| s.as_str()).unwrap_or("");
                    let pk0 = svy.psu_keys.get(r0).map(|s| s.as_str()).unwrap_or("");
                    for &rr in &cl.rows[1..] {
                        let skr = svy.strata_keys.get(rr).map(|s| s.as_str()).unwrap_or("");
                        let pkr = svy.psu_keys.get(rr).map(|s| s.as_str()).unwrap_or("");
                        if skr != sk0 || pkr != pk0 {
                            return Err(rc_err(459, "RE groups are not nested within PSUs"));
                        }
                    }
                }
            }
        }
        let mut by_stratum: BTreeMap<String, BTreeMap<String, Vec<f64>>> = BTreeMap::new();
        for &r in &full_svy_rows {
            let sk = svy.strata_keys.get(r).cloned().unwrap_or_default();
            let pk = svy.psu_keys.get(r).cloned().unwrap_or_else(|| r.to_string());
            by_stratum.entry(sk).or_default().entry(pk).or_insert_with(|| vec![0.0; k_tot]);
        }
        for cl in &cache.clusters {
            let r0 = cl.rows[0];
            let sk = svy.strata_keys.get(r0).cloned().unwrap_or_default();
            let pk = svy.psu_keys.get(r0).cloned().unwrap_or_else(|| r0.to_string());
            let entry = by_stratum.entry(sk).or_default().entry(pk).or_insert_with(|| vec![0.0; k_tot]);
            if let Some(ref tree) = cl.weight_tree {
                let lg_lvl_mats = build_lvl_lg_mats(tree, &g_mats);
                let s2_safe = s20.max(1e-18);
                if let Some((_, q_root)) =
                    eval_weight_node(&tree.root, tree, cl, &lg_lvl_mats, 1.0 / s2_safe, s2_safe.ln())
                {
                    let mut v = Vec::with_capacity(kf + 1);
                    v.extend_from_slice(&final_ev.beta);
                    v.push(1.0);
                    for j in 0..kf {
                        let mut g = 0.0;
                        for k in 0..=kf {
                            g -= q_root[j][k] * v[k];
                        }
                        entry[j] += g;
                    }
                }
            } else {
            let n = cl.y.len();
            let mut r_mat = build_cluster_r(cl, &cache.res_layout, &th0, &cache.spatial_metric);
            if cache.res_layout.has_common_scale {
                for row in &mut r_mat {
                    for v in row.iter_mut() {
                        *v *= s20;
                    }
                }
            }
            if let Some(rfac) = ClusterRFactor::from_r(&r_mat, &cl.w1, is_diag_r) {
                let mut res = vec![0.0; n];
                for i in 0..n {
                    let mut xb = 0.0;
                    for j in 0..kf {
                        xb += cl.x[i][j] * final_ev.beta[j];
                    }
                    res[i] = cl.y[i] - xb;
                }
                let (z, lg, _) = build_cluster_z_g(cl, &g_mats);
                let q = lg.len();
                let vinv_r = if q == 0 {
                    rfac.solve_vec(&res)
                } else {
                    let rinv_z = rfac.solve_mat(&z);
                    let rinv_r = rfac.solve_vec(&res);
                    let zlg = mat_mul(&z, &lg);
                    let rinv_zlg = mat_mul(&rinv_z, &lg);
                    let mut h = mat_mul_t_left(&zlg, &rinv_zlg);
                    for i in 0..q {
                        h[i][i] += 1.0;
                    }
                    symmetrize(&mut h);
                    if let Some((lh, _)) = chol_logdet(&h) {
                        let rhs = mat_t_vec(&zlg, &rinv_r);
                        let y_h = solve_lower(&lh, &rhs);
                        let sol = solve_upper_from_lower(&lh, &y_h);
                        let corr = mat_vec(&rinv_zlg, &sol);
                        rinv_r.iter().zip(corr.iter()).map(|(a, b)| a - b).collect()
                    } else {
                        rinv_r
                    }
                };
                let sc_fe = mat_t_vec(&cl.x, &vinv_r);
                for j in 0..kf {
                    entry[j] += cl.w2 * sc_fe[j];
                }
            }
            }
            for r in 0..kr {
                if let (Some((ref tp, sp)), Some((ref tm, sm))) = (&th_p[r], &th_m[r]) {
                    if let (Some(fp), Some(fm)) = (
                        eval_single_cluster_ll(cl, &cache, tp, *sp, &final_ev.beta),
                        eval_single_cluster_ll(cl, &cache, tm, *sm, &final_ev.beta),
                    ) {
                        entry[kf + r] += (fp - fm) / (2.0 * h_vec[r]);
                    }
                }
            }
        }
        let mut meat = vec![vec![0.0; k_tot]; k_tot];
        let mut total_psu = 0usize;
        for psu_map in by_stratum.values() {
            let m_h = psu_map.len();
            total_psu += m_h;
            if m_h < 2 {
                continue;
            }
            let mut mean_h = vec![0.0; k_tot];
            for s in psu_map.values() {
                for j in 0..k_tot {
                    mean_h[j] += s[j];
                }
            }
            for j in 0..k_tot {
                mean_h[j] /= m_h as f64;
            }
            let adj = m_h as f64 / (m_h - 1) as f64;
            for s in psu_map.values() {
                for a in 0..k_tot {
                    let da = s[a] - mean_h[a];
                    for b in 0..k_tot {
                        meat[a][b] += adj * da * (s[b] - mean_h[b]);
                    }
                }
            }
        }
        let tmp = mat_mul(&vcov_oim, &meat);
        let mut sand = mat_mul(&tmp, &vcov_oim);
        symmetrize(&mut sand);
        (sand, MeVce::Robust, None, Some(total_psu))
    } else if parsed.vce == MeVce::Robust
        || parsed.vce == MeVce::Cluster
        || is_pweight
    {
        let clust_ids = if let Some(ref cv) = parsed.clustvar {
            if is_crossed {
                return Err(rc_err(
                    498,
                    "vce(cluster) not supported for crossed-effects models",
                ));
            }
            let cc = dataset.column_index(cv)?;
            let mut m: HashMap<String, usize> = HashMap::new();
            let ids: Vec<usize> = sample_rows
                .iter()
                .map(|&r| {
                    let k = cell_key(&dataset.rows[r][cc]);
                    let next = m.len();
                    *m.entry(k).or_insert(next)
                })
                .collect();
            if top_var_col.is_some() {
                for cl in &cache.clusters {
                    if let Some(&first_li) = cl.local_idx.first() {
                        let first_cid = ids[first_li];
                        if cl.local_idx[1..].iter().any(|&li| ids[li] != first_cid) {
                            return Err(rc_err(459, "panels are not nested within clusters"));
                        }
                    }
                }
            }
            Some(ids)
        } else {
            None
        };
        let (vc, nc) = compute_robust_full_vcov(
            &cache,
            &vcov_oim,
            &final_ev.beta,
            &psi_est,
            &re_b_idxs_rel,
            &res_b_idxs_rel,
            clust_ids.as_deref(),
        );
        let eff_v = if parsed.vce == MeVce::Cluster {
            MeVce::Cluster
        } else {
            MeVce::Robust
        };
        let cv_name = parsed
            .clustvar
            .clone()
            .or_else(|| if is_pweight { top_level_var_opt(&cache.top_level_var) } else { None });
        (vc, eff_v, cv_name, Some(nc))
    } else {
        (vcov_oim.clone(), MeVce::Oim, None, None)
    };

    // 10. Build ReCovResult & MeResidualResult with delta-method SEs & log/atanh CIs
    let alpha = (100.0 - parsed.level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let s2_scale = if cache.res_layout.has_common_scale {
        cache.sigma_e * cache.sigma_e
    } else {
        1.0
    };

    let mut re_covs = Vec::with_capacity(cache.re_layouts.len());
    for (idx, lay) in cache.re_layouts.iter().enumerate() {
        let sp = &parsed.re_levels[idx];
        let mut g = unpack_re_cov(lay, &best_theta);
        for row in &mut g {
            for v in row.iter_mut() {
                *v *= s2_scale;
            }
        }
        let lvl_idx = ivars
            .iter()
            .position(|nm| nm.eq_ignore_ascii_case(&sp.level_var))
            .unwrap_or(0);
        let label = if sp.is_all {
            if let Some(ref rv) = sp.r_var {
                format!("_all>R.{rv}")
            } else {
                "_all".to_string()
            }
        } else if let Some(ref rv) = sp.r_var {
            format!("{}>R.{rv}", ivars[..=lvl_idx].join(">"))
        } else {
            ivars[..=lvl_idx].join(">")
        };
        let tnames = &re_term_names[idx];
        let b_idxs: Vec<usize> = re_b_idxs_rel[idx].iter().map(|&ri| p_fe + ri).collect();
        let mut p_labels = Vec::new();
        let mut p_ests = Vec::new();
        let mut p_ses = Vec::new();
        let mut p_lo = Vec::new();
        let mut p_hi = Vec::new();

        match &lay.cov_type {
            ReCovType::Identity => {
                let bi = b_idxs[0];
                let lns = b_full[bi];
                let se_lns = vcov[bi][bi].max(0.0).sqrt();
                let var = (2.0 * lns).exp();
                let lbl = if let Some(ref rv) = sp.r_var {
                    format!("var(R.{rv})")
                } else {
                    format!("var({})", tnames.join(" "))
                };
                p_labels.push(lbl);
                p_ests.push(var);
                p_ses.push(2.0 * var * se_lns);
                p_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                p_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
            }
            ReCovType::Independent => {
                if lay.is_r_factor {
                    let bi = b_idxs[0];
                    let lns = b_full[bi];
                    let se_lns = vcov[bi][bi].max(0.0).sqrt();
                    let var = (2.0 * lns).exp();
                    let rv = sp.r_var.as_deref().unwrap_or("");
                    p_labels.push(format!("var(R.{rv})"));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_lns);
                    p_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
                } else {
                    for (j, tn) in tnames.iter().enumerate() {
                        let bi = b_idxs[j];
                        let lns = b_full[bi];
                        let se_lns = vcov[bi][bi].max(0.0).sqrt();
                        let var = (2.0 * lns).exp();
                        p_labels.push(format!("var({tn})"));
                        p_ests.push(var);
                        p_ses.push(2.0 * var * se_lns);
                        p_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                        p_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
                    }
                }
            }
            ReCovType::Exchangeable => {
                let bi_s = b_idxs[0];
                let bi_r = b_idxs[1];
                let lns = b_full[bi_s];
                let atr = b_full[bi_r];
                let se_s = vcov[bi_s][bi_s].max(0.0).sqrt();
                let se_r = vcov[bi_r][bi_r].max(0.0).sqrt();
                let cov_sr = vcov[bi_s][bi_r];
                let var = (2.0 * lns).exp();
                let rho = atr.tanh();
                let cov_val = var * rho;
                let sech2 = 1.0 - rho * rho;
                let dc_ds = 2.0 * var * rho;
                let dc_dr = var * sech2;
                let se_cov = (dc_ds * dc_ds * se_s * se_s
                    + dc_dr * dc_dr * se_r * se_r
                    + 2.0 * dc_ds * dc_dr * cov_sr)
                    .max(0.0)
                    .sqrt();
                let v_lbl = if let Some(ref rv) = sp.r_var {
                    format!("var(R.{rv})")
                } else {
                    format!("var({})", tnames.join(" "))
                };
                let c_lbl = if let Some(ref rv) = sp.r_var {
                    format!("cov(R.{rv})")
                } else {
                    format!("cov({})", tnames.join(","))
                };
                p_labels.push(v_lbl);
                p_ests.push(var);
                p_ses.push(2.0 * var * se_s);
                p_lo.push((2.0 * (lns - z_crit * se_s)).exp());
                p_hi.push((2.0 * (lns + z_crit * se_s)).exp());
                p_labels.push(c_lbl);
                p_ests.push(cov_val);
                p_ses.push(se_cov);
                p_lo.push(cov_val - z_crit * se_cov);
                p_hi.push(cov_val + z_crit * se_cov);
            }
            ReCovType::Unstructured => {
                let q = lay.q;
                for j in 0..q {
                    let bi = b_idxs[j];
                    let lns = b_full[bi];
                    let se_lns = vcov[bi][bi].max(0.0).sqrt();
                    let var = (2.0 * lns).exp();
                    p_labels.push(format!("var({})", tnames[j]));
                    p_ests.push(var);
                    p_ses.push(2.0 * var * se_lns);
                    p_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                    p_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
                }
                let mut k = q;
                for i in 0..q {
                    for j in (i + 1)..q {
                        let bi_i = b_idxs[i];
                        let bi_j = b_idxs[j];
                        let bi_r = b_idxs[k];
                        let si = b_full[bi_i].exp();
                        let sj = b_full[bi_j].exp();
                        let rho = b_full[bi_r].tanh();
                        let cval = si * sj * rho;
                        let grad = [cval, cval, si * sj * (1.0 - rho * rho)];
                        let idxs3 = [bi_i, bi_j, bi_r];
                        let mut v_c = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                v_c += grad[a] * grad[b] * vcov[idxs3[a]][idxs3[b]];
                            }
                        }
                        let se_c = v_c.max(0.0).sqrt();
                        p_labels.push(format!("cov({},{})", tnames[i], tnames[j]));
                        p_ests.push(cval);
                        p_ses.push(se_c);
                        p_lo.push(cval - z_crit * se_c);
                        p_hi.push(cval + z_crit * se_c);
                        k += 1;
                    }
                }
            }
            ReCovType::Fixed(_) => {
                let pat = lay.pattern_mat.as_ref();
                for j in 0..lay.q {
                    let est = g[j][j];
                    let (se, lo, hi) = if let Some(bi) = pat
                        .and_then(|pm| lay.pattern_map.iter().position(|&c| c == pm[j][j]))
                        .and_then(|pi| b_idxs.get(pi).copied())
                    {
                        let lns = b_full[bi];
                        let se_lns = vcov[bi][bi].max(0.0).sqrt();
                        (
                            2.0 * est * se_lns,
                            (2.0 * (lns - z_crit * se_lns)).exp(),
                            (2.0 * (lns + z_crit * se_lns)).exp(),
                        )
                    } else {
                        (0.0, est, est)
                    };
                    p_labels.push(format!("var({})", tnames[j]));
                    p_ests.push(est);
                    p_ses.push(se);
                    p_lo.push(lo);
                    p_hi.push(hi);
                }
                for i in 0..lay.q {
                    for j in (i + 1)..lay.q {
                        let free_code = pat.map(|pm| pm[i][j]).filter(|&c| c != 0);
                        if free_code.is_some() || g[i][j].abs() > 1e-12 {
                            let est = g[i][j];
                            let (se, lo, hi) = if let Some(bi) = free_code
                                .and_then(|code| lay.pattern_map.iter().position(|&c| c == code))
                                .and_then(|pi| b_idxs.get(pi).copied())
                            {
                                let s = vcov[bi][bi].max(0.0).sqrt();
                                (s, est - z_crit * s, est + z_crit * s)
                            } else {
                                (0.0, est, est)
                            };
                            p_labels.push(format!("cov({},{})", tnames[i], tnames[j]));
                            p_ests.push(est);
                            p_ses.push(se);
                            p_lo.push(lo);
                            p_hi.push(hi);
                        }
                    }
                }
            }
            ReCovType::Pattern(_) => {
                let pat = lay.pattern_mat.as_ref();
                for j in 0..lay.q {
                    let est = g[j][j];
                    let (se, lo, hi) = if let Some(bi) = pat
                        .and_then(|pm| lay.pattern_map.iter().position(|&c| c == pm[j][j]))
                        .and_then(|pi| b_idxs.get(pi).copied())
                    {
                        let lns = b_full[bi];
                        let se_lns = vcov[bi][bi].max(0.0).sqrt();
                        (
                            2.0 * est * se_lns,
                            (2.0 * (lns - z_crit * se_lns)).exp(),
                            (2.0 * (lns + z_crit * se_lns)).exp(),
                        )
                    } else {
                        (0.0, est, est)
                    };
                    p_labels.push(format!("var({})", tnames[j]));
                    p_ests.push(est);
                    p_ses.push(se);
                    p_lo.push(lo);
                    p_hi.push(hi);
                }
                for i in 0..lay.q {
                    for j in (i + 1)..lay.q {
                        if let Some(code) = pat.map(|pm| pm[i][j]).filter(|&c| c != 0) {
                            let est = g[i][j];
                            let (se, lo, hi) = if let Some(bi) = lay
                                .pattern_map
                                .iter()
                                .position(|&c| c == code)
                                .and_then(|pi| b_idxs.get(pi).copied())
                            {
                                let is_diag_code = code > 0 && (0..lay.q).any(|d| pat.unwrap()[d][d] == code);
                                let s = if is_diag_code {
                                    2.0 * est * vcov[bi][bi].max(0.0).sqrt()
                                } else {
                                    vcov[bi][bi].max(0.0).sqrt()
                                };
                                (s, est - z_crit * s, est + z_crit * s)
                            } else {
                                (0.0, est, est)
                            };
                            p_labels.push(format!("cov({},{})", tnames[i], tnames[j]));
                            p_ests.push(est);
                            p_ses.push(se);
                            p_lo.push(lo);
                            p_hi.push(hi);
                        }
                    }
                }
            }
        }

        re_covs.push(ReCovResult {
            label,
            level_var: sp.level_var.clone(),
            r_var: sp.r_var.clone(),
            cov_type: lay.cov_type.clone(),
            term_names: tnames.clone(),
            cov_mat: g,
            param_labels: p_labels,
            param_ests: p_ests,
            param_ses: p_ses,
            param_ci_lo: p_lo,
            param_ci_hi: p_hi,
            b_indices: b_idxs,
            is_r_factor: lay.is_r_factor,
            hierarchy_idx: lvl_idx,
            has_intercept: !sp.noconstant && !lay.is_r_factor,
        });
    }

    // Residual display params
    let res_b_idxs: Vec<usize> = res_b_idxs_rel.iter().map(|&ri| p_fe + ri).collect();
    let mut r_labels = Vec::new();
    let mut r_ests = Vec::new();
    let mut r_ses = Vec::new();
    let mut r_lo = Vec::new();
    let mut r_hi = Vec::new();
    let mut sigma2_vec = Vec::new();
    let mut corr_params = Vec::new();
    let mut full_cov = None;

    let rl = &cache.res_layout;
    let rslice = &best_theta[rl.offset..rl.offset + rl.n_params];
    match &rl.cov_type {
        ResidualCovType::Independent => {
            if rl.n_by > 1 {
                for (b, lbl) in cache.by_labels.iter().enumerate() {
                    let bi = res_b_idxs[b];
                    let lns = b_full[bi];
                    let se_lns = vcov[bi][bi].max(0.0).sqrt();
                    let var = (2.0 * lns).exp();
                    sigma2_vec.push(var);
                    r_labels.push(format!("{lbl}: var(e)"));
                    r_ests.push(var);
                    r_ses.push(2.0 * var * se_lns);
                    r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                    r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
                }
            } else {
                let bi = res_b_idxs[0];
                let lns = b_full[bi];
                let se_lns = vcov[bi][bi].max(0.0).sqrt();
                let var = (2.0 * lns).exp();
                sigma2_vec.push(var);
                r_labels.push("var(Residual)".to_string());
                r_ests.push(var);
                r_ses.push(2.0 * var * se_lns);
                r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
            }
        }
        ResidualCovType::Ar(p) => {
            for k in 0..*p {
                let bi = res_b_idxs[k];
                let ph = b_full[bi];
                let se = vcov[bi][bi].max(0.0).sqrt();
                corr_params.push(ph);
                r_labels.push(format!("phi{}", k + 1));
                r_ests.push(ph);
                r_ses.push(se);
                r_lo.push(ph - z_crit * se);
                r_hi.push(ph + z_crit * se);
            }
            let bi = res_b_idxs[*p];
            let lns = b_full[bi];
            let se_lns = vcov[bi][bi].max(0.0).sqrt();
            let var = (2.0 * lns).exp();
            sigma2_vec.push(var);
            r_labels.push("var(e)".to_string());
            r_ests.push(var);
            r_ses.push(2.0 * var * se_lns);
            r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
            r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
        }
        ResidualCovType::Unstructured => {
            let nt = rl.n_t;
            let mut l = vec![vec![0.0; nt]; nt];
            let mut k = 0usize;
            for i in 0..nt {
                l[i][i] = rslice[k].exp();
                k += 1;
            }
            for i in 0..nt {
                for j in 0..i {
                    l[i][j] = rslice[k];
                    k += 1;
                }
            }
            let fc = mat_mul_t_right(&l, &l);
            for i in 0..nt {
                let bi = res_b_idxs[i];
                let lns = b_full[bi];
                let se_lns = vcov[bi][bi].max(0.0).sqrt();
                let var = (2.0 * lns).exp();
                sigma2_vec.push(var);
                let tl = format_t_label(cache.t_levels[i]);
                r_labels.push(format!("var(e{tl})"));
                r_ests.push(var);
                r_ses.push(2.0 * var * se_lns);
                r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
            }
            let mut k_off = nt;
            for i in 0..nt {
                for j in (i + 1)..nt {
                    if k_off >= res_b_idxs.len() {
                        break;
                    }
                    let bi_i = res_b_idxs[i];
                    let bi_j = res_b_idxs[j];
                    let bi_r = res_b_idxs[k_off];
                    let si = b_full[bi_i].exp();
                    let sj = b_full[bi_j].exp();
                    let rho = b_full[bi_r].tanh();
                    let cval = si * sj * rho;
                    let grad = [cval, cval, si * sj * (1.0 - rho * rho)];
                    let idxs3 = [bi_i, bi_j, bi_r];
                    let mut vc = 0.0;
                    for a in 0..3 {
                        for b in 0..3 {
                            vc += grad[a] * grad[b] * vcov[idxs3[a]][idxs3[b]];
                        }
                    }
                    let se_c = vc.max(0.0).sqrt();
                    let tli = format_t_label(cache.t_levels[i]);
                    let tlj = format_t_label(cache.t_levels[j]);
                    r_labels.push(format!("cov(e{tli},e{tlj})"));
                    r_ests.push(cval);
                    r_ses.push(se_c);
                    r_lo.push(cval - z_crit * se_c);
                    r_hi.push(cval + z_crit * se_c);
                    k_off += 1;
                }
            }
            full_cov = Some(fc);
        }
        ResidualCovType::Exponential | ResidualCovType::SpPower => {
            let bi_r = res_b_idxs[0];
            let lt_r = b_full[bi_r];
            let se_lt = vcov[bi_r][bi_r].max(0.0).sqrt();
            let rho = sigmoid(lt_r);
            let se_r = rho * (1.0 - rho) * se_lt;
            corr_params.push(rho);
            r_labels.push("rho".to_string());
            r_ests.push(rho);
            r_ses.push(se_r);
            r_lo.push(sigmoid(lt_r - z_crit * se_lt));
            r_hi.push(sigmoid(lt_r + z_crit * se_lt));
            if rl.nugget {
                let bi_n = res_b_idxs[1];
                let lt_n = b_full[bi_n];
                let se_n = vcov[bi_n][bi_n].max(0.0).sqrt();
                let nug = sigmoid(lt_n);
                r_labels.push("Nugget".to_string());
                r_ests.push(nug);
                r_ses.push(nug * (1.0 - nug) * se_n);
                r_lo.push(sigmoid(lt_n - z_crit * se_n));
                r_hi.push(sigmoid(lt_n + z_crit * se_n));
            }
            let bi_s = *res_b_idxs.last().unwrap();
            let lns = b_full[bi_s];
            let se_lns = vcov[bi_s][bi_s].max(0.0).sqrt();
            let var = (2.0 * lns).exp();
            sigma2_vec.push(var);
            r_labels.push("var(e)".to_string());
            r_ests.push(var);
            r_ses.push(2.0 * var * se_lns);
            r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
            r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
        }
        ResidualCovType::SpExponential | ResidualCovType::SpGaussian | ResidualCovType::SpSpherical => {
            let bi_p = res_b_idxs[0];
            let ln_p = b_full[bi_p];
            let se_lp = vcov[bi_p][bi_p].max(0.0).sqrt();
            let phi_val = ln_p.exp();
            corr_params.push(phi_val);
            r_labels.push(
                if rl.cov_type == ResidualCovType::SpSpherical {
                    "Range"
                } else {
                    "phi"
                }
                .to_string(),
            );
            r_ests.push(phi_val);
            r_ses.push(phi_val * se_lp);
            r_lo.push((ln_p - z_crit * se_lp).exp());
            r_hi.push((ln_p + z_crit * se_lp).exp());
            if rl.nugget {
                let bi_n = res_b_idxs[1];
                let lt_n = b_full[bi_n];
                let se_n = vcov[bi_n][bi_n].max(0.0).sqrt();
                let nug = sigmoid(lt_n);
                r_labels.push("Nugget".to_string());
                r_ests.push(nug);
                r_ses.push(nug * (1.0 - nug) * se_n);
                r_lo.push(sigmoid(lt_n - z_crit * se_n));
                r_hi.push(sigmoid(lt_n + z_crit * se_n));
            }
            let bi_s = *res_b_idxs.last().unwrap();
            let lns = b_full[bi_s];
            let se_lns = vcov[bi_s][bi_s].max(0.0).sqrt();
            let var = (2.0 * lns).exp();
            sigma2_vec.push(var);
            r_labels.push("var(e)".to_string());
            r_ests.push(var);
            r_ses.push(2.0 * var * se_lns);
            r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
            r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
        }
        ResidualCovType::Exchangeable => {
            let bi_s = res_b_idxs[0];
            let lns = b_full[bi_s];
            let se_lns = vcov[bi_s][bi_s].max(0.0).sqrt();
            let var = (2.0 * lns).exp();
            sigma2_vec.push(var);
            r_labels.push("var(e)".to_string());
            r_ests.push(var);
            r_ses.push(2.0 * var * se_lns);
            r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
            r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
            let bi_r = res_b_idxs[1];
            let atr = b_full[bi_r];
            let se_a = vcov[bi_r][bi_r].max(0.0).sqrt();
            let rho = atr.tanh();
            corr_params.push(rho);
            r_labels.push("rho".to_string());
            r_ests.push(rho);
            r_ses.push((1.0 - rho * rho) * se_a);
            r_lo.push((atr - z_crit * se_a).tanh());
            r_hi.push((atr + z_crit * se_a).tanh());
        }
        ResidualCovType::Ma(q) => {
            for k in 0..*q {
                let bi = res_b_idxs[k];
                let mv = b_full[bi];
                let se = vcov[bi][bi].max(0.0).sqrt();
                corr_params.push(mv);
                r_labels.push(format!("ma{}", k + 1));
                r_ests.push(mv);
                r_ses.push(se);
                r_lo.push(mv - z_crit * se);
                r_hi.push(mv + z_crit * se);
            }
            let bi = res_b_idxs[*q];
            let lns = b_full[bi];
            let se_lns = vcov[bi][bi].max(0.0).sqrt();
            let var = (2.0 * lns).exp();
            sigma2_vec.push(var);
            r_labels.push("var(e)".to_string());
            r_ests.push(var);
            r_ses.push(2.0 * var * se_lns);
            r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
            r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
        }
        ResidualCovType::Toeplitz(order_opt) => {
            let order = order_opt.unwrap_or(1);
            for k in 0..order {
                let bi = res_b_idxs[k];
                let atr = b_full[bi];
                let se_a = vcov[bi][bi].max(0.0).sqrt();
                let rho = atr.tanh();
                corr_params.push(rho);
                r_labels.push(format!("rho{}", k + 1));
                r_ests.push(rho);
                r_ses.push((1.0 - rho * rho) * se_a);
                r_lo.push((atr - z_crit * se_a).tanh());
                r_hi.push((atr + z_crit * se_a).tanh());
            }
            let bi = res_b_idxs[order];
            let lns = b_full[bi];
            let se_lns = vcov[bi][bi].max(0.0).sqrt();
            let var = (2.0 * lns).exp();
            sigma2_vec.push(var);
            r_labels.push("var(e)".to_string());
            r_ests.push(var);
            r_ses.push(2.0 * var * se_lns);
            r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
            r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
        }
        ResidualCovType::Banded(order_opt) => {
            let nt = rl.n_t;
            let order = order_opt.unwrap_or(nt.saturating_sub(1));
            let mut fc = vec![vec![0.0; nt]; nt];
            for i in 0..nt {
                let bi = res_b_idxs[i];
                let lns = b_full[bi];
                let se_lns = vcov[bi][bi].max(0.0).sqrt();
                let var = (2.0 * lns).exp();
                fc[i][i] = var;
                sigma2_vec.push(var);
                let tl = format_t_label(cache.t_levels[i]);
                r_labels.push(format!("var(e{tl})"));
                r_ests.push(var);
                r_ses.push(2.0 * var * se_lns);
                r_lo.push((2.0 * (lns - z_crit * se_lns)).exp());
                r_hi.push((2.0 * (lns + z_crit * se_lns)).exp());
            }
            let mut k_off = nt;
            for d in 1..=order.min(nt.saturating_sub(1)) {
                for i in 0..(nt - d) {
                    if k_off >= res_b_idxs.len() {
                        break;
                    }
                    let bi = res_b_idxs[k_off];
                    let cval = b_full[bi];
                    let se_c = vcov[bi][bi].max(0.0).sqrt();
                    fc[i][i + d] = cval;
                    fc[i + d][i] = cval;
                    let tli = format_t_label(cache.t_levels[i]);
                    let tlj = format_t_label(cache.t_levels[i + d]);
                    r_labels.push(format!("cov(e{tli},e{tlj})"));
                    r_ests.push(cval);
                    r_ses.push(se_c);
                    r_lo.push(cval - z_crit * se_c);
                    r_hi.push(cval + z_crit * se_c);
                    k_off += 1;
                }
            }
            full_cov = Some(fc);
        }
    }

    let resid = MeResidualResult {
        spec: parsed.residual_cov.clone(),
        by_labels: cache.by_labels.clone(),
        param_labels: r_labels,
        param_ests: r_ests,
        param_ses: r_ses,
        param_ci_lo: r_lo,
        param_ci_hi: r_hi,
        sigma2: sigma2_vec,
        corr_params,
        full_cov,
        t_levels: cache.t_levels.clone(),
        b_indices: res_b_idxs,
    };

    // 11. Model Wald chi2 test (all non-intercept FE columns)
    let non_cons_idx: Vec<usize> = (0..p_fe)
        .filter(|&k| fe_names[non_omitted_fe_idx[k]] != "_cons")
        .collect();
    let df_m = non_cons_idx.len() as f64;
    let (chi2, f_stat, ddf_m, p_model) = if !non_cons_idx.is_empty() {
        let m_k = non_cons_idx.len();
        let mut vb = vec![vec![0.0; m_k]; m_k];
        let mut bv = vec![0.0; m_k];
        for (i, &ci) in non_cons_idx.iter().enumerate() {
            bv[i] = final_ev.beta[ci];
            for (j, &cj) in non_cons_idx.iter().enumerate() {
                vb[i][j] = vcov[ci][cj];
            }
        }
        let inv_vb = invert_matrix(&vb).unwrap_or_else(|_| pinv_symmetric(&vb, 1e-10));
        let c2 = dot(&bv, &mat_vec(&inv_vb, &bv)).max(0.0);
        if is_svy {
            let mut strata_set = std::collections::BTreeSet::new();
            let mut sp_set = std::collections::BTreeSet::new();
            let svy = svy_info.unwrap();
            for &r in &full_svy_rows {
                let sk = svy.strata_keys.get(r).cloned().unwrap_or_default();
                strata_set.insert(sk.clone());
                if svy.psu_col.is_some() {
                    let pk = svy.psu_keys.get(r).cloned().unwrap_or_default();
                    sp_set.insert((sk, pk));
                }
            }
            let ns = strata_set.len().max(1);
            let np = if svy.psu_col.is_some() { sp_set.len() } else { n_clust.unwrap_or(cache.clusters.len()) };
            let d = np.saturating_sub(ns).max(1) as f64;
            let dd = (d - df_m + 1.0).max(1.0);
            let fv = c2 * dd / (df_m * d);
            (Some(c2), Some(fv), Some(dd), Some(f_sf(fv, df_m, dd)))
        } else {
            (Some(c2), None, None, Some(chi2_sf(c2, df_m)))
        }
    } else {
        (None, None, None, None)
    };

    // 12. LR test vs linear model (OLS with same ML/REML objective)
    let (ll_c, chi2_c, df_c, p_c) = if has_random_structure
        && !is_pweight
        && !is_svy
        && vce_eff != MeVce::Robust
        && vce_eff != MeVce::Cluster
    {
        let mut null_cache = cache.clone();
        for cl in &mut null_cache.clusters {
            cl.re_blocks.clear();
            cl.by_ids = None;
            cl.t_vals = None;
            cl.t_idx = None;
            cl.dist_mat = None;
            if let Some(tree) = cl.weight_tree.take() {
                cl.w1 = tree.obs_eff_w;
                cl.w2 = 1.0;
            }
        }
        null_cache.re_layouts.clear();
        null_cache.res_layout = ResParamLayout {
            cov_type: ResidualCovType::Independent,
            n_by: 1,
            n_t: 1,
            nugget: false,
            offset: 0,
            n_params: 0,
            has_common_scale: true,
            max_cluster_n: 2,
            explicit_scale_param: false,
        };
        let ll0 = eval_mixed_ll(&null_cache, &[], None, None).map(|e| e.ll);
        let lr_chibar = {
            let n_re_p: usize = cache.re_layouts.iter().map(|l| l.n_params).sum();
            let dc = psi_est.len().saturating_sub(1);
            dc == 1 && n_re_p == 1 && cache.res_layout.n_params == 0
        };
        if let Some(l0) = ll0 {
            let dc = (psi_est.len()).saturating_sub(1);
            if dc > 0 {
                let c2 = (2.0 * (ll - l0)).max(0.0);
                let pc = if lr_chibar {
                    if c2 <= 1e-10 { 1.0 } else { 0.5 * chi2_sf(c2, 1.0) }
                } else {
                    chi2_sf(c2, dc as f64)
                };
                (Some(l0), Some(c2), dc, Some(pc))
            } else {
                (Some(l0), None, 0, None)
            }
        } else {
            (None, None, 0, None)
        }
    } else {
        (None, None, 0, None)
    };

    let (n_obs_reported, groups) = if is_fweight {
        let tot_fw = n_obs_eff.round() as usize;
        let mut fw_groups = Vec::with_capacity(groups.len());
        for (lvl_idx, gsum) in groups.into_iter().enumerate() {
            let mut g_counts: Vec<f64> = vec![0.0; gsum.n_groups];
            for cl in &cache.clusters {
                if let Some(ref tree) = cl.weight_tree {
                    for (a, &li) in cl.local_idx.iter().enumerate() {
                        let gid = row_group_ids[lvl_idx][li];
                        g_counts[gid] += tree.obs_eff_w[a];
                    }
                } else {
                    for (a, &li) in cl.local_idx.iter().enumerate() {
                        let gid = row_group_ids[lvl_idx][li];
                        g_counts[gid] += cl.w1[a] * cl.w2;
                    }
                }
            }
            let min_c = g_counts.iter().map(|v| v.round() as usize).min().unwrap_or(0);
            let max_c = g_counts.iter().map(|v| v.round() as usize).max().unwrap_or(0);
            let avg_c = tot_fw as f64 / gsum.n_groups.max(1) as f64;
            fw_groups.push(MeGroupSummary {
                name: gsum.name,
                n_groups: gsum.n_groups,
                min: min_c,
                avg: avg_c,
                max: max_c,
            });
        }
        (tot_fw, fw_groups)
    } else if svy_info.is_some_and(|s| s.subpop_mask.is_some()) {
        (full_svy_rows.len(), groups)
    } else {
        (n_obs, groups)
    };

    let mut extra_e = HashMap::new();
    if let Some(svy) = svy_info {
        let mut strata_set = std::collections::BTreeSet::new();
        let mut sp_set = std::collections::BTreeSet::new();
        let mut pop = 0.0_f64;
        for &r in &full_svy_rows {
            let sk = svy.strata_keys.get(r).cloned().unwrap_or_default();
            strata_set.insert(sk.clone());
            if svy.psu_col.is_some() {
                let pk = svy.psu_keys.get(r).cloned().unwrap_or_default();
                sp_set.insert((sk, pk));
            }
            let a = fe_weights_opt.and_then(|v| v.get(r).and_then(|x| *x)).unwrap_or(1.0);
            let mut b = 1.0_f64;
            for rw_opt in re_weights_by_eq {
                if let Some(rw) = rw_opt {
                    b *= rw.get(r).and_then(|x| *x).unwrap_or(1.0);
                }
            }
            pop += a * b;
        }
        let ns = strata_set.len().max(1);
        let np = if svy.psu_col.is_some() {
            sp_set.len()
        } else {
            n_clust.unwrap_or(cache.clusters.len())
        };
        extra_e.insert("N_pop".to_string(), Cell::Number(pop));
        extra_e.insert("N_psu".to_string(), Cell::Number(np as f64));
        extra_e.insert("N_strata".to_string(), Cell::Number(ns as f64));
        extra_e.insert("df_r".to_string(), Cell::Number(np.saturating_sub(ns) as f64));
        if svy.subpop_mask.is_some() {
            extra_e.insert("N_sub".to_string(), Cell::Number(n_obs as f64));
            let subpop_w: f64 = sample_rows
                .iter()
                .map(|&r| {
                    let a = fe_weights_opt.and_then(|v| v.get(r).and_then(|x| *x)).unwrap_or(1.0);
                    let mut b = 1.0_f64;
                    for rw_opt in re_weights_by_eq {
                        if let Some(rw) = rw_opt {
                            b *= rw.get(r).and_then(|x| *x).unwrap_or(1.0);
                        }
                    }
                    a * b
                })
                .sum();
            extra_e.insert("N_subpop".to_string(), Cell::Number(subpop_w));
        }
    }

    let title = if is_svy {
        "Survey: Mixed-effects ML regression".to_string()
    } else if parsed.reml {
        "Mixed-effects REML regression".to_string()
    } else {
        "Mixed-effects ML regression".to_string()
    };

    let mut model = MeFittedModel {
        cmd: MeCommand::Mixed,
        title,
        cmdline: cmdline.to_string(),
        depvars: vec![depvar_name],
        depvar_cols: vec![depvar_col],
        family: MeFamily::Gaussian,
        link: MeLink::Identity,
        surv_dist: None,
        surv_aft: false,
        reml: parsed.reml,
        noconstant: parsed.fe_noconstant,
        has_intercept,
        offset_var: None,
        offset_col: None,
        offset_is_log: false,
        binomial_var: None,
        binomial_const: None,
        categories: Vec::new(),
        n_cuts: 0,
        ll_limit: None,
        ul_limit: None,
        ll_const: None,
        ul_const: None,
        n_unc: n_obs_reported,
        n_lc: 0,
        n_rc: 0,
        n_int: 0,
        n_obs: n_obs_reported,
        sample_mask: final_mask,
        sample_rows,
        x_term_names,
        x_terms,
        x_omitted,
        x_omitted_reasons,
        beta: beta_full,
        fe_names,
        k_f: p_fe,
        k_aux: 0,
        k_r: psi_est.len(),
        k_rs: cache.re_layouts.iter().map(|l| l.n_params).sum(),
        k_rc: cache.res_layout.n_params + if cache.res_layout.has_common_scale { 1 } else { 0 },
        b: b_full,
        b_eqs,
        b_names,
        vcov,
        vcov_modelbased: vcov_oim,
        ivars,
        ivar_cols,
        groups,
        row_group_ids,
        group_keys,
        re_specs: parsed.re_levels.clone(),
        re_term_names,
        re_terms,
        re_covs,
        resid: Some(resid),
        aux_names: Vec::new(),
        aux_vals: Vec::new(),
        aux_ses: Vec::new(),
        aux_b_indices: Vec::new(),
        int_method: IntMethod::Mvaghermite,
        int_points: 0,
        is_crossed,
        ll,
        ll_0: None,
        ll_c,
        chi2,
        df_m,
        p_model,
        chi2_c,
        df_c,
        p_c,
        lr_is_chibar: df_c == 1
            && cache.re_layouts.iter().map(|l| l.n_params).sum::<usize>() == 1
            && cache.res_layout.n_params == 0,
        c_model_label: "linear model".to_string(),
        converged: true,
        iterations: iters,
        vce: vce_eff,
        clustvar: clustvar_eff,
        n_clust,
        level: parsed.level,
        wtype,
        wexp,
        higher_weights,
        df_method: parsed.df_method,
        df_use_oim: false,
        df_vec: None,
        df_min: None,
        df_avg: None,
        df_max: None,
        f_stat,
        ddf_m,
        v_kr: None,
        dftable: parsed.dftable.clone(),
        eb_means: None,
        eb_means_ses: None,
        eb_modes: None,
        eb_modes_ses: None,
        re_eq_group_ids: Vec::new(),
        re_eq_group_keys: Vec::new(),
        show_eform: false,
        eform_label: None,
        show_variance: parsed.show_variance,
        nofvlabel: parsed.nofvlabel,
        nogroup: parsed.nogroup,
        noheader: parsed.noheader,
        notable: parsed.notable,
        nofetable: parsed.nofetable,
        noretable: parsed.noretable,
        coeflegend: parsed.coeflegend,
        noci: parsed.noci,
        nopvalues: parsed.nopvalues,
        estmetric: parsed.estmetric,
        small_display: parsed.small,
        is_svy,
        extra_e,
        sd_cov_params: Vec::new(),
        menl_state: None,
        mixed_cache: Some(cache),
        glmm_cache: None,
    };

    // 13. Small-sample DF postestimation if requested
    if let Some(dm) = parsed.df_method {
        if let Some((dfv, vkr, fstat, ddfm)) = compute_df_for_method(&model, dm) {
            if !dfv.is_empty() {
                let dmin = dfv.iter().copied().fold(f64::INFINITY, f64::min);
                let dmax = dfv.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let davg = dfv.iter().sum::<f64>() / dfv.len() as f64;
                model.df_min = Some(dmin);
                model.df_avg = Some(davg);
                model.df_max = Some(dmax);
                model.df_vec = Some(dfv);
            }
            if let (Some(fv), Some(dd)) = (fstat, ddfm) {
                model.f_stat = Some(fv);
                model.ddf_m = Some(dd);
                model.p_model = Some(f_sf(fv, df_m, dd));
            }
            model.v_kr = vkr;
        }
    }

    Ok(model)
}

fn format_t_label(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

fn top_level_var_opt(s: &str) -> Option<String> {
    if s == "_all" { None } else { Some(s.to_string()) }
}
