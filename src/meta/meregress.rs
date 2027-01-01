#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! Stata 19 `[META]` `meta meregress` and `meta multilevel` engine.
//!
//! Fits nested G-level linear mixed-effects meta-regression models with known
//! within-study sampling variances using profiled REML or ML log-likelihood
//! maximization (Nelder-Mead/BFGS + finite-difference Hessian OIM covariance).

use std::collections::HashMap;

use crate::errors::rc_err;
use crate::matrix::{is_mat_missing, StataMatrix};
use crate::meta::{
    bfgs_maximize, cholesky, cholesky_inv, cholesky_logdet, cholesky_solve, mat_mul, mat_t,
    mat_vec, numeric_hessian, safe_invert,
};
use crate::regression::{chi2_sf, jacobi_eigen_symmetric};

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ReCovKind {
    Independent,
    Identity,
    Exchangeable,
    Unstructured,
    Custom,
}

impl ReCovKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Independent => "Independent",
            Self::Identity => "Identity",
            Self::Exchangeable => "Exchangeable",
            Self::Unstructured => "Unstructured",
            Self::Custom => "Custom",
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum CustomEntry {
    Fixed(f64),
    Free(usize),
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ReLevelSpec {
    pub var_name: String,
    pub cov_kind: ReCovKind,
    pub col_names: Vec<String>,
    pub has_cons: bool,
    pub custom_mat: Option<StataMatrix>,
    pub custom_entries: Vec<Vec<CustomEntry>>,
    pub n_custom_free: usize,
    /// Raw group key values per observation (used to build nested IDs).
    pub raw_ids: Vec<String>,
    /// Optional fixed SD for random-intercept models (`meta multilevel ..., relevels(..., sd(#)))`).
    pub fixed_sd: Option<f64>,
    /// Columns of Z for this level (length `q_l`, each length `n`).
    pub z_cols: Vec<Vec<f64>>,
    /// Nested group index (0..n_groups_l) per observation.
    pub group_idx: Vec<usize>,
    /// Display labels for each group index.
    pub group_labels: Vec<String>,
    /// Number of unique nested groups at this level.
    pub n_groups: usize,
}

impl ReLevelSpec {
    pub fn dim(&self) -> usize {
        self.col_names.len()
    }

    pub fn n_params(&self) -> usize {
        if self.fixed_sd.is_some() {
            return 0;
        }
        let q = self.dim();
        match self.cov_kind {
            ReCovKind::Independent => q,
            ReCovKind::Identity => 1,
            ReCovKind::Exchangeable => {
                if q <= 1 {
                    1
                } else {
                    2
                }
            }
            ReCovKind::Unstructured => q * (q + 1) / 2,
            ReCovKind::Custom => self.n_custom_free,
        }
    }

    pub fn param_stripes(&self, level_num: usize) -> Vec<(String, String)> {
        if self.fixed_sd.is_some() {
            return Vec::new();
        }
        let q = self.dim();
        let mut out = Vec::new();
        match self.cov_kind {
            ReCovKind::Independent => {
                for j in 0..q {
                    out.push((format!("lns{level_num}_1_{}", j + 1), "_cons".to_string()));
                }
            }
            ReCovKind::Identity => {
                out.push((format!("lns{level_num}_1_1"), "_cons".to_string()));
            }
            ReCovKind::Exchangeable => {
                out.push((format!("lns{level_num}_1_1"), "_cons".to_string()));
                if q > 1 {
                    out.push((format!("atr{level_num}_1_1_2"), "_cons".to_string()));
                }
            }
            ReCovKind::Unstructured => {
                for j in 0..q {
                    out.push((format!("lns{level_num}_1_{}", j + 1), "_cons".to_string()));
                }
                for j in 0..q {
                    for k in (j + 1)..q {
                        out.push((
                            format!("atr{level_num}_1_{}_{}", j + 1, k + 1),
                            "_cons".to_string(),
                        ));
                    }
                }
            }
            ReCovKind::Custom => {
                for p in 0..self.n_custom_free {
                    out.push((format!("vc{level_num}_{}", p + 1), "_cons".to_string()));
                }
            }
        }
        out
    }

    pub fn build_cov(&self, params: &[f64]) -> Option<Vec<Vec<f64>>> {
        let q = self.dim();
        if q == 0 {
            return Some(Vec::new());
        }
        if let Some(sd) = self.fixed_sd {
            if !sd.is_finite() || sd < 0.0 {
                return None;
            }
            let v = sd * sd;
            let mut g = vec![vec![0.0_f64; q]; q];
            for j in 0..q {
                g[j][j] = v;
            }
            return Some(g);
        }
        let mut g = vec![vec![0.0_f64; q]; q];
        match self.cov_kind {
            ReCovKind::Independent => {
                for j in 0..q {
                    let s = params[j].clamp(-18.0, 18.0).exp();
                    g[j][j] = s * s;
                }
            }
            ReCovKind::Identity => {
                let s = params[0].clamp(-18.0, 18.0).exp();
                let v = s * s;
                for j in 0..q {
                    g[j][j] = v;
                }
            }
            ReCovKind::Exchangeable => {
                let s = params[0].clamp(-18.0, 18.0).exp();
                let v = s * s;
                let rho = if q > 1 {
                    let min_rho = -1.0 / ((q - 1) as f64) + 1e-6;
                    let raw = params[1].clamp(-12.0, 12.0).tanh();
                    if raw < min_rho {
                        min_rho
                    } else {
                        raw.min(1.0 - 1e-7)
                    }
                } else {
                    0.0
                };
                for j in 0..q {
                    for k in 0..q {
                        g[j][k] = if j == k { v } else { v * rho };
                    }
                }
            }
            ReCovKind::Unstructured => {
                if q >= 3 {
                    // Smooth unconstrained log-Cholesky parameterization G = L L'
                    // params[0..q] = log(L_ii), params[q..] = L_ij (i > j, row-major)
                    let mut l = vec![vec![0.0_f64; q]; q];
                    for i in 0..q {
                        l[i][i] = params[i].clamp(-18.0, 18.0).exp();
                    }
                    let mut idx = q;
                    for i in 1..q {
                        for j in 0..i {
                            l[i][j] = params[idx];
                            idx += 1;
                        }
                    }
                    for i in 0..q {
                        for j in i..q {
                            let mut s = 0.0;
                            for k in 0..=i {
                                s += l[i][k] * l[j][k];
                            }
                            g[i][j] = s;
                            g[j][i] = s;
                        }
                    }
                } else {
                    let sds: Vec<f64> = (0..q).map(|j| params[j].clamp(-18.0, 18.0).exp()).collect();
                    let mut idx = q;
                    for j in 0..q {
                        g[j][j] = sds[j] * sds[j];
                        for k in (j + 1)..q {
                            let rho = params[idx].clamp(-12.0, 12.0).tanh();
                            idx += 1;
                            let cov = rho * sds[j] * sds[k];
                            g[j][k] = cov;
                            g[k][j] = cov;
                        }
                    }
                }
            }
            ReCovKind::Custom => {
                // Stata `covariance(custom matname)`: diagonal entries are SDs,
                // off-diagonal entries are correlations.
                let mut sds = vec![0.0_f64; q];
                for j in 0..q {
                    let sd = match &self.custom_entries[j][j] {
                        CustomEntry::Fixed(fv) => *fv,
                        CustomEntry::Free(pi) => params[*pi].clamp(-18.0, 18.0).exp(),
                    };
                    if !sd.is_finite() || sd < 0.0 {
                        return None;
                    }
                    sds[j] = sd;
                    g[j][j] = sd * sd;
                }
                for j in 0..q {
                    for k in (j + 1)..q {
                        let rho = match &self.custom_entries[j][k] {
                            CustomEntry::Fixed(fv) => *fv,
                            CustomEntry::Free(pi) => params[*pi].clamp(-12.0, 12.0).tanh(),
                        };
                        if !rho.is_finite() || rho.abs() > 1.0 + 1e-9 {
                            return None;
                        }
                        let rho_c = rho.clamp(-1.0, 1.0);
                        let cov = rho_c * sds[j] * sds[k];
                        g[j][k] = cov;
                        g[k][j] = cov;
                    }
                }
                let (eigs, _) = jacobi_eigen_symmetric(&g);
                if eigs.iter().any(|&e| e < -1e-9) {
                    return None;
                }
            }
        }
        // Small jitter only for PSD boundary check in likelihood (cholesky handled separately)
        Some(g)
    }

    /// Build covariance matrix from Stata-parameterized theta (lns, atr) for ALL dimensions q.
    /// Unlike `build_cov`, this never interprets `Unstructured` with `q >= 3` as log-Cholesky
    /// and does not reject slight PSD perturbations during finite-difference Jacobians.
    pub fn build_cov_from_stata_theta(&self, params: &[f64]) -> Option<Vec<Vec<f64>>> {
        let q = self.dim();
        if q == 0 {
            return Some(Vec::new());
        }
        if self.cov_kind == ReCovKind::Unstructured && self.fixed_sd.is_none() {
            let mut g = vec![vec![0.0_f64; q]; q];
            let sds: Vec<f64> = (0..q).map(|j| params[j].clamp(-18.0, 18.0).exp()).collect();
            let mut idx = q;
            for j in 0..q {
                g[j][j] = sds[j] * sds[j];
                for k in (j + 1)..q {
                    let rho = params[idx].clamp(-12.0, 12.0).tanh();
                    idx += 1;
                    let cov = rho * sds[j] * sds[k];
                    g[j][k] = cov;
                    g[k][j] = cov;
                }
            }
            return Some(g);
        }
        self.build_cov(params)
    }
}

/// Parse a custom covariance pattern matrix into `CustomEntry` grid.
/// Standard missing `.` assigns a unique free parameter for each symmetric pair.
/// Extended missing `.a`..`.z` shares a single free parameter across cells with the same code.
pub fn parse_custom_cov_matrix(mat: &StataMatrix) -> Result<(Vec<Vec<CustomEntry>>, usize), String> {
    if mat.rows != mat.cols || mat.rows == 0 {
        return Err(rc_err(503, "custom covariance matrix must be square and non-empty"));
    }
    let q = mat.rows;
    let mut entries = vec![vec![CustomEntry::Fixed(0.0); q]; q];
    let mut ext_map: HashMap<u64, usize> = HashMap::new();
    let mut next_free = 0usize;

    for i in 0..q {
        for j in 0..=i {
            let v = mat.data[i * q + j];
            let entry = if is_mat_missing(v) {
                if let Some(code) = mat_ext_missing_tag(v) {
                    let idx = *ext_map.entry(code).or_insert_with(|| {
                        let id = next_free;
                        next_free += 1;
                        id
                    });
                    CustomEntry::Free(idx)
                } else {
                    let id = next_free;
                    next_free += 1;
                    CustomEntry::Free(id)
                }
            } else {
                CustomEntry::Fixed(v)
            };
            entries[i][j] = entry.clone();
            entries[j][i] = entry;
        }
    }
    Ok((entries, next_free))
}

fn mat_ext_missing_tag(v: f64) -> Option<u64> {
    // Check mat_f64_to_cell to recognize extended missing encoding without duplicating magic constants
    match crate::matrix::mat_f64_to_cell(v) {
        crate::dataset::Cell::ExtendedMissing(c) => Some(c as u64),
        crate::dataset::Cell::Missing => None,
        _ => None,
    }
}

#[derive(Debug, Clone)]
pub struct MetaMeOptions {
    pub is_multilevel: bool,
    pub reml: bool,
    pub depvar: String,
    pub indepvars: Vec<String>,
    pub has_cons: bool,
    pub level: f64,
    pub std_display: bool, // default true (variance) vs false (std. dev.)
    pub max_iter: usize,
    pub sample_mask: Vec<bool>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MetaMeResult {
    pub is_multilevel: bool,
    pub reml: bool,
    pub depvar: String,
    pub indepvars: Vec<String>,
    pub has_cons: bool,
    pub n_obs: usize,
    pub p: usize,
    pub ll: f64,
    pub beta: Vec<f64>,
    pub v_beta: Vec<Vec<f64>>,
    pub se_beta: Vec<f64>,
    pub theta: Vec<f64>,
    pub v_theta: Vec<Vec<f64>>,
    pub se_theta: Vec<f64>,
    pub levels: Vec<ReLevelSpec>,
    pub g_mats: Vec<Vec<Vec<f64>>>,
    pub chi2: f64,
    pub df_m: usize,
    pub p_m: f64,
    pub q_res: f64,
    pub df_res: usize,
    pub p_q_res: f64,
    pub i2_q: f64,
    pub h2_q: f64,
    #[serde(default)]
    pub has_random_slopes: bool,
    pub i2_ht_total: f64,
    pub h2_ht_total: f64,
    pub i2_ht_levels: Vec<f64>,
    pub s2_typical: f64,
    pub tau2_total: f64,
    pub converged: bool,
    pub sample_mask: Vec<bool>,
    pub y: Vec<f64>,
    pub v: Vec<f64>,
    pub x: Vec<Vec<f64>>,
    /// Observation indices in original dataset corresponding to rows 0..n_obs
    pub obs_indices: Vec<usize>,
    /// BLUPs per level: `reffects[l][g][j]`
    pub reffects: Vec<Vec<Vec<f64>>>,
    /// Comparative SEs per level: `reses_comp[l][g][j]`
    pub reses_comp: Vec<Vec<Vec<f64>>>,
    /// Diagnostic SEs per level: `reses_diag[l][g][j]`
    pub reses_diag: Vec<Vec<Vec<f64>>>,
    /// Full parameter vector `b = [beta, theta]` and stripes
    pub full_b: Vec<f64>,
    pub full_v: Vec<Vec<f64>>,
    pub full_eqs: Vec<String>,
    pub full_names: Vec<String>,
}

struct ClusterData {
    rows: Vec<usize>,
    y: Vec<f64>,
    v: Vec<f64>,
    x: Vec<Vec<f64>>,
    /// For each level `l`, map from local group index -> `(global_group_idx, local_rows_and_z)`
    level_blocks: Vec<Vec<(usize, Vec<usize>, Vec<Vec<f64>>)>>,
}

fn build_clusters(
    n: usize,
    y: &[f64],
    v: &[f64],
    x: &[Vec<f64>],
    levels: &[ReLevelSpec],
) -> Vec<ClusterData> {
    if levels.is_empty() {
        return vec![ClusterData {
            rows: (0..n).collect(),
            y: y.to_vec(),
            v: v.to_vec(),
            x: x.to_vec(),
            level_blocks: Vec::new(),
        }];
    }
    let n_top = levels[0].n_groups;
    let mut top_rows: Vec<Vec<usize>> = vec![Vec::new(); n_top];
    for i in 0..n {
        top_rows[levels[0].group_idx[i]].push(i);
    }
    let mut clusters = Vec::with_capacity(n_top);
    for rows in top_rows {
        let m = rows.len();
        if m == 0 {
            continue;
        }
        let yc: Vec<f64> = rows.iter().map(|&i| y[i]).collect();
        let vc: Vec<f64> = rows.iter().map(|&i| v[i]).collect();
        let xc: Vec<Vec<f64>> = rows.iter().map(|&i| x[i].clone()).collect();
        let mut level_blocks = Vec::with_capacity(levels.len());
        for lvl in levels {
            let mut by_g: HashMap<usize, (Vec<usize>, Vec<Vec<f64>>)> = HashMap::new();
            let q = lvl.dim();
            for (local_i, &orig_i) in rows.iter().enumerate() {
                let g = lvl.group_idx[orig_i];
                let entry = by_g.entry(g).or_insert_with(|| (Vec::new(), Vec::new()));
                entry.0.push(local_i);
                let zrow: Vec<f64> = (0..q).map(|j| lvl.z_cols[j][orig_i]).collect();
                entry.1.push(zrow);
            }
            let mut vec_b: Vec<(usize, Vec<usize>, Vec<Vec<f64>>)> = by_g
                .into_iter()
                .map(|(g, (lr, zr))| (g, lr, zr))
                .collect();
            vec_b.sort_by_key(|t| t.0);
            level_blocks.push(vec_b);
        }
        clusters.push(ClusterData {
            rows,
            y: yc,
            v: vc,
            x: xc,
            level_blocks,
        });
    }
    clusters
}

fn cluster_v_mat(c: &ClusterData, g_mats: &[Vec<Vec<f64>>]) -> Vec<Vec<f64>> {
    let m = c.y.len();
    let mut mat = vec![vec![0.0_f64; m]; m];
    for i in 0..m {
        mat[i][i] = c.v[i];
    }
    for (l, blocks) in c.level_blocks.iter().enumerate() {
        let g = &g_mats[l];
        let q = g.len();
        if q == 0 {
            continue;
        }
        for (_, lrows, zrows) in blocks {
            let len = lrows.len();
            for a in 0..len {
                let ra = lrows[a];
                let za = &zrows[a];
                for b in a..len {
                    let rb = lrows[b];
                    let zb = &zrows[b];
                    let mut acc = 0.0_f64;
                    for j in 0..q {
                        for k in 0..q {
                            acc += za[j] * g[j][k] * zb[k];
                        }
                    }
                    mat[ra][rb] += acc;
                    if a != b {
                        mat[rb][ra] += acc;
                    }
                }
            }
        }
    }
    mat
}

fn eval_profile_ll(
    clusters: &[ClusterData],
    levels: &[ReLevelSpec],
    theta: &[f64],
    n_obs: usize,
    p: usize,
    reml: bool,
) -> Option<(f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<Vec<f64>>>)> {
    let mut g_mats = Vec::with_capacity(levels.len());
    let mut offset = 0usize;
    for lvl in levels {
        let np = lvl.n_params();
        let g = lvl.build_cov(&theta[offset..offset + np])?;
        offset += np;
        g_mats.push(g);
    }

    let mut xtvix = vec![vec![0.0_f64; p]; p];
    let mut xtviy = vec![0.0_f64; p];
    let mut logdet_v = 0.0_f64;
    let mut vi_list: Vec<Vec<Vec<f64>>> = Vec::with_capacity(clusters.len());

    for c in clusters {
        let vc = cluster_v_mat(c, &g_mats);
        let l = cholesky(&vc)?;
        logdet_v += cholesky_logdet(&l);
        let vi = cholesky_inv(&l);
        let m = c.y.len();
        for i in 0..m {
            for j in 0..m {
                let vij = vi[i][j];
                let yj = c.y[j];
                for a in 0..p {
                    let xia = c.x[i][a];
                    xtviy[a] += xia * vij * yj;
                    for b in 0..p {
                        xtvix[a][b] += xia * vij * c.x[j][b];
                    }
                }
            }
        }
        vi_list.push(vi);
    }

    let lx = if p > 0 {
        cholesky(&xtvix)?
    } else {
        Vec::new()
    };
    let beta = if p > 0 {
        cholesky_solve(&lx, &xtviy)
    } else {
        Vec::new()
    };
    let v_beta = if p > 0 {
        cholesky_inv(&lx)
    } else {
        Vec::new()
    };
    let mut rtvir = 0.0_f64;
    for (ci, c) in clusters.iter().enumerate() {
        let vi = &vi_list[ci];
        let m = c.y.len();
        let mut r = vec![0.0_f64; m];
        for i in 0..m {
            let mut xb = 0.0;
            for a in 0..p {
                xb += c.x[i][a] * beta[a];
            }
            r[i] = c.y[i] - xb;
        }
        for i in 0..m {
            let mut s = 0.0;
            for j in 0..m {
                s += vi[i][j] * r[j];
            }
            rtvir += r[i] * s;
        }
    }

    let l2pi = (2.0 * std::f64::consts::PI).ln();
    let ll = if reml {
        let logdet_x = if p > 0 { cholesky_logdet(&lx) } else { 0.0 };
        let logdet_xtx = if p > 0 {
            let mut xtx = vec![vec![0.0_f64; p]; p];
            for c in clusters {
                for row in &c.x {
                    for a in 0..p {
                        for b in 0..p {
                            xtx[a][b] += row[a] * row[b];
                        }
                    }
                }
            }
            cholesky(&xtx).map(|l| cholesky_logdet(&l)).unwrap_or(0.0)
        } else {
            0.0
        };
        -0.5 * (((n_obs as f64) - (p as f64)) * l2pi + logdet_v + logdet_x - logdet_xtx + rtvir)
    } else {
        -0.5 * ((n_obs as f64) * l2pi + logdet_v + rtvir)
    };
    if !ll.is_finite() {
        return None;
    }
    Some((ll, beta, v_beta, g_mats))
}

fn default_theta_init(levels: &[ReLevelSpec], scale_sd: f64) -> Vec<f64> {
    let mut theta = Vec::new();
    let s0 = scale_sd.max(0.05);
    let ls = s0.ln();
    for lvl in levels {
        if lvl.fixed_sd.is_some() {
            continue;
        }
        let q = lvl.dim();
        match lvl.cov_kind {
            ReCovKind::Independent => {
                for _ in 0..q {
                    theta.push(ls);
                }
            }
            ReCovKind::Identity => theta.push(ls),
            ReCovKind::Exchangeable => {
                theta.push(ls);
                if q > 1 {
                    theta.push(0.0);
                }
            }
            ReCovKind::Unstructured => {
                theta.resize(theta.len() + q, ls);
                theta.resize(theta.len() + q * (q - 1) / 2, 0.0);
            }
            ReCovKind::Custom => {
                let mut seen_diag = vec![false; lvl.n_custom_free];
                for j in 0..q {
                    if let CustomEntry::Free(pi) = lvl.custom_entries[j][j] {
                        seen_diag[pi] = true;
                    }
                }
                for is_d in seen_diag {
                    theta.push(if is_d { ls } else { 0.0 });
                }
            }
        }
    }
    theta
}

pub fn fit_meta_meregress(
    y: &[f64],
    v: &[f64],
    x: &[Vec<f64>],
    levels: Vec<ReLevelSpec>,
    obs_indices: Vec<usize>,
    opts: &MetaMeOptions,
) -> Result<MetaMeResult, String> {
    let n_obs = y.len();
    let p = opts.indepvars.len() + if opts.has_cons { 1 } else { 0 };
    if n_obs == 0 {
        return Err(rc_err(2000, "no observations"));
    }
    if n_obs < p {
        return Err(rc_err(2001, "insufficient observations"));
    }
    for &vi in v {
        if !vi.is_finite() || vi <= 0.0 {
            return Err(rc_err(459, "within-study variances must be strictly positive"));
        }
    }

    let clusters = build_clusters(n_obs, y, v, x, &levels);
    let n_theta: usize = levels.iter().map(|l| l.n_params()).sum();

    // Scale initial SD from residual dispersion
    let y_mean: f64 = y.iter().sum::<f64>() / (n_obs as f64);
    let y_var: f64 = y.iter().map(|&yi| (yi - y_mean) * (yi - y_mean)).sum::<f64>()
        / (n_obs.max(2) as f64 - 1.0);
    let v_mean: f64 = v.iter().sum::<f64>() / (n_obs as f64);
    let init_sd = ((y_var - v_mean).max(0.01) / (levels.len().max(1) as f64)).sqrt();

    let obj = |th: &[f64]| -> f64 {
        eval_profile_ll(&clusters, &levels, th, n_obs, p, opts.reml)
            .map(|r| r.0)
            .unwrap_or(-1e30)
    };

    let (theta_hat, converged) = if n_theta > 0 {
        let mut best_th = default_theta_init(&levels, init_sd);
        let mut best_ll = obj(&best_th);
        // Multi-start for robustness (especially with random slopes & custom covariances)
        let mut starts: Vec<Vec<f64>> = vec![
            default_theta_init(&levels, init_sd),
            default_theta_init(&levels, init_sd * 0.3),
            default_theta_init(&levels, init_sd * 2.0),
            default_theta_init(&levels, 0.25),
        ];
        // Add asymmetric starts where slope SDs are scaled down relative to intercept SDs
        {
            let mut asym = default_theta_init(&levels, init_sd);
            let mut off = 0usize;
            for lvl in &levels {
                let np = lvl.n_params();
                if lvl.dim() > 1 && np >= 2 {
                    asym[off] = (init_sd * 0.1).max(0.01).ln();
                    asym[off + 1] = (init_sd * 0.5).max(0.02).ln();
                }
                off += np;
            }
            starts.push(asym);
            let mut asym2 = default_theta_init(&levels, 0.15);
            let mut off2 = 0usize;
            for lvl in &levels {
                let np = lvl.n_params();
                if lvl.dim() > 1 && np >= 2 {
                    asym2[off2] = 0.03_f64.ln();
                    asym2[off2 + 1] = 0.06_f64.ln();
                }
                off2 += np;
            }
            starts.push(asym2);
        }
        for th0 in &starts {
            let ll0 = obj(th0);
            if ll0 > -1e25 {
                let (th_opt, ll_opt, _, _) = bfgs_maximize(obj, th0, opts.max_iter.max(250), 1e-9);
                if ll_opt.is_finite() && ll_opt > best_ll {
                    best_ll = ll_opt;
                    best_th = th_opt;
                }
            }
        }
        // Final polish
        let (th_fin, ll_fin, _, conv) = bfgs_maximize(obj, &best_th, opts.max_iter.max(250), 1e-9);
        if ll_fin.is_finite() && ll_fin >= best_ll {
            (th_fin, conv)
        } else {
            (best_th, true)
        }
    } else {
        (Vec::new(), true)
    };

    let (ll, beta, v_beta, g_mats) = eval_profile_ll(&clusters, &levels, &theta_hat, n_obs, p, opts.reml)
        .ok_or_else(|| rc_err(430, "meta meregress failed to evaluate likelihood at optimum"))?;

    // OIM covariance for theta via numeric Hessian of profile log-likelihood
    let v_theta = if n_theta > 0 {
        let h = numeric_hessian(obj, &theta_hat);
        let mut neg_h = vec![vec![0.0_f64; n_theta]; n_theta];
        for i in 0..n_theta {
            for j in 0..n_theta {
                neg_h[i][j] = -0.5 * (h[i][j] + h[j][i]);
            }
        }
        match safe_invert(&neg_h) {
            Ok(inv) => {
                // Ensure diagonal non-negative
                let mut clean = inv;
                for i in 0..n_theta {
                    if !clean[i][i].is_finite() || clean[i][i] < 0.0 {
                        clean[i][i] = 0.0;
                    }
                }
                clean
            }
            Err(_) => vec![vec![0.0_f64; n_theta]; n_theta],
        }
    } else {
        Vec::new()
    };

    // Convert any Unstructured level with q >= 3 from log-Cholesky back to Stata (lns, atr)
    let has_logchol = levels
        .iter()
        .any(|l| l.fixed_sd.is_none() && l.cov_kind == ReCovKind::Unstructured && l.dim() >= 3);
    let to_stata_theta = |th: &[f64]| -> Vec<f64> {
        let mut out = Vec::with_capacity(th.len());
        let mut off = 0usize;
        for lvl in &levels {
            let np = lvl.n_params();
            let slice = &th[off..off + np];
            if lvl.fixed_sd.is_none() && lvl.cov_kind == ReCovKind::Unstructured && lvl.dim() >= 3 {
                let q = lvl.dim();
                let mut l = vec![vec![0.0_f64; q]; q];
                for i in 0..q {
                    l[i][i] = slice[i].clamp(-18.0, 18.0).exp();
                }
                let mut idx = q;
                for i in 1..q {
                    for j in 0..i {
                        l[i][j] = slice[idx];
                        idx += 1;
                    }
                }
                let mut g = vec![vec![0.0_f64; q]; q];
                for i in 0..q {
                    for j in i..q {
                        let mut s = 0.0;
                        for k in 0..=i {
                            s += l[i][k] * l[j][k];
                        }
                        g[i][j] = s;
                        g[j][i] = s;
                    }
                }
                for j in 0..q {
                    out.push(0.5 * g[j][j].max(1e-30).ln());
                }
                for j in 0..q {
                    for k in (j + 1)..q {
                        let r = (g[j][k] / (g[j][j] * g[k][k]).max(1e-30).sqrt())
                            .clamp(-0.9999999, 0.9999999);
                        out.push(r.atanh());
                    }
                }
            } else {
                out.extend_from_slice(slice);
            }
            off += np;
        }
        out
    };
    let (theta_out, v_theta) = if has_logchol && n_theta > 0 {
        let th_s = to_stata_theta(&theta_hat);
        let mut jac = vec![vec![0.0_f64; n_theta]; n_theta];
        let h_step = 1e-6;
        for j in 0..n_theta {
            let step = h_step * theta_hat[j].abs().max(1.0);
            let mut tp = theta_hat.clone();
            let mut tm = theta_hat.clone();
            tp[j] += step;
            tm[j] -= step;
            let fp = to_stata_theta(&tp);
            let fm = to_stata_theta(&tm);
            for i in 0..n_theta {
                jac[i][j] = (fp[i] - fm[i]) / (2.0 * step);
            }
        }
        let jv = mat_mul(&jac, &v_theta);
        let mut clean = mat_mul(&jv, &mat_t(&jac));
        for i in 0..n_theta {
            if !clean[i][i].is_finite() || clean[i][i] < 0.0 {
                clean[i][i] = 0.0;
            }
        }
        (th_s, clean)
    } else {
        (theta_hat.clone(), v_theta)
    };
    let theta_hat = theta_out;

    let se_beta: Vec<f64> = (0..p).map(|j| v_beta[j][j].max(0.0).sqrt()).collect();
    let se_theta: Vec<f64> = (0..n_theta).map(|j| v_theta[j][j].max(0.0).sqrt()).collect();

    // Wald chi2 test of slope coefficients (excluding _cons)
    let slope_p = opts.indepvars.len();
    let (chi2, df_m, p_m) = if slope_p > 0 {
        let mut vb_s = vec![vec![0.0_f64; slope_p]; slope_p];
        for i in 0..slope_p {
            for j in 0..slope_p {
                vb_s[i][j] = v_beta[i][j];
            }
        }
        let b_s = &beta[..slope_p];
        if let Ok(inv) = safe_invert(&vb_s) {
            let tmp = mat_vec(&inv, b_s);
            let stat: f64 = b_s.iter().zip(tmp.iter()).map(|(a, b)| a * b).sum();
            let pv = chi2_sf(stat.max(0.0), slope_p as f64);
            (stat.max(0.0), slope_p, pv)
        } else {
            (f64::NAN, slope_p, f64::NAN)
        }
    } else {
        (0.0, 0, f64::NAN)
    };

    // Generalized Cochran Q_res under fixed effects
    let (q_res, df_res, p_q_res, i2_q, h2_q, s2_typical) = compute_multilevel_q(y, v, x, p);

    // Higgins-Thompson I2_HT is only defined for random-intercepts models
    let has_random_slopes = levels.iter().any(|l| l.dim() > 1 || !l.has_cons);
    let mut tau2_levels = Vec::with_capacity(levels.len());
    for (lvl, g) in levels.iter().zip(g_mats.iter()) {
        let intercept_col = if lvl.has_cons && !g.is_empty() {
            g.len() - 1
        } else {
            0
        };
        tau2_levels.push(if !g.is_empty() {
            g[intercept_col][intercept_col].max(0.0)
        } else {
            0.0
        });
    }
    let tau2_total: f64 = tau2_levels.iter().sum();
    let (h2_ht_total, i2_ht_total, i2_ht_levels) = if has_random_slopes {
        (f64::NAN, f64::NAN, vec![f64::NAN; levels.len()])
    } else {
        let denom = tau2_total + s2_typical;
        let h2 = if s2_typical > 0.0 {
            denom / s2_typical
        } else {
            1.0
        };
        let i2 = if denom > 0.0 {
            100.0 * tau2_total / denom
        } else {
            0.0
        };
        let lvls: Vec<f64> = tau2_levels
            .iter()
            .map(|&t| if denom > 0.0 { 100.0 * t / denom } else { 0.0 })
            .collect();
        (h2, i2, lvls)
    };

    // Compute BLUPs and comparative/diagnostic SEs per level
    let (reffects, reses_comp, reses_diag) =
        compute_blups(&clusters, &levels, &g_mats, &beta, &v_beta, p);

    // Build full e(b), e(V), stripes
    let tot_p = p + n_theta;
    let mut full_b = beta.clone();
    full_b.extend_from_slice(&theta_hat);
    let mut full_v = vec![vec![0.0_f64; tot_p]; tot_p];
    for i in 0..p {
        for j in 0..p {
            full_v[i][j] = v_beta[i][j];
        }
    }
    for i in 0..n_theta {
        for j in 0..n_theta {
            full_v[p + i][p + j] = v_theta[i][j];
        }
    }
    let mut full_eqs = Vec::with_capacity(tot_p);
    let mut full_names = Vec::with_capacity(tot_p);
    for iv in &opts.indepvars {
        full_eqs.push(opts.depvar.clone());
        full_names.push(iv.clone());
    }
    if opts.has_cons {
        full_eqs.push(opts.depvar.clone());
        full_names.push("_cons".to_string());
    }
    for (li, lvl) in levels.iter().enumerate() {
        for (eq, nm) in lvl.param_stripes(li + 1) {
            full_eqs.push(eq);
            full_names.push(nm);
        }
    }

    Ok(MetaMeResult {
        is_multilevel: opts.is_multilevel,
        reml: opts.reml,
        depvar: opts.depvar.clone(),
        indepvars: opts.indepvars.clone(),
        has_cons: opts.has_cons,
        n_obs,
        p,
        ll,
        beta,
        v_beta,
        se_beta,
        theta: theta_hat,
        v_theta,
        se_theta,
        levels,
        g_mats,
        chi2,
        df_m,
        p_m,
        q_res,
        df_res,
        p_q_res,
        i2_q,
        h2_q,
        has_random_slopes,
        i2_ht_total,
        h2_ht_total,
        i2_ht_levels,
        s2_typical,
        tau2_total,
        converged,
        sample_mask: opts.sample_mask.clone(),
        y: y.to_vec(),
        v: v.to_vec(),
        x: x.to_vec(),
        obs_indices,
        reffects,
        reses_comp,
        reses_diag,
        full_b,
        full_v,
        full_eqs,
        full_names,
    })
}

fn compute_multilevel_q(
    y: &[f64],
    v: &[f64],
    x: &[Vec<f64>],
    p: usize,
) -> (f64, usize, f64, f64, f64, f64) {
    let n = y.len();
    let df = n.saturating_sub(p);
    let mut xtwx = vec![vec![0.0_f64; p]; p];
    let mut xtwy = vec![0.0_f64; p];
    let mut sum_w = 0.0_f64;
    let mut sum_w2 = 0.0_f64;
    for i in 0..n {
        let w = 1.0 / v[i];
        sum_w += w;
        sum_w2 += w * w;
        for a in 0..p {
            xtwy[a] += x[i][a] * w * y[i];
            for b in 0..p {
                xtwx[a][b] += x[i][a] * w * x[i][b];
            }
        }
    }
    let q_res = if p > 0 {
        if let Some(l) = cholesky(&xtwx) {
            let b_fe = cholesky_solve(&l, &xtwy);
            let mut q = 0.0_f64;
            for i in 0..n {
                let mut xb = 0.0;
                for a in 0..p {
                    xb += x[i][a] * b_fe[a];
                }
                let r = y[i] - xb;
                q += r * r / v[i];
            }
            q
        } else {
            f64::NAN
        }
    } else {
        y.iter().zip(v.iter()).map(|(yi, vi)| yi * yi / vi).sum()
    };
    let p_q = if q_res.is_finite() && df > 0 {
        chi2_sf(q_res.max(0.0), df as f64)
    } else {
        f64::NAN
    };
    let h2_q = if q_res.is_finite() && df > 0 {
        (q_res / (df as f64)).max(1.0)
    } else {
        1.0
    };
    let i2_q = if q_res.is_finite() && q_res > 0.0 && df > 0 {
        (100.0 * (q_res - df as f64) / q_res).max(0.0)
    } else {
        0.0
    };
    // Generalized Higgins-Thompson typical within-study variance s^2 = (n - p) / tr(P_W)
    let tr_pw = if p > 0 {
        if let Some(l) = cholesky(&xtwx) {
            let inv = cholesky_inv(&l);
            let mut tr_hat = 0.0_f64;
            for i in 0..n {
                let w = 1.0 / v[i];
                let mut qf = 0.0;
                for a in 0..p {
                    for b in 0..p {
                        qf += x[i][a] * inv[a][b] * x[i][b];
                    }
                }
                tr_hat += w * w * qf;
            }
            sum_w - tr_hat
        } else {
            sum_w - sum_w2 / sum_w.max(1e-12)
        }
    } else {
        sum_w
    };
    let s2_typical = if tr_pw > 1e-12 && df > 0 {
        (df as f64) / tr_pw
    } else {
        0.0
    };
    (q_res, df, p_q, i2_q, h2_q, s2_typical)
}

fn compute_blups(
    clusters: &[ClusterData],
    levels: &[ReLevelSpec],
    g_mats: &[Vec<Vec<f64>>],
    beta: &[f64],
    v_beta: &[Vec<f64>],
    p: usize,
) -> (Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>) {
    let mut reffects: Vec<Vec<Vec<f64>>> = levels
        .iter()
        .map(|l| vec![vec![0.0_f64; l.dim()]; l.n_groups])
        .collect();
    let mut reses_comp: Vec<Vec<Vec<f64>>> = levels
        .iter()
        .map(|l| vec![vec![0.0_f64; l.dim()]; l.n_groups])
        .collect();
    let mut reses_diag: Vec<Vec<Vec<f64>>> = levels
        .iter()
        .map(|l| vec![vec![0.0_f64; l.dim()]; l.n_groups])
        .collect();

    for c in clusters {
        let m = c.y.len();
        let vc = cluster_v_mat(c, g_mats);
        let Some(lchol) = cholesky(&vc) else {
            continue;
        };
        let vi = cholesky_inv(&lchol);
        let mut r = vec![0.0_f64; m];
        for i in 0..m {
            let mut xb = 0.0;
            for a in 0..p {
                xb += c.x[i][a] * beta[a];
            }
            r[i] = c.y[i] - xb;
        }
        let vir = mat_vec(&vi, &r);
        let vi_x = if p > 0 {
            mat_mul(&vi, &c.x)
        } else {
            vec![vec![]; m]
        };
        // P_c = V_c^{-1} - V_c^{-1} X_c V_beta X_c' V_c^{-1}
        let mut p_c = vi.clone();
        if p > 0 {
            let tmp = mat_mul(&vi_x, v_beta);
            let corr = mat_mul(&tmp, &mat_t(&vi_x));
            for i in 0..m {
                for j in 0..m {
                    p_c[i][j] -= corr[i][j];
                }
            }
        }

        for (l, blocks) in c.level_blocks.iter().enumerate() {
            let g = &g_mats[l];
            let q = g.len();
            if q == 0 {
                continue;
            }
            for (gid, lrows, zrows) in blocks {
                // Build G Z' (q × m)
                let mut gzt = vec![vec![0.0_f64; m]; q];
                for (li, &mr) in lrows.iter().enumerate() {
                    let zr = &zrows[li];
                    for j in 0..q {
                        let mut s = 0.0;
                        for k in 0..q {
                            s += g[j][k] * zr[k];
                        }
                        gzt[j][mr] = s;
                    }
                }
                let u_hat = mat_vec(&gzt, &vir);
                let gzt_t = mat_t(&gzt);
                let cov_diag = mat_mul(&mat_mul(&gzt, &p_c), &gzt_t);
                reffects[l][*gid] = u_hat;
                for j in 0..q {
                    let dvar = cov_diag[j][j].max(0.0);
                    let cvar = (g[j][j] - dvar).max(0.0);
                    reses_diag[l][*gid][j] = dvar.sqrt();
                    reses_comp[l][*gid][j] = cvar.sqrt();
                }
            }
        }
    }
    (reffects, reses_comp, reses_diag)
}
