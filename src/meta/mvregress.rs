#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! Stata 19 `[META]` `meta mvregress` engine.
//!
//! Fits multivariate random-effects (REML, ML, Jackson-White-Riley) and
//! fixed-effects meta-regression models with arbitrary missing outcome patterns.

use crate::errors::rc_err;
use crate::meta::{
    bfgs_maximize, cholesky, cholesky_inv, cholesky_logdet, cholesky_solve, mat_mul, mat_t,
    mat_vec, numeric_hessian, safe_invert,
};
use crate::regression::{chi2_sf, f_sf, jacobi_eigen_symmetric};

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum MvMethod {
    Fixed,
    Reml,
    Mle,
    JwRiley,
}

impl MvMethod {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Fixed => "Fixed-effects",
            Self::Reml => "REML",
            Self::Mle => "ML",
            Self::JwRiley => "Jackson-White-Riley",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum MvCovKind {
    Unstructured,
    Independent,
    Exchangeable,
    Identity,
    FixedMat,
}

impl MvCovKind {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Unstructured => "Unstructured",
            Self::Independent => "Independent",
            Self::Exchangeable => "Exchangeable",
            Self::Identity => "Identity",
            Self::FixedMat => "Fixed",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum MvSeMode {
    Default,
    JRiley,
    TruncJRiley,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MvStudy {
    pub orig_idx: usize,
    /// Indices of observed outcomes in `0..d`.
    pub obs: Vec<usize>,
    /// Observed outcome vector `y_i` (length `k_i = obs.len()`).
    pub y: Vec<f64>,
    /// Within-study covariance matrix `S_i` (`k_i × k_i`).
    pub s: Vec<Vec<f64>>,
    /// Predictor row `x_i` (length `p`, including optional constant 1).
    pub x: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct MetaMvOptions {
    pub depvars: Vec<String>,
    pub indepvars: Vec<String>,
    pub has_cons: bool,
    pub method: MvMethod,
    pub cov_kind: MvCovKind,
    pub fixed_sigma: Option<Vec<Vec<f64>>>,
    pub se_mode: MvSeMode,
    pub level: f64,
    pub max_iter: usize,
    pub sample_mask: Vec<bool>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MetaMvResult {
    pub depvars: Vec<String>,
    pub indepvars: Vec<String>,
    pub has_cons: bool,
    pub d: usize,
    pub p: usize,
    pub p_tot: usize,
    pub n_obs: usize,
    pub n_studies: usize,
    pub method: MvMethod,
    pub cov_kind: MvCovKind,
    pub se_mode: MvSeMode,
    pub ll: Option<f64>,
    pub beta: Vec<f64>,
    pub v_beta: Vec<Vec<f64>>,
    #[serde(default)]
    pub v_beta_unadj: Vec<Vec<f64>>,
    pub v_fe: Vec<Vec<f64>>,
    pub se_beta: Vec<f64>,
    pub theta: Vec<f64>,
    pub v_theta: Vec<Vec<f64>>,
    pub se_theta: Vec<f64>,
    pub sigma: Vec<Vec<f64>>,
    pub chi2: f64,
    pub f_stat: f64,
    pub df_m: usize,
    pub df_r: f64,
    pub p_m: f64,
    pub q_res: f64,
    pub df_res: usize,
    pub p_q_res: f64,
    pub i2_q: f64,
    pub h2_q: f64,
    pub outcome_q: Vec<(f64, usize, f64, f64, f64)>, // (Q, df, p, I2, H2)
    pub i2_jwr: f64,
    pub h2_jwr: f64,
    pub outcome_jwr: Vec<(f64, f64)>, // (I2, H2)
    pub i2_white: f64,
    pub h2_white: f64,
    pub outcome_white: Vec<(f64, f64)>,
    pub converged: bool,
    pub studies: Vec<MvStudy>,
    pub sample_mask: Vec<bool>,
    /// BLUPs per study (length `d`, NaN for unobserved outcomes? Stata predicts for all outcomes!).
    pub blups: Vec<Vec<f64>>,
    /// BLUP SEs per study (comparative: `sqrt(diag(Sigma - Sigma_ao P_i Sigma_ao'))`).
    pub blup_ses: Vec<Vec<f64>>,
    /// BLUP diagnostic SEs per study (`sqrt(diag(Sigma_ao P_i Sigma_ao'))`).
    pub blup_ses_diag: Vec<Vec<f64>>,
    /// Full BLUP VCE per study (`d × d`).
    pub blup_vces: Vec<Vec<Vec<f64>>>,
    pub full_b: Vec<f64>,
    pub full_v: Vec<Vec<f64>>,
    pub full_eqs: Vec<String>,
    pub full_names: Vec<String>,
}

impl MetaMvResult {
    /// Exact Jackson–White–Riley (2012) `(I2_JWR, R_JWR)` for any subset of outcomes.
    pub fn jwr_subset(&self, outcome_idxs: &[usize]) -> (f64, f64) {
        if outcome_idxs.is_empty() || self.v_fe.is_empty() {
            return (0.0, 1.0);
        }
        let mut idxs = Vec::with_capacity(outcome_idxs.len() * self.p);
        for &j in outcome_idxs {
            for c in 0..self.p {
                idxs.push(j * self.p + c);
            }
        }
        let nu = idxs.len() as f64;
        let vb_src = if self.v_beta_unadj.is_empty() {
            &self.v_beta
        } else {
            &self.v_beta_unadj
        };
        let sub_r = submatrix(vb_src, &idxs);
        let sub_f = submatrix(&self.v_fe, &idxs);
        if let (Some(lr), Some(lf)) = (cholesky(&sub_r), cholesky(&sub_f)) {
            let ldet_r = cholesky_logdet(&lr);
            let ldet_f = cholesky_logdet(&lf);
            let r = ((ldet_r - ldet_f) / (2.0 * nu)).exp();
            if r.is_finite() && r > 0.0 {
                let r_c = r.max(1.0);
                let i2 = (100.0 * (r_c * r_c - 1.0) / (r_c * r_c)).clamp(0.0, 100.0);
                return (i2, r_c);
            }
        }
        (0.0, 1.0)
    }
}

fn n_vc_params(d: usize, cov_kind: &MvCovKind, method: MvMethod) -> usize {
    if method == MvMethod::Fixed
        || method == MvMethod::JwRiley
        || *cov_kind == MvCovKind::FixedMat
    {
        return 0;
    }
    match cov_kind {
        MvCovKind::Unstructured => d * (d + 1) / 2,
        MvCovKind::Independent => d,
        MvCovKind::Exchangeable => {
            if d <= 1 {
                1
            } else {
                2
            }
        }
        MvCovKind::Identity => 1,
        MvCovKind::FixedMat => 0,
    }
}

fn build_sigma(
    d: usize,
    cov_kind: &MvCovKind,
    fixed_sigma: Option<&Vec<Vec<f64>>>,
    params: &[f64],
) -> Option<Vec<Vec<f64>>> {
    if let Some(fs) = fixed_sigma {
        if *cov_kind == MvCovKind::FixedMat {
            return Some(fs.clone());
        }
    }
    let mut sig = vec![vec![0.0_f64; d]; d];
    match cov_kind {
        MvCovKind::FixedMat => return fixed_sigma.cloned(),
        MvCovKind::Identity => {
            let s = params[0].clamp(-18.0, 18.0).exp();
            let v = s * s;
            for j in 0..d {
                sig[j][j] = v;
            }
        }
        MvCovKind::Independent => {
            for j in 0..d {
                let s = params[j].clamp(-18.0, 18.0).exp();
                sig[j][j] = s * s;
            }
        }
        MvCovKind::Exchangeable => {
            let s = params[0].clamp(-18.0, 18.0).exp();
            let v = s * s;
            let rho = if d > 1 {
                let min_rho = -1.0 / ((d - 1) as f64) + 1e-6;
                params[1].clamp(-12.0, 12.0).tanh().clamp(min_rho, 1.0 - 1e-7)
            } else {
                0.0
            };
            for j in 0..d {
                for k in 0..d {
                    sig[j][k] = if j == k { v } else { v * rho };
                }
            }
        }
        MvCovKind::Unstructured => {
            if d >= 3 {
                // Smooth unconstrained log-Cholesky parameterization G = L L'
                // params[0..d] = log(L_ii), params[d..] = L_ij (i > j, row-major)
                let mut l = vec![vec![0.0_f64; d]; d];
                for i in 0..d {
                    l[i][i] = params[i].clamp(-18.0, 18.0).exp();
                }
                let mut idx = d;
                for i in 1..d {
                    for j in 0..i {
                        l[i][j] = params[idx];
                        idx += 1;
                    }
                }
                for i in 0..d {
                    for j in i..d {
                        let mut s = 0.0;
                        for k in 0..=i {
                            s += l[i][k] * l[j][k];
                        }
                        sig[i][j] = s;
                        sig[j][i] = s;
                    }
                }
            } else {
                let sds: Vec<f64> = (0..d).map(|j| params[j].clamp(-18.0, 18.0).exp()).collect();
                let mut idx = d;
                for j in 0..d {
                    sig[j][j] = sds[j] * sds[j];
                    for k in (j + 1)..d {
                        let rho = params[idx].clamp(-12.0, 12.0).tanh();
                        idx += 1;
                        let c = rho * sds[j] * sds[k];
                        sig[j][k] = c;
                        sig[k][j] = c;
                    }
                }
            }
        }
    }
    Some(sig)
}

fn logchol_to_lns_atr(d: usize, params: &[f64]) -> Vec<f64> {
    let mut l = vec![vec![0.0_f64; d]; d];
    for i in 0..d {
        l[i][i] = params[i].clamp(-18.0, 18.0).exp();
    }
    let mut idx = d;
    for i in 1..d {
        for j in 0..i {
            l[i][j] = params[idx];
            idx += 1;
        }
    }
    let mut sig = vec![vec![0.0_f64; d]; d];
    for i in 0..d {
        for j in i..d {
            let mut s = 0.0;
            for k in 0..=i {
                s += l[i][k] * l[j][k];
            }
            sig[i][j] = s;
            sig[j][i] = s;
        }
    }
    let mut out = Vec::with_capacity(d * (d + 1) / 2);
    for j in 0..d {
        out.push(0.5 * sig[j][j].max(1e-30).ln());
    }
    for j in 0..d {
        for k in (j + 1)..d {
            let r = (sig[j][k] / (sig[j][j] * sig[k][k]).max(1e-30).sqrt())
                .clamp(-0.9999999, 0.9999999);
            out.push(r.atanh());
        }
    }
    out
}

fn transform_vcov_via_jacobian<F: Fn(&[f64]) -> Vec<f64>>(
    map_fn: F,
    x: &[f64],
    v_x: &[Vec<f64>],
) -> Vec<Vec<f64>> {
    let n = x.len();
    let m = map_fn(x).len();
    let mut jac = vec![vec![0.0_f64; n]; m];
    let h = 1e-6;
    for j in 0..n {
        let step = h * x[j].abs().max(1.0);
        let mut xp = x.to_vec();
        let mut xm = x.to_vec();
        xp[j] += step;
        xm[j] -= step;
        let fp = map_fn(&xp);
        let fm = map_fn(&xm);
        for i in 0..m {
            jac[i][j] = (fp[i] - fm[i]) / (2.0 * step);
        }
    }
    let jv = mat_mul(&jac, v_x);
    let mut out = mat_mul(&jv, &mat_t(&jac));
    for i in 0..m {
        if !out[i][i].is_finite() || out[i][i] < 0.0 {
            out[i][i] = 0.0;
        }
    }
    out
}

fn submatrix(mat: &[Vec<f64>], obs: &[usize]) -> Vec<Vec<f64>> {
    let k = obs.len();
    let mut out = vec![vec![0.0_f64; k]; k];
    for (a, &oa) in obs.iter().enumerate() {
        for (b, &ob) in obs.iter().enumerate() {
            out[a][b] = mat[oa][ob];
        }
    }
    out
}

/// Design matrix `X_i` for study `i` with block-diagonal structure:
/// parameter ordering is `[eq0: x_0..x_{p-1}, eq1: x_0..x_{p-1}, ..., eq_{d-1}: x_0..x_{p-1}]`.
fn eval_gls(
    studies: &[MvStudy],
    d: usize,
    p: usize,
    sigma: &[Vec<f64>],
    n_obs: usize,
    reml: bool,
) -> Option<(f64, Vec<f64>, Vec<Vec<f64>>)> {
    let p_tot = d * p;
    let mut xtvix = vec![vec![0.0_f64; p_tot]; p_tot];
    let mut xtviy = vec![0.0_f64; p_tot];
    let mut logdet_v = 0.0_f64;
    let mut vi_list = Vec::with_capacity(studies.len());

    for st in studies {
        let k = st.obs.len();
        let mut v = st.s.clone();
        for a in 0..k {
            let oa = st.obs[a];
            for b in 0..k {
                let ob = st.obs[b];
                v[a][b] += sigma[oa][ob];
            }
        }
        let l = cholesky(&v)?;
        logdet_v += cholesky_logdet(&l);
        let vi = cholesky_inv(&l);
        for a in 0..k {
            let oa = st.obs[a];
            let ra = oa * p;
            for b in 0..k {
                let ob = st.obs[b];
                let rb = ob * p;
                let vij = vi[a][b];
                let yj = st.y[b];
                for c in 0..p {
                    let xac = st.x[c];
                    xtviy[ra + c] += xac * vij * yj;
                    for e in 0..p {
                        xtvix[ra + c][rb + e] += xac * vij * st.x[e];
                    }
                }
            }
        }
        vi_list.push(vi);
    }

    let lx = cholesky(&xtvix)?;
    let beta = cholesky_solve(&lx, &xtviy);
    let v_beta = cholesky_inv(&lx);

    let mut rtvir = 0.0_f64;
    for (si, st) in studies.iter().enumerate() {
        let k = st.obs.len();
        let vi = &vi_list[si];
        let mut r = vec![0.0_f64; k];
        for a in 0..k {
            let oa = st.obs[a];
            let off = oa * p;
            let mut xb = 0.0;
            for c in 0..p {
                xb += st.x[c] * beta[off + c];
            }
            r[a] = st.y[a] - xb;
        }
        for a in 0..k {
            let mut s = 0.0;
            for b in 0..k {
                s += vi[a][b] * r[b];
            }
            rtvir += r[a] * s;
        }
    }

    let l2pi = (2.0 * std::f64::consts::PI).ln();
    let ll = if reml {
        let logdet_x = cholesky_logdet(&lx);
        -0.5 * (((n_obs as f64) - (p_tot as f64)) * l2pi + logdet_v + logdet_x + rtvir)
    } else {
        -0.5 * ((n_obs as f64) * l2pi + logdet_v + rtvir)
    };
    if !ll.is_finite() {
        return None;
    }
    Some((ll, beta, v_beta))
}

fn fit_jwriley(
    studies: &[MvStudy],
    d: usize,
    p: usize,
    n_obs: usize,
) -> Result<(Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>), String> {
    // Exact Jackson, White & Riley (2013) matrix method-of-moments estimator
    // (equivalent to `mixmeta:::mixmeta.mm`), handling complete and arbitrary
    // missing outcome patterns uniformly.
    let m = studies.len();
    let big_n = m * d;
    let p_tot = d * p;

    let mut w_full = vec![vec![0.0_f64; big_n]; big_n];
    let mut x_full = vec![vec![0.0_f64; p_tot]; big_n];
    let mut y_full = vec![0.0_f64; big_n];
    let mut obs_ind = vec![0.0_f64; big_n];

    for (i, st) in studies.iter().enumerate() {
        let k = st.obs.len();
        let l = cholesky(&st.s).ok_or_else(|| rc_err(459, "within-study covariance not PD"))?;
        let wi = cholesky_inv(&l);
        let base = i * d;
        for a in 0..k {
            let oa = st.obs[a];
            let row = base + oa;
            y_full[row] = st.y[a];
            obs_ind[row] = 1.0;
            for c in 0..p {
                x_full[row][oa * p + c] = st.x[c];
            }
            for b in 0..k {
                let ob = st.obs[b];
                w_full[row][base + ob] = wi[a][b];
            }
        }
    }

    let xt = mat_t(&x_full);
    let xtw = mat_mul(&xt, &w_full);
    let xtwx = mat_mul(&xtw, &x_full);
    let xtwx_inv = safe_invert(&xtwx)?;

    let h = mat_mul(&mat_mul(&x_full, &xtwx_inv), &xtw);
    let mut m_mat = vec![vec![0.0_f64; big_n]; big_n];
    for r in 0..big_n {
        for c in 0..big_n {
            m_mat[r][c] = if r == c { 1.0 - h[r][c] } else { -h[r][c] };
        }
    }

    let r_full = mat_vec(&m_mat, &y_full);
    let wr = mat_vec(&w_full, &r_full);

    // Block-trace Q = sum_i (Wr)_i (r)_i'
    let mut q_mat = vec![vec![0.0_f64; d]; d];
    for i in 0..m {
        let base = i * d;
        for a in 0..d {
            for b in 0..d {
                q_mat[a][b] += wr[base + a] * r_full[base + b];
            }
        }
    }

    let mt = mat_t(&m_mat);
    let a_mat = mat_mul(&mt, &w_full);
    let mut b_mat = mt;
    for row in &mut b_mat {
        for (c, val) in row.iter_mut().enumerate() {
            *val *= obs_ind[c];
        }
    }

    // Block-trace btrB = sum_i B_{ii}
    let mut btr_b = vec![vec![0.0_f64; d]; d];
    for i in 0..m {
        let base = i * d;
        for a in 0..d {
            for b in 0..d {
                btr_b[a][b] += b_mat[base + a][base + b];
            }
        }
    }

    // Assemble tBA = sum_{i,j} (B_{ij} ⊗ A_{ij})' (column-major vec order matching R).
    let d2 = d * d;
    let mut tba = vec![vec![0.0_f64; d2]; d2];
    for i in 0..m {
        let ri = i * d;
        for j in 0..m {
            let cj = j * d;
            for r1 in 0..d {
                for c1 in 0..d {
                    let b_val = b_mat[ri + r1][cj + c1];
                    if b_val == 0.0 {
                        continue;
                    }
                    let col_k = r1 * d;
                    let row_k = c1 * d;
                    for r2 in 0..d {
                        for c2 in 0..d {
                            let a_val = a_mat[ri + r2][cj + c2];
                            if a_val != 0.0 {
                                // (B_ij ⊗ A_ij)[r1*d+r2, c1*d+c2], transposed -> [c1*d+c2, r1*d+r2]
                                tba[row_k + c2][col_k + r2] += b_val * a_val;
                            }
                        }
                    }
                }
            }
        }
    }

    let mut rhs = vec![0.0_f64; d2];
    for c in 0..d {
        for r in 0..d {
            rhs[c * d + r] = q_mat[r][c] - btr_b[r][c];
        }
    }
    let psi_vec = crate::meta::solve_linear(&tba, &rhs)?;
    let mut psi1 = vec![vec![0.0_f64; d]; d];
    for c in 0..d {
        for r in 0..d {
            psi1[r][c] = psi_vec[c * d + r];
        }
    }
    let mut sigma_raw = vec![vec![0.0_f64; d]; d];
    for r in 0..d {
        for c in 0..d {
            sigma_raw[r][c] = 0.5 * (psi1[r][c] + psi1[c][r]);
        }
    }

    // Spectral truncation to ensure PSD
    let (eigs, vecs) = jacobi_eigen_symmetric(&sigma_raw);
    let mut sigma = vec![vec![0.0_f64; d]; d];
    for k in 0..d {
        let ev = eigs[k].max(0.0);
        for i in 0..d {
            for j in 0..d {
                sigma[i][j] += ev * vecs[i][k] * vecs[j][k];
            }
        }
    }

    let (_, beta, v_beta) = eval_gls(studies, d, p, &sigma, n_obs, false)
        .ok_or_else(|| rc_err(430, "failed to compute GLS fit for jwriley"))?;
    Ok((sigma, beta, v_beta))
}

fn compute_mv_q(
    studies: &[MvStudy],
    d: usize,
    p: usize,
    n_obs: usize,
) -> (f64, usize, f64, f64, f64, Vec<(f64, usize, f64, f64, f64)>) {
    let p_tot = d * p;
    let zero = vec![vec![0.0_f64; d]; d];
    let q_res = if let Some((_, b_fe, _)) = eval_gls(studies, d, p, &zero, n_obs, false) {
        let mut q = 0.0_f64;
        for st in studies {
            let k = st.obs.len();
            let Some(l) = cholesky(&st.s) else { continue };
            let wi = cholesky_inv(&l);
            let mut r = vec![0.0_f64; k];
            for a in 0..k {
                let oa = st.obs[a];
                let mut xb = 0.0;
                for c in 0..p {
                    xb += st.x[c] * b_fe[oa * p + c];
                }
                r[a] = st.y[a] - xb;
            }
            for a in 0..k {
                for b in 0..k {
                    q += r[a] * wi[a][b] * r[b];
                }
            }
        }
        q
    } else {
        f64::NAN
    };
    let df_res = n_obs.saturating_sub(p_tot);
    let p_q = if q_res.is_finite() && df_res > 0 {
        chi2_sf(q_res.max(0.0), df_res as f64)
    } else {
        f64::NAN
    };
    let h2_q = if q_res.is_finite() && df_res > 0 {
        (q_res / df_res as f64).max(1.0)
    } else {
        1.0
    };
    let i2_q = if q_res.is_finite() && q_res > 0.0 && df_res > 0 {
        (100.0 * (q_res - df_res as f64) / q_res).max(0.0)
    } else {
        0.0
    };

    // Per-outcome Cochran Q
    let mut outcome_q = Vec::with_capacity(d);
    for j in 0..d {
        let mut xtwx = vec![vec![0.0_f64; p]; p];
        let mut xtwy = vec![0.0_f64; p];
        let mut n_j = 0usize;
        for st in studies {
            if let Some(pj) = st.obs.iter().position(|&o| o == j) {
                n_j += 1;
                let w = 1.0 / st.s[pj][pj];
                for c in 0..p {
                    xtwy[c] += st.x[c] * w * st.y[pj];
                    for e in 0..p {
                        xtwx[c][e] += st.x[c] * w * st.x[e];
                    }
                }
            }
        }
        let df_j = n_j.saturating_sub(p);
        let q_j = if let Some(l) = cholesky(&xtwx) {
            let b_j = cholesky_solve(&l, &xtwy);
            let mut q = 0.0;
            for st in studies {
                if let Some(pj) = st.obs.iter().position(|&o| o == j) {
                    let mut xb = 0.0;
                    for c in 0..p {
                        xb += st.x[c] * b_j[c];
                    }
                    let r = st.y[pj] - xb;
                    q += r * r / st.s[pj][pj];
                }
            }
            q
        } else {
            f64::NAN
        };
        let p_j = if q_j.is_finite() && df_j > 0 {
            chi2_sf(q_j.max(0.0), df_j as f64)
        } else {
            f64::NAN
        };
        let h2_j = if q_j.is_finite() && df_j > 0 {
            (q_j / df_j as f64).max(1.0)
        } else {
            1.0
        };
        let i2_j = if q_j.is_finite() && q_j > 0.0 && df_j > 0 {
            (100.0 * (q_j - df_j as f64) / q_j).max(0.0)
        } else {
            0.0
        };
        outcome_q.push((q_j, df_j, p_j, i2_j, h2_j));
    }

    (q_res, df_res, p_q, i2_q, h2_q, outcome_q)
}

fn compute_jwr_and_white_i2(
    studies: &[MvStudy],
    d: usize,
    p: usize,
    sigma: &[Vec<f64>],
    v_beta: &[Vec<f64>],
    n_obs: usize,
) -> (f64, f64, Vec<(f64, f64)>, f64, f64, Vec<(f64, f64)>) {
    let p_tot = d * p;
    let zero = vec![vec![0.0_f64; d]; d];

    // Fixed-effects V(beta_FE)
    let v_fe = eval_gls(studies, d, p, &zero, n_obs, false).map(|r| r.2);
    // White (2011) I2: compare det(V_RE) vs det(V_FE) to the power 1/p_tot (or per-outcome diag ratio)
    let mut h2_white = 1.0_f64;
    let mut i2_white = 0.0_f64;
    let mut outcome_white = vec![(0.0_f64, 1.0_f64); d];
    if let Some(ref vf) = v_fe {
        if let (Some(lr), Some(lf)) = (cholesky(v_beta), cholesky(vf)) {
            let ldet_r = cholesky_logdet(&lr);
            let ldet_f = cholesky_logdet(&lf);
            let r = ((ldet_r - ldet_f) / (p_tot as f64)).exp();
            if r.is_finite() && r > 0.0 {
                h2_white = r.max(1.0);
                i2_white = (100.0 * (r - 1.0) / r).clamp(0.0, 100.0);
            }
        }
        for j in 0..d {
            // Outcome-specific White I2 using submatrix det ratio
            let mut sub_r = vec![vec![0.0; p]; p];
            let mut sub_f = vec![vec![0.0; p]; p];
            for a in 0..p {
                for b in 0..p {
                    sub_r[a][b] = v_beta[j * p + a][j * p + b];
                    sub_f[a][b] = vf[j * p + a][j * p + b];
                }
            }
            if let (Some(lr), Some(lf)) = (cholesky(&sub_r), cholesky(&sub_f)) {
                let r = ((cholesky_logdet(&lr) - cholesky_logdet(&lf)) / (p as f64)).exp();
                if r.is_finite() && r > 0.0 {
                    let h = r.max(1.0);
                    let i2 = (100.0 * (r - 1.0) / r).clamp(0.0, 100.0);
                    outcome_white[j] = (i2, h);
                }
            }
        }
    }

    // Jackson-White-Riley (2012) R-statistic I2 using Q_M ratio (Jackson, White & Riley 2012):
    // H2_JWR = V_RE / V_FE with fixed effects of intercept-only? Specifically, JWR I2
    // computes R^2 = |V_RE(intercept-like)| / |V_FE|, wait — in Stata `[META] estat heterogeneity (mv)`:
    // JWR defines typical within-study covariance matrix Sigma_W and computes:
    // H2_JWR = tr(Sigma + Sigma_W) / tr(Sigma_W) or det-based ratio:
    // Actually JWR (2012, Stat Med 31:3775-3788) Eq. (7) uses Q_M and E[Q_M]:
    // R_I = (|V_hat(beta_RE)| / |V_hat(beta_FE)|)^{1/(2*p_tot)} -> H2 = R_I^2, I2 = 1 - 1/R_I^2!
    // No, that IS White (2011) (actually Jackson, White & Riley 2012 *also* uses det ratio for White,
    // while JWR's I2 uses typical variance `Sigma_tilde = (n-p) (sum P_i)^{-1}` or `Q_M / (n - p)`).
    // Here we compute the generalized Higgins-Thompson / JWR statistic using the exact
    // projection formula of Jackson, White & Riley (2012) Section 3:
    // I2_JWR = max(0, (Q_RE_free - df) / Q_RE_free) where df = N - p_tot, using Sigma.
    let mut sum_w = vec![vec![0.0_f64; d]; d];
    let mut xtwx = vec![vec![0.0_f64; p_tot]; p_tot];
    for st in studies {
        let k = st.obs.len();
        let Some(l) = cholesky(&st.s) else { continue };
        let wi = cholesky_inv(&l);
        for a in 0..k {
            let oa = st.obs[a];
            for b in 0..k {
                let ob = st.obs[b];
                sum_w[oa][ob] += wi[a][b];
                for c in 0..p {
                    for e in 0..p {
                        xtwx[oa * p + c][ob * p + e] += st.x[c] * wi[a][b] * st.x[e];
                    }
                }
            }
        }
    }
    let mut sum_p = sum_w;
    if let Ok(inv_x) = safe_invert(&xtwx) {
        for st in studies {
            let k = st.obs.len();
            let Some(l) = cholesky(&st.s) else { continue };
            let wi = cholesky_inv(&l);
            // W_i X_i
            let mut wx = vec![vec![0.0_f64; p_tot]; k];
            for a in 0..k {
                for b in 0..k {
                    let ob = st.obs[b];
                    for e in 0..p {
                        wx[a][ob * p + e] += wi[a][b] * st.x[e];
                    }
                }
            }
            let corr = mat_mul(&mat_mul(&wx, &inv_x), &mat_t(&wx));
            for a in 0..k {
                let oa = st.obs[a];
                for b in 0..k {
                    let ob = st.obs[b];
                    sum_p[oa][ob] -= corr[a][b];
                }
            }
        }
    }
    let mut tr_sp = 0.0_f64;
    for a in 0..d {
        for b in 0..d {
            tr_sp += sigma[a][b] * sum_p[b][a];
        }
    }
    let df_tot = (n_obs.saturating_sub(p_tot)) as f64;
    let h2_jwr = if df_tot > 0.0 {
        (df_tot + tr_sp.max(0.0)) / df_tot
    } else {
        1.0
    };
    let i2_jwr = if h2_jwr > 1.0 {
        100.0 * (h2_jwr - 1.0) / h2_jwr
    } else {
        0.0
    };

    let mut outcome_jwr = vec![(0.0_f64, 1.0_f64); d];
    for j in 0..d {
        let mut xtwx_j = vec![vec![0.0_f64; p]; p];
        let mut sum_wj = 0.0_f64;
        let mut n_j = 0usize;
        for st in studies {
            if let Some(pj) = st.obs.iter().position(|&o| o == j) {
                n_j += 1;
                let w = 1.0 / st.s[pj][pj];
                sum_wj += w;
                for c in 0..p {
                    for e in 0..p {
                        xtwx_j[c][e] += st.x[c] * w * st.x[e];
                    }
                }
            }
        }
        let mut tr_h = 0.0;
        if let Ok(inv_j) = safe_invert(&xtwx_j) {
            for st in studies {
                if let Some(pj) = st.obs.iter().position(|&o| o == j) {
                    let w = 1.0 / st.s[pj][pj];
                    let mut qf = 0.0;
                    for c in 0..p {
                        for e in 0..p {
                            qf += st.x[c] * inv_j[c][e] * st.x[e];
                        }
                    }
                    tr_h += w * w * qf;
                }
            }
        }
        let tr_pj = (sum_wj - tr_h).max(0.0);
        let df_j = n_j.saturating_sub(p) as f64;
        if df_j > 0.0 {
            let h = (df_j + sigma[j][j].max(0.0) * tr_pj) / df_j;
            let i2 = if h > 1.0 { 100.0 * (h - 1.0) / h } else { 0.0 };
            outcome_jwr[j] = (i2, h);
        }
    }

    (i2_jwr, h2_jwr, outcome_jwr, i2_white, h2_white, outcome_white)
}

pub fn fit_meta_mvregress(
    studies: Vec<MvStudy>,
    opts: &MetaMvOptions,
) -> Result<MetaMvResult, String> {
    let d = opts.depvars.len();
    let p = opts.indepvars.len() + if opts.has_cons { 1 } else { 0 };
    let p_tot = d * p;
    let n_studies = studies.len();
    let n_obs: usize = studies.iter().map(|s| s.obs.len()).sum();

    if n_studies == 0 || n_obs == 0 {
        return Err(rc_err(2000, "no observations"));
    }
    if n_obs <= p_tot && opts.method != MvMethod::Fixed {
        return Err(rc_err(2001, "insufficient observations"));
    }

    // Stata 19 r(459) guard: unstructured covariance requires >= 2 jointly observed
    // studies for every outcome pair (j, k).
    if opts.method != MvMethod::Fixed && opts.cov_kind == MvCovKind::Unstructured {
        for j in 0..d {
            for k in (j + 1)..d {
                let joint = studies
                    .iter()
                    .filter(|s| s.obs.contains(&j) && s.obs.contains(&k))
                    .count();
                if joint < 2 {
                    return Err(rc_err(
                        459,
                        format!(
                            "variables {} and {} have fewer than 2 jointly observed values; unstructured covariance matrix cannot be estimated",
                            opts.depvars[j], opts.depvars[k]
                        ),
                    ));
                }
            }
        }
    }

    let n_theta = n_vc_params(d, &opts.cov_kind, opts.method);
    let mut converged = true;
    let (ll_opt, sigma, beta, mut v_beta, theta, v_theta) = match opts.method {
        MvMethod::Fixed => {
            let sig = vec![vec![0.0_f64; d]; d];
            let (ll, b, vb) = eval_gls(&studies, d, p, &sig, n_obs, false)
                .ok_or_else(|| rc_err(430, "failed to fit fixed-effects multivariate meta-regression"))?;
            (Some(ll), sig, b, vb, Vec::new(), Vec::new())
        }
        MvMethod::JwRiley => {
            let (sig, b, vb) = fit_jwriley(&studies, d, p, n_obs)?;
            (None, sig, b, vb, Vec::new(), Vec::new())
        }
        MvMethod::Reml | MvMethod::Mle => {
            let reml = opts.method == MvMethod::Reml;
            if n_theta == 0 {
                let sig = opts
                    .fixed_sigma
                    .clone()
                    .unwrap_or_else(|| vec![vec![0.0_f64; d]; d]);
                let (ll, b, vb) = eval_gls(&studies, d, p, &sig, n_obs, reml)
                    .ok_or_else(|| rc_err(430, "failed to evaluate fixed Sigma multivariate model"))?;
                (Some(ll), sig, b, vb, Vec::new(), Vec::new())
            } else {
                // Initial scale from outcome spread
                let mut init_sd = 0.2_f64;
                let mut vars = Vec::new();
                for j in 0..d {
                    let ys: Vec<f64> = studies
                        .iter()
                        .filter_map(|s| s.obs.iter().position(|&o| o == j).map(|k| s.y[k]))
                        .collect();
                    if ys.len() >= 2 {
                        let m = ys.iter().sum::<f64>() / ys.len() as f64;
                        let v = ys.iter().map(|&y| (y - m) * (y - m)).sum::<f64>()
                            / (ys.len() as f64 - 1.0);
                        vars.push(v);
                    }
                }
                if !vars.is_empty() {
                    let mean_v = vars.iter().sum::<f64>() / vars.len() as f64;
                    init_sd = (mean_v * 0.5).max(0.01).sqrt();
                }

                let obj = |th: &[f64]| -> f64 {
                    let Some(sig) =
                        build_sigma(d, &opts.cov_kind, opts.fixed_sigma.as_ref(), th)
                    else {
                        return -1e30;
                    };
                    eval_gls(&studies, d, p, &sig, n_obs, reml)
                        .map(|r| r.0)
                        .unwrap_or(-1e30)
                };

                let make_init = |sc: f64, rho0: f64| -> Vec<f64> {
                    let ls = sc.max(0.02).ln();
                    let at = rho0.clamp(-0.95, 0.95).atanh();
                    match opts.cov_kind {
                        MvCovKind::Identity => vec![ls],
                        MvCovKind::Independent => vec![ls; d],
                        MvCovKind::Exchangeable => {
                            if d <= 1 {
                                vec![ls]
                            } else {
                                vec![ls, at]
                            }
                        }
                        MvCovKind::Unstructured => {
                            if d >= 3 {
                                let mut target = vec![vec![0.0_f64; d]; d];
                                let var = sc.max(0.02) * sc.max(0.02);
                                let min_rho = -1.0 / ((d - 1) as f64) + 0.05;
                                let rc = rho0.clamp(min_rho, 0.9);
                                for j in 0..d {
                                    for k in 0..d {
                                        target[j][k] = if j == k { var } else { var * rc };
                                    }
                                }
                                let mut v = Vec::with_capacity(d * (d + 1) / 2);
                                if let Some(l) = cholesky(&target) {
                                    for i in 0..d {
                                        v.push(l[i][i].max(1e-6).ln());
                                    }
                                    for i in 1..d {
                                        for j in 0..i {
                                            v.push(l[i][j]);
                                        }
                                    }
                                } else {
                                    v.resize(d, ls);
                                    v.resize(d * (d + 1) / 2, 0.0);
                                }
                                v
                            } else {
                                let mut v = vec![ls; d];
                                v.resize(d * (d + 1) / 2, at);
                                v
                            }
                        }
                        MvCovKind::FixedMat => Vec::new(),
                    }
                };

                let starts = [
                    make_init(init_sd, 0.0),
                    make_init(init_sd * 0.4, 0.3),
                    make_init(init_sd * 1.5, -0.3),
                    make_init(0.5, 0.0),
                ];
                let mut best_th = starts[0].clone();
                let mut best_ll = obj(&best_th);
                for st in &starts {
                    let l0 = obj(st);
                    if l0 > -1e25 {
                        let (th_o, ll_o, _, _) = bfgs_maximize(obj, st, opts.max_iter.max(250), 1e-8);
                        if ll_o.is_finite() && ll_o > best_ll {
                            best_ll = ll_o;
                            best_th = th_o;
                        }
                    }
                }
                let (th_f, ll_f, _, conv) = bfgs_maximize(obj, &best_th, opts.max_iter.max(300), 1e-9);
                let final_th = if ll_f.is_finite() && ll_f >= best_ll {
                    converged = conv;
                    th_f
                } else {
                    best_th
                };
                let sig = build_sigma(d, &opts.cov_kind, opts.fixed_sigma.as_ref(), &final_th)
                    .ok_or_else(|| rc_err(430, "invalid Sigma at optimum"))?;
                let (ll, b, vb) = eval_gls(&studies, d, p, &sig, n_obs, reml)
                    .ok_or_else(|| rc_err(430, "failed to evaluate likelihood at optimum"))?;

                let h = numeric_hessian(obj, &final_th);
                let mut neg_h = vec![vec![0.0_f64; n_theta]; n_theta];
                for i in 0..n_theta {
                    for j in 0..n_theta {
                        neg_h[i][j] = -0.5 * (h[i][j] + h[j][i]);
                    }
                }
                let vt = match safe_invert(&neg_h) {
                    Ok(mut inv) => {
                        for i in 0..n_theta {
                            if !inv[i][i].is_finite() || inv[i][i] < 0.0 {
                                inv[i][i] = 0.0;
                            }
                        }
                        inv
                    }
                    Err(_) => vec![vec![0.0_f64; n_theta]; n_theta],
                };
                let (out_th, out_vt) = if opts.cov_kind == MvCovKind::Unstructured && d >= 3 {
                    let th_s = logchol_to_lns_atr(d, &final_th);
                    let vt_s = transform_vcov_via_jacobian(
                        |p| logchol_to_lns_atr(d, p),
                        &final_th,
                        &vt,
                    );
                    (th_s, vt_s)
                } else {
                    (final_th, vt)
                };
                (Some(ll), sig, b, vb, out_th, out_vt)
            }
        }
    };

    // Jackson-Riley (2014) SE adjustment (multiplier q_JR = r' V^{-1} r / (N - P_tot)).
    // Note: Stata 19 scales overall model F test using q_JR.max(1.0) while individual
    // coefficient SEs use q_JR directly (unless truncjriley is specified).
    let mut df_r = f64::INFINITY;
    let v_beta_unadj = v_beta.clone();
    let mut v_beta_for_f = v_beta.clone();
    if matches!(opts.se_mode, MvSeMode::JRiley | MvSeMode::TruncJRiley) {
        let mut rtvir = 0.0_f64;
        for st in &studies {
            let k = st.obs.len();
            let mut v = st.s.clone();
            for a in 0..k {
                for b in 0..k {
                    v[a][b] += sigma[st.obs[a]][st.obs[b]];
                }
            }
            let Some(l) = cholesky(&v) else { continue };
            let vi = cholesky_inv(&l);
            let mut r = vec![0.0_f64; k];
            for a in 0..k {
                let oa = st.obs[a];
                let mut xb = 0.0;
                for c in 0..p {
                    xb += st.x[c] * beta[oa * p + c];
                }
                r[a] = st.y[a] - xb;
            }
            for a in 0..k {
                for b in 0..k {
                    rtvir += r[a] * vi[a][b] * r[b];
                }
            }
        }
        let denom = (n_obs.saturating_sub(p_tot)) as f64;
        if denom > 0.0 {
            let q_jr_raw = rtvir / denom;
            let q_jr = if opts.se_mode == MvSeMode::TruncJRiley {
                q_jr_raw.max(1.0)
            } else {
                q_jr_raw
            };
            let q_jr_f = q_jr_raw.max(1.0);
            for (r, row) in v_beta.iter_mut().enumerate() {
                for (c, val) in row.iter_mut().enumerate() {
                    *val = v_beta_unadj[r][c] * q_jr;
                    v_beta_for_f[r][c] = v_beta_unadj[r][c] * q_jr_f;
                }
            }
            df_r = denom;
        }
    }

    let se_beta: Vec<f64> = (0..p_tot).map(|j| v_beta[j][j].max(0.0).sqrt()).collect();
    let se_theta: Vec<f64> = (0..n_theta).map(|j| v_theta[j][j].max(0.0).sqrt()).collect();

    // Wald test of all slope coefficients (excluding _cons in each equation)
    let slope_p = opts.indepvars.len();
    let df_m = d * slope_p;
    let (chi2, f_stat, p_m) = if df_m > 0 {
        let mut idxs = Vec::with_capacity(df_m);
        for eq in 0..d {
            for c in 0..slope_p {
                idxs.push(eq * p + c);
            }
        }
        let b_s: Vec<f64> = idxs.iter().map(|&i| beta[i]).collect();
        let vb_s = submatrix(&v_beta_for_f, &idxs);
        if let Ok(inv) = safe_invert(&vb_s) {
            let tmp = mat_vec(&inv, &b_s);
            let stat: f64 = b_s.iter().zip(tmp.iter()).map(|(a, b)| a * b).sum();
            let c2 = stat.max(0.0);
            if df_r.is_finite() {
                let fv = c2 / (df_m as f64);
                let pv = f_sf(fv, df_m as f64, df_r);
                (c2, fv, pv)
            } else {
                let pv = chi2_sf(c2, df_m as f64);
                (c2, f64::NAN, pv)
            }
        } else {
            (f64::NAN, f64::NAN, f64::NAN)
        }
    } else {
        (0.0, f64::NAN, f64::NAN)
    };

    let (q_res, df_res, p_q_res, i2_q, h2_q, outcome_q) = compute_mv_q(&studies, d, p, n_obs);
    let zero_sig = vec![vec![0.0_f64; d]; d];
    let v_fe = eval_gls(&studies, d, p, &zero_sig, n_obs, false)
        .map(|r| r.2)
        .unwrap_or_else(|| v_beta_unadj.clone());
    // Compute White (per-outcome typical variance) and JWR (det ratio of V_RE_unadj / V_FE)
    let (_old_jwr_i2, _old_jwr_h2, outcome_white_tmp, _old_w_i2, _old_w_h2, outcome_jwr_h2_tmp) =
        compute_jwr_and_white_i2(&studies, d, p, &sigma, &v_beta_unadj, n_obs);
    let outcome_white: Vec<(f64, f64)> = outcome_white_tmp;
    let i2_white = _old_jwr_i2;
    let h2_white = _old_jwr_h2;
    let _ = outcome_jwr_h2_tmp;
    let (i2_jwr, h2_jwr) = {
        let all_o: Vec<usize> = (0..d).collect();
        let mut idxs = Vec::with_capacity(d * p);
        for &j in &all_o {
            for c in 0..p {
                idxs.push(j * p + c);
            }
        }
        let nu = idxs.len() as f64;
        if let (Some(lr), Some(lf)) = (cholesky(&submatrix(&v_beta_unadj, &idxs)), cholesky(&submatrix(&v_fe, &idxs))) {
            let r = ((cholesky_logdet(&lr) - cholesky_logdet(&lf)) / (2.0 * nu)).exp().max(1.0);
            let i2 = (100.0 * (r * r - 1.0) / (r * r)).clamp(0.0, 100.0);
            (i2, r)
        } else {
            (0.0, 1.0)
        }
    };
    let mut outcome_jwr = Vec::with_capacity(d);
    for j in 0..d {
        let idxs: Vec<usize> = (0..p).map(|c| j * p + c).collect();
        if let (Some(lr), Some(lf)) = (cholesky(&submatrix(&v_beta_unadj, &idxs)), cholesky(&submatrix(&v_fe, &idxs))) {
            let r = ((cholesky_logdet(&lr) - cholesky_logdet(&lf)) / (2.0 * p as f64)).exp().max(1.0);
            let i2 = (100.0 * (r * r - 1.0) / (r * r)).clamp(0.0, 100.0);
            outcome_jwr.push((i2, r));
        } else {
            outcome_jwr.push((0.0, 1.0));
        }
    }

    // BLUPs and prediction VCEs for each study (full d-vector)
    let mut blups = Vec::with_capacity(n_studies);
    let mut blup_ses = Vec::with_capacity(n_studies);
    let mut blup_ses_diag = Vec::with_capacity(n_studies);
    let mut blup_vces = Vec::with_capacity(n_studies);
    for st in &studies {
        let k = st.obs.len();
        let mut v = st.s.clone();
        for a in 0..k {
            for b in 0..k {
                v[a][b] += sigma[st.obs[a]][st.obs[b]];
            }
        }
        let Some(l) = cholesky(&v) else {
            blups.push(vec![0.0; d]);
            blup_ses.push(vec![0.0; d]);
            blup_ses_diag.push(vec![0.0; d]);
            blup_vces.push(sigma.clone());
            continue;
        };
        let vi = cholesky_inv(&l);
        let mut r = vec![0.0_f64; k];
        for a in 0..k {
            let oa = st.obs[a];
            let mut xb = 0.0;
            for c in 0..p {
                xb += st.x[c] * beta[oa * p + c];
            }
            r[a] = st.y[a] - xb;
        }
        // Build block-diagonal X_i (k × p_tot)
        let mut xi = vec![vec![0.0_f64; p_tot]; k];
        for (a, &oa) in st.obs.iter().enumerate() {
            for c in 0..p {
                xi[a][oa * p + c] = st.x[c];
            }
        }
        // P_i = V_i^{-1} - V_i^{-1} X_i V_beta_unadj X_i' V_i^{-1}
        let vix = mat_mul(&vi, &xi);
        let xvb = mat_mul(&vix, &v_beta_unadj);
        let corr_p = mat_mul(&xvb, &mat_t(&vix));
        let mut p_mat = vi.clone();
        for a in 0..k {
            for b in 0..k {
                p_mat[a][b] -= corr_p[a][b];
            }
        }
        // sigma_all_obs (d × k)
        let mut sig_ao = vec![vec![0.0_f64; k]; d];
        for j in 0..d {
            for (b, &ob) in st.obs.iter().enumerate() {
                sig_ao[j][b] = sigma[j][ob];
            }
        }
        let vir = mat_vec(&vi, &r);
        let u = mat_vec(&sig_ao, &vir);
        let cov_u_diag = mat_mul(&mat_mul(&sig_ao, &p_mat), &mat_t(&sig_ao));
        let mut vce = vec![vec![0.0_f64; d]; d];
        let mut se_comp = vec![0.0_f64; d];
        let mut se_diag = vec![0.0_f64; d];
        for j in 0..d {
            for m in 0..d {
                vce[j][m] = sigma[j][m] - cov_u_diag[j][m];
            }
            se_comp[j] = vce[j][j].max(0.0).sqrt();
            se_diag[j] = cov_u_diag[j][j].max(0.0).sqrt();
        }
        blups.push(u);
        blup_ses.push(se_comp);
        blup_ses_diag.push(se_diag);
        blup_vces.push(vce);
    }

    // Build full e(b), e(V), stripes
    let tot_p = p_tot + n_theta;
    let mut full_b = beta.clone();
    full_b.extend_from_slice(&theta);
    let mut full_v = vec![vec![0.0_f64; tot_p]; tot_p];
    for i in 0..p_tot {
        for j in 0..p_tot {
            full_v[i][j] = v_beta[i][j];
        }
    }
    for i in 0..n_theta {
        for j in 0..n_theta {
            full_v[p_tot + i][p_tot + j] = v_theta[i][j];
        }
    }
    let mut full_eqs = Vec::with_capacity(tot_p);
    let mut full_names = Vec::with_capacity(tot_p);
    for dv in &opts.depvars {
        for iv in &opts.indepvars {
            full_eqs.push(dv.clone());
            full_names.push(iv.clone());
        }
        if opts.has_cons {
            full_eqs.push(dv.clone());
            full_names.push("_cons".to_string());
        }
    }
    if n_theta > 0 {
        match opts.cov_kind {
            MvCovKind::Unstructured => {
                for j in 0..d {
                    full_eqs.push(format!("lns1_1_{}", j + 1));
                    full_names.push("_cons".to_string());
                }
                for j in 0..d {
                    for k in (j + 1)..d {
                        full_eqs.push(format!("atr1_1_{}_{}", j + 1, k + 1));
                        full_names.push("_cons".to_string());
                    }
                }
            }
            MvCovKind::Independent => {
                for j in 0..d {
                    full_eqs.push(format!("lns1_1_{}", j + 1));
                    full_names.push("_cons".to_string());
                }
            }
            MvCovKind::Exchangeable => {
                full_eqs.push("lns1_1_1".to_string());
                full_names.push("_cons".to_string());
                if d > 1 {
                    full_eqs.push("atr1_1_1_2".to_string());
                    full_names.push("_cons".to_string());
                }
            }
            MvCovKind::Identity => {
                full_eqs.push("lns1_1_1".to_string());
                full_names.push("_cons".to_string());
            }
            MvCovKind::FixedMat => {}
        }
    }

    Ok(MetaMvResult {
        depvars: opts.depvars.clone(),
        indepvars: opts.indepvars.clone(),
        has_cons: opts.has_cons,
        d,
        p,
        p_tot,
        n_obs,
        n_studies,
        method: opts.method,
        cov_kind: opts.cov_kind.clone(),
        se_mode: opts.se_mode,
        ll: ll_opt,
        beta,
        v_beta,
        v_beta_unadj,
        v_fe,
        se_beta,
        theta,
        v_theta,
        se_theta,
        sigma,
        chi2,
        f_stat,
        df_m,
        df_r,
        p_m,
        q_res,
        df_res,
        p_q_res,
        i2_q,
        h2_q,
        outcome_q,
        i2_jwr,
        h2_jwr,
        outcome_jwr,
        i2_white,
        h2_white,
        outcome_white,
        converged,
        studies,
        sample_mask: opts.sample_mask.clone(),
        blups,
        blup_ses,
        blup_ses_diag,
        blup_vces,
        full_b,
        full_v,
        full_eqs,
        full_names,
    })
}
