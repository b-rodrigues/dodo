use std::collections::{BTreeSet, HashMap, HashSet};

use crate::dataset::{Cell, Dataset};
use crate::errors::rc_err;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::regression::{
    chi2_sf, invert_matrix, normal_cdf, normal_inv_cdf, WeightKind,
};
use crate::sem::ssd::{extract_ssd_data, SsdData};
use crate::sem::{
    compute_svy_linearized_vce, CovStructureKind, MlmvPattern, ParamConstraint, SemFitResult,
    SemGroupData, SemGroupMatrices, SemMethod, SemModelSpec, SemParamKind, SemParamMeta, SemVce,
    SvySemDesign,
};

const LN_2PI: f64 = 1.8378770664093453;

/// Check if a variable name is latent under Stata's rule (`nocapslatent` / `latent()`).
fn is_latent_name(name: &str, ds_vars: &HashSet<String>, spec: &SemModelSpec) -> bool {
    if spec.latent_vars.iter().any(|l| l == name) {
        return true;
    }
    if ds_vars.contains(name) {
        return false;
    }
    if spec.nocapslatent {
        return false;
    }
    name.chars()
        .next()
        .map(|c| c.is_ascii_uppercase())
        .unwrap_or(false)
}

fn cell_f64(c: &Cell) -> Option<f64> {
    match c {
        Cell::Number(v) if v.is_finite() => Some(*v),
        _ => None,
    }
}

fn strip_e_prefix(s: &str) -> (&str, bool) {
    if let Some(rest) = s.strip_prefix("e.") {
        (rest, true)
    } else {
        (s, false)
    }
}

fn selector_matches(sel: &Option<String>, group_id: i64, group_idx: usize) -> bool {
    match sel {
        None => true,
        Some(s) => {
            let t = s.trim();
            if t.is_empty() {
                return true;
            }
            for tok in t.split_whitespace() {
                if let Ok(g) = tok.parse::<i64>() {
                    if g == group_id || g == (group_idx + 1) as i64 {
                        return true;
                    }
                }
            }
            false
        }
    }
}

/// Cholesky decomposition L L' = A for symmetric positive definite matrix A.
/// Returns None if not positive definite.
pub(crate) fn cholesky_spd(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if sum <= 1e-14 || !sum.is_finite() {
                    return None;
                }
                l[i][j] = sum.sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    Some(l)
}

/// Invert symmetric positive definite matrix A via Cholesky and return (A^{-1}, log|A|).
pub(crate) fn spd_inv_logdet(a: &[Vec<f64>]) -> Option<(Vec<Vec<f64>>, f64)> {
    let n = a.len();
    if n == 0 {
        return Some((Vec::new(), 0.0));
    }
    let l = cholesky_spd(a)?;
    let mut logdet = 0.0;
    for i in 0..n {
        logdet += 2.0 * l[i][i].ln();
    }
    // Invert lower triangular L
    let mut linv = vec![vec![0.0; n]; n];
    for i in 0..n {
        linv[i][i] = 1.0 / l[i][i];
        for j in 0..i {
            let mut sum = 0.0;
            for k in j..i {
                sum += l[i][k] * linv[k][j];
            }
            linv[i][j] = -sum / l[i][i];
        }
    }
    // A^{-1} = L^{-T} L^{-1}
    let mut inv = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = 0.0;
            for k in i..n {
                sum += linv[k][i] * linv[k][j];
            }
            inv[i][j] = sum;
            inv[j][i] = sum;
        }
    }
    Some((inv, logdet))
}

/// Compute trace(A * B) for square matrices of same size.
fn trace_prod(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    let n = a.len();
    let mut s = 0.0;
    for i in 0..n {
        for j in 0..n {
            s += a[i][j] * b[j][i];
        }
    }
    s
}

/// General dense matrix multiplication C = A * B.
pub(crate) fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let k = if m > 0 { a[0].len() } else { 0 };
    let n = if k > 0 && !b.is_empty() { b[0].len() } else { 0 };
    let mut c = vec![vec![0.0; n]; m];
    for i in 0..m {
        for p in 0..k {
            let aip = a[i][p];
            if aip == 0.0 {
                continue;
            }
            for j in 0..n {
                c[i][j] += aip * b[p][j];
            }
        }
    }
    c
}

/// Matrix transpose.
pub(crate) fn mat_t(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let n = if m > 0 { a[0].len() } else { 0 };
    let mut t = vec![vec![0.0; m]; n];
    for i in 0..m {
        for j in 0..n {
            t[j][i] = a[i][j];
        }
    }
    t
}

/// Compute Bentler-Weeks implied matrices and observed moments for one group.
pub(crate) fn eval_group_matrices(
    params: &[SemParamMeta],
    theta: &[f64],
    g: usize,
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
) -> Option<SemGroupMatrices> {
    let ne = n_oy + n_ly;
    let nx = n_ox + n_lx;
    let p_obs = n_oy + n_ox;

    let mut beta = vec![vec![0.0; ne]; ne];
    let mut gamma = vec![vec![0.0; nx]; ne];
    let mut psi = vec![vec![0.0; ne]; ne];
    let mut phi = vec![vec![0.0; nx]; nx];
    let mut alpha = vec![0.0; ne];
    let mut kappa = vec![0.0; nx];

    for (k, pm) in params.iter().enumerate() {
        if pm.group != g {
            continue;
        }
        let val = theta[k];
        match pm.kind {
            SemParamKind::MeasurementCoef | SemParamKind::StructuralCoef => {
                // Distinguish endogenous vs exogenous predictor by col_idx < ne vs >= ne
                if pm.col_idx < ne {
                    beta[pm.row_idx][pm.col_idx] = val;
                } else {
                    gamma[pm.row_idx][pm.col_idx - ne] = val;
                }
            }
            SemParamKind::MeasurementCons | SemParamKind::StructuralCons => {
                alpha[pm.row_idx] = val;
            }
            SemParamKind::ExogMean => {
                kappa[pm.row_idx] = val;
            }
            SemParamKind::MeasErrVar | SemParamKind::StructErrVar => {
                psi[pm.row_idx][pm.row_idx] = val;
            }
            SemParamKind::ExogVar => {
                phi[pm.row_idx][pm.row_idx] = val;
            }
            SemParamKind::MeasErrCov | SemParamKind::StructErrCov => {
                psi[pm.row_idx][pm.col_idx] = val;
                psi[pm.col_idx][pm.row_idx] = val;
            }
            SemParamKind::ExogCov => {
                phi[pm.row_idx][pm.col_idx] = val;
                phi[pm.col_idx][pm.row_idx] = val;
            }
        }
    }

    // H = (I - B)^{-1}
    let mut i_minus_b = vec![vec![0.0; ne]; ne];
    for i in 0..ne {
        for j in 0..ne {
            i_minus_b[i][j] = if i == j { 1.0 } else { 0.0 } - beta[i][j];
        }
    }
    let h = if ne > 0 {
        invert_matrix(&i_minus_b).ok()?
    } else {
        Vec::new()
    };

    // mu_Y = H (alpha + Gamma kappa)
    let mut rhs_mu = alpha.clone();
    for i in 0..ne {
        for j in 0..nx {
            rhs_mu[i] += gamma[i][j] * kappa[j];
        }
    }
    let mut mu_y = vec![0.0; ne];
    for i in 0..ne {
        for j in 0..ne {
            mu_y[i] += h[i][j] * rhs_mu[j];
        }
    }

    // Sigma_YY = H (Gamma Phi Gamma' + Psi) H'
    let gp = mat_mul(&gamma, &phi);
    let mut inner = mat_mul(&gp, &mat_t(&gamma));
    for i in 0..ne {
        for j in 0..ne {
            inner[i][j] += psi[i][j];
        }
    }
    let h_inner = mat_mul(&h, &inner);
    let sigma_yy = mat_mul(&h_inner, &mat_t(&h));

    // Sigma_YX = H Gamma Phi
    let sigma_yx = mat_mul(&h, &gp);

    // Extract observed (oy followed by ox)
    let mut mu = vec![0.0; p_obs];
    mu[..n_oy].copy_from_slice(&mu_y[..n_oy]);
    mu[n_oy..(n_ox + n_oy)].copy_from_slice(&kappa[..n_ox]);

    let mut sigma = vec![vec![0.0; p_obs]; p_obs];
    for i in 0..n_oy {
        for j in 0..n_oy {
            sigma[i][j] = sigma_yy[i][j];
        }
        for j in 0..n_ox {
            let v = sigma_yx[i][j];
            sigma[i][n_oy + j] = v;
            sigma[n_oy + j][i] = v;
        }
    }
    for i in 0..n_ox {
        for j in 0..n_ox {
            sigma[n_oy + i][n_oy + j] = phi[i][j];
        }
    }

    Some(SemGroupMatrices {
        beta,
        gamma,
        psi,
        phi,
        alpha,
        kappa,
        sigma,
        mu,
    })
}

/// Evaluate full Gaussian log-likelihood (summed over groups) for ML or MLMV.
fn eval_sem_ll(
    groups: &[SemGroupData],
    params: &[SemParamMeta],
    theta: &[f64],
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
    method: SemMethod,
    mean_structure: bool,
    adf_w_inv: Option<&[Vec<Vec<f64>>]>,
) -> Option<(f64, Vec<SemGroupMatrices>)> {
    let mut total_ll = 0.0;
    let mut mats = Vec::with_capacity(groups.len());

    for (g, gd) in groups.iter().enumerate() {
        let gm = eval_group_matrices(params, theta, g, n_oy, n_ly, n_ox, n_lx)?;
        let n_g = gd.w_sum;

        match method {
            SemMethod::Ml => {
                let p = gm.sigma.len();
                let (sinv, logdet) = spd_inv_logdet(&gm.sigma)?;
                let tr = trace_prod(&sinv, &gd.cov_ml);
                let mut quad = 0.0;
                if mean_structure && gd.has_means {
                    for i in 0..p {
                        let di = gd.means[i] - gm.mu[i];
                        for j in 0..p {
                            quad += di * sinv[i][j] * (gd.means[j] - gm.mu[j]);
                        }
                    }
                }
                let ll_g = -0.5 * n_g * (p as f64 * LN_2PI + logdet + tr + quad);
                if !ll_g.is_finite() {
                    return None;
                }
                total_ll += ll_g;
            }
            SemMethod::Mlmv => {
                // Verify full Sigma is SPD (keep latent/implied matrix well-behaved)
                let _ = cholesky_spd(&gm.sigma)?;
                let mut ll_g = 0.0;
                for pat in &gd.mlmv_patterns {
                    let pm = pat.obs_cols.len();
                    let mut sig_m = vec![vec![0.0; pm]; pm];
                    let mut mu_m = vec![0.0; pm];
                    for (a, &oa) in pat.obs_cols.iter().enumerate() {
                        mu_m[a] = gm.mu[oa];
                        for (b, &ob) in pat.obs_cols.iter().enumerate() {
                            sig_m[a][b] = gm.sigma[oa][ob];
                        }
                    }
                    let (sinv, logdet) = spd_inv_logdet(&sig_m)?;
                    let tr = trace_prod(&sinv, &pat.cov_ml);
                    let mut quad = 0.0;
                    for a in 0..pm {
                        let da = pat.means[a] - mu_m[a];
                        for b in 0..pm {
                            quad += da * sinv[a][b] * (pat.means[b] - mu_m[b]);
                        }
                    }
                    ll_g += -0.5 * pat.w_sum * (pm as f64 * LN_2PI + logdet + tr + quad);
                }
                if !ll_g.is_finite() {
                    return None;
                }
                total_ll += ll_g;
            }
            SemMethod::Adf => {
                // Maximize -0.5 * N_g * (s - sigma)' W^{-1} (s - sigma)
                let _ = cholesky_spd(&gm.sigma)?;
                let winv = &adf_w_inv?[g];
                let p = gm.sigma.len();
                let mut diff = Vec::with_capacity(p * (p + 1) / 2 + if mean_structure { p } else { 0 });
                for i in 0..p {
                    for j in 0..=i {
                        diff.push(gd.cov_ml[i][j] - gm.sigma[i][j]);
                    }
                }
                if mean_structure && gd.has_means {
                    for i in 0..p {
                        diff.push(gd.means[i] - gm.mu[i]);
                    }
                }
                let mut f_g = 0.0;
                for i in 0..diff.len() {
                    let mut row_s = 0.0;
                    for j in 0..diff.len() {
                        row_s += winv[i][j] * diff[j];
                    }
                    f_g += diff[i] * row_s;
                }
                total_ll += -0.5 * n_g * f_g;
            }
        }
        mats.push(gm);
    }

    Some((total_ll, mats))
}

/// Compute saturated and baseline (independence) log-likelihoods for ML.
fn compute_sat_and_base_ll_ml(
    groups: &[SemGroupData],
    n_oy: usize,
    n_ox: usize,
    mean_structure: bool,
) -> (f64, f64, usize, usize) {
    let p = n_oy + n_ox;
    let mut ll_s = 0.0;
    let mut ll_b = 0.0;
    let mut df_s = 0usize;
    let mut df_b = 0usize;

    for gd in groups {
        let n_g = gd.w_sum;
        // Saturated: Sigma_s = cov_ml, mu_s = means
        if let Some((_, ld_s)) = spd_inv_logdet(&gd.cov_ml) {
            ll_s += -0.5 * n_g * (p as f64 * LN_2PI + ld_s + p as f64);
        }
        df_s += p * (p + 1) / 2 + if mean_structure { p } else { 0 };

        // Baseline: endogenous vars uncorrelated with each other and with exogenous;
        // exogenous vars freely covary among themselves.
        let mut sig_b = vec![vec![0.0; p]; p];
        for i in 0..n_oy {
            sig_b[i][i] = gd.cov_ml[i][i].max(1e-12);
        }
        for i in 0..n_ox {
            for j in 0..n_ox {
                sig_b[n_oy + i][n_oy + j] = gd.cov_ml[n_oy + i][n_oy + j];
            }
        }
        if let Some((sinv_b, ld_b)) = spd_inv_logdet(&sig_b) {
            let tr_b = trace_prod(&sinv_b, &gd.cov_ml);
            ll_b += -0.5 * n_g * (p as f64 * LN_2PI + ld_b + tr_b);
        }
        df_b += n_oy + n_ox * (n_ox + 1) / 2 + if mean_structure { p } else { 0 };
    }

    (ll_s, ll_b, df_s, df_b)
}

/// EM saturated covariance & mean estimation for MLMV.
fn em_saturated_mlmv(gd: &SemGroupData, p: usize, baseline_oy: Option<usize>) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    // Initialize mu and sigma from marginal observed means/variances
    let mut mu = vec![0.0; p];
    let mut sigma = vec![vec![0.0; p]; p];
    let mut cnt = vec![0.0; p];
    let mut sum_sq = vec![0.0; p];
    for pat in &gd.mlmv_patterns {
        for (a, &oa) in pat.obs_cols.iter().enumerate() {
            mu[oa] += pat.w_sum * pat.means[a];
            cnt[oa] += pat.w_sum;
        }
    }
    for j in 0..p {
        if cnt[j] > 0.0 {
            mu[j] /= cnt[j];
        }
    }
    for pat in &gd.mlmv_patterns {
        for (a, &oa) in pat.obs_cols.iter().enumerate() {
            let da = pat.means[a] - mu[oa];
            sum_sq[oa] += pat.w_sum * (pat.cov_ml[a][a] + da * da);
        }
    }
    for j in 0..p {
        let v = if cnt[j] > 0.0 { (sum_sq[j] / cnt[j]).max(1e-6) } else { 1.0 };
        sigma[j][j] = v;
    }

    let n_total = gd.w_sum;
    for _iter in 0..200 {
        let old_mu = mu.clone();
        let old_sig = sigma.clone();
        let mut t1 = vec![0.0; p];
        let mut t2 = vec![vec![0.0; p]; p];

        for pat in &gd.mlmv_patterns {
            let obs = &pat.obs_cols;
            let miss: Vec<usize> = (0..p).filter(|c| !obs.contains(c)).collect();
            let pm = obs.len();
            let mut s_oo = vec![vec![0.0; pm]; pm];
            for (a, &oa) in obs.iter().enumerate() {
                for (b, &ob) in obs.iter().enumerate() {
                    s_oo[a][b] = sigma[oa][ob];
                }
            }
            let Some((s_oo_inv, _)) = spd_inv_logdet(&s_oo) else {
                break;
            };
            let qm = miss.len();
            let mut b_mo = vec![vec![0.0; pm]; qm];
            let mut s_mm_cond = vec![vec![0.0; qm]; qm];
            if qm > 0 {
                let mut s_mo = vec![vec![0.0; pm]; qm];
                for (r, &mr) in miss.iter().enumerate() {
                    for (c, &oc) in obs.iter().enumerate() {
                        s_mo[r][c] = sigma[mr][oc];
                    }
                }
                b_mo = mat_mul(&s_mo, &s_oo_inv);
                let bt = mat_mul(&b_mo, &mat_t(&s_mo));
                for (r, &mr) in miss.iter().enumerate() {
                    for (c, &mc) in miss.iter().enumerate() {
                        s_mm_cond[r][c] = sigma[mr][mc] - bt[r][c];
                    }
                }
            }

            // Aggregate sufficient stats over all rows in this pattern
            for (ri, raw) in pat.raw_rows.iter().enumerate() {
                let w = pat.row_weights[ri];
                let mut z = vec![0.0; p];
                for (a, &oa) in obs.iter().enumerate() {
                    z[oa] = raw[a];
                }
                for (r, &mr) in miss.iter().enumerate() {
                    let mut val = mu[mr];
                    for (c, &oc) in obs.iter().enumerate() {
                        val += b_mo[r][c] * (z[oc] - mu[oc]);
                    }
                    z[mr] = val;
                }
                for j in 0..p {
                    t1[j] += w * z[j];
                    for k in 0..p {
                        t2[j][k] += w * z[j] * z[k];
                    }
                }
                for (r, &mr) in miss.iter().enumerate() {
                    for (c, &mc) in miss.iter().enumerate() {
                        t2[mr][mc] += w * s_mm_cond[r][c];
                    }
                }
            }
        }

        for j in 0..p {
            mu[j] = t1[j] / n_total;
        }
        for j in 0..p {
            for k in 0..p {
                sigma[j][k] = (t2[j][k] / n_total) - mu[j] * mu[k];
            }
            if sigma[j][j] < 1e-8 {
                sigma[j][j] = 1e-8;
            }
        }
        if let Some(n_oy) = baseline_oy {
            for i in 0..n_oy {
                for j in 0..p {
                    if i != j {
                        sigma[i][j] = 0.0;
                        sigma[j][i] = 0.0;
                    }
                }
            }
        }

        let mut max_d = 0.0f64;
        for j in 0..p {
            max_d = max_d.max((mu[j] - old_mu[j]).abs());
            for k in 0..p {
                max_d = max_d.max((sigma[j][k] - old_sig[j][k]).abs());
            }
        }
        if max_d < 1e-8 {
            break;
        }
    }

    // Evaluate MLMV log-likelihood at converged (mu, sigma)
    let mut ll = 0.0;
    for pat in &gd.mlmv_patterns {
        let pm = pat.obs_cols.len();
        let mut s_m = vec![vec![0.0; pm]; pm];
        let mut m_m = vec![0.0; pm];
        for (a, &oa) in pat.obs_cols.iter().enumerate() {
            m_m[a] = mu[oa];
            for (b, &ob) in pat.obs_cols.iter().enumerate() {
                s_m[a][b] = sigma[oa][ob];
            }
        }
        if let Some((sinv, ld)) = spd_inv_logdet(&s_m) {
            let tr = trace_prod(&sinv, &pat.cov_ml);
            let mut quad = 0.0;
            for a in 0..pm {
                let da = pat.means[a] - m_m[a];
                for b in 0..pm {
                    quad += da * sinv[a][b] * (pat.means[b] - m_m[b]);
                }
            }
            ll += -0.5 * pat.w_sum * (pm as f64 * LN_2PI + ld + tr + quad);
        }
    }
    (ll, mu, sigma)
}

/// Compute Browne (1984) ADF asymptotic covariance matrix W of vech(S) [+ mu].
fn compute_adf_weight_matrix(gd: &SemGroupData, mean_structure: bool) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let p = gd.cov_ml.len();
    let nv = p * (p + 1) / 2;
    let dim = nv + if mean_structure { p } else { 0 };
    let mut pairs = Vec::with_capacity(nv);
    for i in 0..p {
        for j in 0..=i {
            pairs.push((i, j));
        }
    }

    let n = gd.w_sum;
    let mut w = vec![vec![0.0; dim]; dim];
    for (ri, row) in gd.raw_rows.iter().enumerate() {
        let wt = gd.row_weights[ri];
        let d: Vec<f64> = (0..p).map(|j| row[j] - gd.means[j]).collect();
        let mut u = Vec::with_capacity(dim);
        for &(a, b) in &pairs {
            u.push(d[a] * d[b] - gd.cov_ml[a][b]);
        }
        if mean_structure {
            for j in 0..p {
                u.push(d[j]);
            }
        }
        for i in 0..dim {
            for j in 0..=i {
                w[i][j] += wt * u[i] * u[j];
            }
        }
    }
    for i in 0..dim {
        for j in 0..=i {
            w[i][j] /= n;
            w[j][i] = w[i][j];
        }
    }
    let winv = invert_matrix(&w).unwrap_or_else(|_| {
        let mut wr = w.clone();
        for i in 0..dim {
            wr[i][i] += 1e-6 * wr[i][i].abs().max(1.0);
        }
        invert_matrix(&wr).unwrap_or_else(|_| {
            let mut id = vec![vec![0.0; dim]; dim];
            for i in 0..dim {
                id[i][i] = 1.0;
            }
            id
        })
    });
    (w, winv)
}

/// Finite-difference gradient of f(free) using central differences.
fn fd_grad<F: Fn(&[f64]) -> Option<f64>>(f: &F, x: &[f64], f0: f64) -> Vec<f64> {
    let n = x.len();
    let mut g = vec![0.0; n];
    let mut xp = x.to_vec();
    let mut xm = x.to_vec();
    for i in 0..n {
        let h = 1e-6 * x[i].abs().max(1.0);
        xp[i] = x[i] + h;
        xm[i] = x[i] - h;
        match (f(&xp), f(&xm)) {
            (Some(fp), Some(fm)) => g[i] = (fp - fm) / (2.0 * h),
            (Some(fp), None) => g[i] = (fp - f0) / h,
            (None, Some(fm)) => g[i] = (f0 - fm) / h,
            (None, None) => g[i] = 0.0,
        }
        xp[i] = x[i];
        xm[i] = x[i];
    }
    g
}

/// Finite-difference negative Hessian (-d^2 f / dx^2) via central differences.
fn fd_neg_hess<F: Fn(&[f64]) -> Option<f64>>(f: &F, x: &[f64]) -> Vec<Vec<f64>> {
    let n = x.len();
    let mut hmat = vec![vec![0.0; n]; n];
    let f0 = match f(x) {
        Some(v) => v,
        None => return hmat,
    };
    let steps: Vec<f64> = (0..n).map(|i| 1e-4 * x[i].abs().max(1.0)).collect();
    let mut xp = x.to_vec();
    for i in 0..n {
        let hi = steps[i];
        xp[i] = x[i] + hi;
        let fp = f(&xp);
        xp[i] = x[i] - hi;
        let fm = f(&xp);
        xp[i] = x[i];
        if let (Some(fp), Some(fm)) = (fp, fm) {
            hmat[i][i] = -(fp - 2.0 * f0 + fm) / (hi * hi);
        }
        for j in (i + 1)..n {
            let hj = steps[j];
            xp[i] = x[i] + hi;
            xp[j] = x[j] + hj;
            let fpp = f(&xp);
            xp[j] = x[j] - hj;
            let fpm = f(&xp);
            xp[i] = x[i] - hi;
            let fmm = f(&xp);
            xp[j] = x[j] + hj;
            let fmp = f(&xp);
            xp[i] = x[i];
            xp[j] = x[j];
            if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) = (fpp, fpm, fmp, fmm) {
                let d2 = -(fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                hmat[i][j] = d2;
                hmat[j][i] = d2;
            }
        }
    }
    hmat
}

/// Maximize a smooth log-likelihood using L-BFGS / BFGS with backtracking Armijo line search,
/// followed by damped Newton-Raphson polishing if dimension is modest.
pub(crate) fn maximize_bfgs<F: Fn(&[f64]) -> Option<f64>>(
    f: &F,
    x0: &[f64],
    max_iter: usize,
    tol: f64,
) -> (Vec<f64>, f64, usize, bool) {
    maximize_bfgs_with_polish(f, x0, max_iter, tol, 25)
}

/// Maximize a smooth log-likelihood using BFGS with configurable damped Newton polish steps.
pub(crate) fn maximize_bfgs_with_polish<F: Fn(&[f64]) -> Option<f64>>(
    f: &F,
    x0: &[f64],
    max_iter: usize,
    tol: f64,
    max_polish: usize,
) -> (Vec<f64>, f64, usize, bool) {
    let n = x0.len();
    let mut x = x0.to_vec();
    if n == 0 {
        let fx = f(&x).unwrap_or(f64::NAN);
        return (x, fx, 0, true);
    }
    let mut fx = match f(&x) {
        Some(v) => v,
        None => return (x, f64::NEG_INFINITY, 0, false),
    };
    let mut g = fd_grad(f, &x, fx);
    // Inverse negative Hessian approximation H (initialized to scaled identity)
    let mut h_inv = vec![vec![0.0; n]; n];
    let gnorm0 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
    let init_scale = if gnorm0 > 1e-6 { (1.0 / gnorm0).clamp(1e-4, 1.0) } else { 1.0 };
    for i in 0..n {
        h_inv[i][i] = init_scale;
    }

    let mut converged = false;
    let mut iters = 0;

    for it in 0..max_iter {
        iters = it + 1;
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < tol * (1.0 + fx.abs()).min(1e3) {
            converged = true;
            break;
        }
        // Search direction d = H * g (ascent)
        let mut d = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                d[i] += h_inv[i][j] * g[j];
            }
        }
        let mut dg: f64 = d.iter().zip(g.iter()).map(|(a, b)| a * b).sum();
        if dg <= 0.0 || !dg.is_finite() {
            // Reset H to scaled identity
            for i in 0..n {
                for j in 0..n {
                    h_inv[i][j] = if i == j { init_scale } else { 0.0 };
                }
            }
            d = g.iter().map(|&v| v * init_scale).collect();
            dg = d.iter().zip(g.iter()).map(|(a, b)| a * b).sum();
        }
        // Cap step length
        let dmax = d.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        let mut step = if dmax > 5.0 { 5.0 / dmax } else { 1.0 };
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..40 {
            for i in 0..n {
                x_new[i] = x[i] + step * d[i];
            }
            if let Some(fn_val) = f(&x_new) {
                if fn_val.is_finite() && fn_val >= fx + 1e-4 * step * dg {
                    f_new = fn_val;
                    accepted = true;
                    break;
                }
                if fn_val.is_finite() && fn_val > fx && step < 1e-3 {
                    f_new = fn_val;
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if !accepted {
            // Try plain steepest ascent as fallback
            let mut s2 = 1e-2 / gnorm.max(1.0);
            for _ in 0..30 {
                for i in 0..n {
                    x_new[i] = x[i] + s2 * g[i];
                }
                if let Some(fn_val) = f(&x_new) {
                    if fn_val.is_finite() && fn_val > fx {
                        f_new = fn_val;
                        accepted = true;
                        break;
                    }
                }
                s2 *= 0.5;
            }
        }
        if !accepted {
            converged = gnorm < 1e-2;
            break;
        }

        let df = (f_new - fx).abs();
        let g_new = fd_grad(f, &x_new, f_new);
        let s: Vec<f64> = (0..n).map(|i| x_new[i] - x[i]).collect();
        let y: Vec<f64> = (0..n).map(|i| g[i] - g_new[i]).collect(); // -Δg for maximization
        let sy: f64 = s.iter().zip(y.iter()).map(|(a, b)| a * b).sum();
        if sy > 1e-12 * s.iter().map(|v| v * v).sum::<f64>().sqrt() * y.iter().map(|v| v * v).sum::<f64>().sqrt() {
            // BFGS inverse Hessian update: H = (I - rho s y') H (I - rho y s') + rho s s'
            let rho = 1.0 / sy;
            let mut hy = vec![0.0; n];
            for i in 0..n {
                for j in 0..n {
                    hy[i] += h_inv[i][j] * y[j];
                }
            }
            let yhy: f64 = y.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            let c1 = (1.0 + rho * yhy) * rho;
            for i in 0..n {
                for j in 0..n {
                    h_inv[i][j] += c1 * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
        let max_dx = s.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        x = x_new;
        fx = f_new;
        g = g_new;
        if df < 1e-9 * (1.0 + fx.abs()) && max_dx < 1e-7 * (1.0 + x.iter().map(|v| v.abs()).fold(0.0f64, f64::max)) {
            converged = true;
            break;
        }
    }

    // Polish with up to `max_polish` damped Newton steps when dimension <= 60
    if n <= 60 && max_polish > 0 {
        for _ in 0..max_polish {
            let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if gnorm < 1e-5 {
                converged = true;
                break;
            }
            let h = fd_neg_hess(f, &x);
            // Diagonal scaling so ill-conditioned quadratics (e.g. age, age^2) invert cleanly
            let d_scale: Vec<f64> = (0..n)
                .map(|i| 1.0 / h[i][i].abs().sqrt().max(1e-12))
                .collect();
            let mut hs = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in 0..n {
                    hs[i][j] = h[i][j] * d_scale[i] * d_scale[j];
                }
            }
            // Ensure positive definite damping in scaled space
            let mut step_d = None;
            let mut damp = 0.0;
            for _attempt in 0..8 {
                let mut hd = hs.clone();
                if damp > 0.0 {
                    for i in 0..n {
                        hd[i][i] += damp * hd[i][i].abs().max(1.0);
                    }
                }
                if let Some((hinv_s, _)) = spd_inv_logdet(&hd) {
                    let gs: Vec<f64> = (0..n).map(|i| d_scale[i] * g[i]).collect();
                    let mut d = vec![0.0; n];
                    for i in 0..n {
                        let mut s = 0.0;
                        for j in 0..n {
                            s += hinv_s[i][j] * gs[j];
                        }
                        d[i] = d_scale[i] * s;
                    }
                    step_d = Some(d);
                    break;
                }
                damp = if damp == 0.0 { 1e-9 } else { damp * 10.0 };
            }
            let Some(d) = step_d else {
                break;
            };
            let mut alpha = 1.0;
            let mut improved = false;
            let mut x_new = x.clone();
            let mut f_new = fx;
            for _ in 0..20 {
                for i in 0..n {
                    x_new[i] = x[i] + alpha * d[i];
                }
                if let Some(fn_val) = f(&x_new) {
                    if fn_val.is_finite() && fn_val > fx {
                        f_new = fn_val;
                        improved = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !improved {
                if gnorm < 1e-3 {
                    converged = true;
                }
                break;
            }
            let df = (f_new - fx).abs();
            x = x_new;
            fx = f_new;
            g = fd_grad(f, &x, fx);
            iters += 1;
            if df < 1e-10 * (1.0 + fx.abs()) {
                converged = true;
                break;
            }
        }
    }

    (x, fx, iters, converged)
}

/// Build constraint reparameterization theta = T * free + c from:
/// - fixed params (`is_fixed`)
/// - equality groups (same `cns_label`)
/// - extra linear equations from `constraint define` (optional)
fn build_reparam(
    params: &[SemParamMeta],
    init_vals: &[f64],
    extra_cns: &[(Vec<f64>, f64)],
) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>, Vec<Vec<f64>>) {
    let fixed_flags: Vec<(bool, Option<f64>, Option<String>)> = params
        .iter()
        .map(|pm| (pm.is_fixed, pm.fixed_val, pm.cns_label.clone()))
        .collect();
    build_reparam_from_extra(params.len(), &fixed_flags, init_vals, extra_cns)
}

pub(crate) fn build_reparam_from_extra(
    m: usize,
    fixed_flags: &[(bool, Option<f64>, Option<String>)],
    init_vals: &[f64],
    extra_cns: &[(Vec<f64>, f64)],
) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>, Vec<Vec<f64>>) {
    // Union-find for named equality constraints
    let mut parent: Vec<usize> = (0..m).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    let mut label_rep: HashMap<String, usize> = HashMap::new();
    let mut fixed_map: HashMap<usize, f64> = HashMap::new();

    for (i, (is_fixed, fixed_val, cns_label)) in fixed_flags.iter().enumerate() {
        if *is_fixed {
            if let Some(fv) = *fixed_val {
                fixed_map.insert(i, fv);
            }
        }
        if let Some(ref lbl) = cns_label {
            if let Some(&rep) = label_rep.get(lbl) {
                let ra = find(&mut parent, rep);
                let rb = find(&mut parent, i);
                if ra != rb {
                    parent[rb] = ra;
                    if let Some(&fv) = fixed_map.get(&rb) {
                        fixed_map.entry(ra).or_insert(fv);
                    }
                }
            } else {
                label_rep.insert(lbl.clone(), i);
            }
        }
    }
    // Propagate fixed values across equality groups
    for i in 0..m {
        if let Some(&fv) = fixed_map.get(&i) {
            let r = find(&mut parent, i);
            fixed_map.entry(r).or_insert(fv);
        }
    }

    let mut cns_rows: Vec<Vec<f64>> = Vec::new();
    let mut rep_to_free: HashMap<usize, usize> = HashMap::new();
    let mut free_cols: Vec<usize> = Vec::new();
    for i in 0..m {
        let r = find(&mut parent, i);
        if fixed_map.contains_key(&r) {
            let mut row = vec![0.0; m + 1];
            row[i] = 1.0;
            row[m] = fixed_map[&r];
            cns_rows.push(row);
        } else if let std::collections::hash_map::Entry::Vacant(e) = rep_to_free.entry(r) {
            let fi = free_cols.len();
            e.insert(fi);
            free_cols.push(i);
        } else {
            let mut row = vec![0.0; m + 1];
            row[r] = 1.0;
            row[i] = -1.0;
            row[m] = 0.0;
            cns_rows.push(row);
        }
    }

    for (coeffs, rhs) in extra_cns {
        if coeffs.len() == m {
            let mut row = coeffs.clone();
            row.push(*rhs);
            cns_rows.push(row);
        }
    }

    // Fast path when there are no extra linear constraints
    if extra_cns.is_empty() {
        let nf = free_cols.len();
        let mut t = vec![vec![0.0; nf]; m];
        let mut c = vec![0.0; m];
        let mut free0 = vec![0.0; nf];
        for i in 0..m {
            let r = find(&mut parent, i);
            if let Some(&fv) = fixed_map.get(&r) {
                c[i] = fv;
            } else {
                let fi = rep_to_free[&r];
                t[i][fi] = 1.0;
            }
        }
        for (fi, &ci) in free_cols.iter().enumerate() {
            free0[fi] = init_vals[ci];
        }
        return (t, c, free0, cns_rows);
    }

    // General linear constraint null-space via RREF on A * theta = b
    let mut rref = cns_rows.clone();
    let nr = rref.len();
    let mut pivot_cols = Vec::new();
    let mut r_idx = 0usize;
    for col in 0..m {
        if r_idx >= nr {
            break;
        }
        let mut best = None;
        let mut best_v = 1e-10;
        for rr in r_idx..nr {
            if rref[rr][col].abs() > best_v {
                best_v = rref[rr][col].abs();
                best = Some(rr);
            }
        }
        let Some(piv) = best else { continue };
        rref.swap(r_idx, piv);
        let div = rref[r_idx][col];
        for j in col..=m {
            rref[r_idx][j] /= div;
        }
        for rr in 0..nr {
            if rr != r_idx && rref[rr][col].abs() > 1e-12 {
                let fac = rref[rr][col];
                for j in col..=m {
                    rref[rr][j] -= fac * rref[r_idx][j];
                }
            }
        }
        pivot_cols.push((r_idx, col));
        r_idx += 1;
    }
    let piv_set: HashSet<usize> = pivot_cols.iter().map(|&(_, c)| c).collect();
    let free_indices: Vec<usize> = (0..m).filter(|c| !piv_set.contains(c)).collect();
    let nf = free_indices.len();
    let mut t = vec![vec![0.0; nf]; m];
    let mut c = vec![0.0; m];
    for (fi, &fc) in free_indices.iter().enumerate() {
        t[fc][fi] = 1.0;
    }
    for &(rr, pc) in &pivot_cols {
        c[pc] = rref[rr][m];
        for (fi, &fc) in free_indices.iter().enumerate() {
            t[pc][fi] = -rref[rr][fc];
        }
    }
    let free0: Vec<f64> = free_indices.iter().map(|&fc| init_vals[fc]).collect();
    (t, c, free0, cns_rows)
}

fn expand_theta(t: &[Vec<f64>], c: &[f64], free: &[f64]) -> Vec<f64> {
    let m = c.len();
    let mut theta = c.to_vec();
    for i in 0..m {
        for (j, &fj) in free.iter().enumerate() {
            theta[i] += t[i][j] * fj;
        }
    }
    theta
}

/// Format Stata 19 `sem` parameter column name (`coeflegend` style).
fn format_sem_param_name(
    eq: &str,
    col: &str,
    group_var: &Option<String>,
    g: usize,
    n_groups: usize,
    group_id: i64,
    is_cons: bool,
    is_aux: bool,
) -> (String, String, String) {
    if n_groups <= 1 {
        if is_aux {
            return (format!("/{eq}"), "/".to_string(), eq.to_string());
        }
        return (format!("{eq}:{col}"), eq.to_string(), col.to_string());
    }
    let gv = group_var.as_deref().unwrap_or("_group");
    let g_tag = if g == 0 {
        format!("{group_id}bn.{gv}")
    } else {
        format!("{group_id}.{gv}")
    };
    if is_aux {
        let cname = format!("{eq}#{g_tag}");
        (format!("/{cname}"), "/".to_string(), cname)
    } else if is_cons {
        (format!("{eq}:{g_tag}"), eq.to_string(), g_tag)
    } else {
        let cname = format!("{g_tag}#c.{col}");
        (format!("{eq}:{cname}"), eq.to_string(), cname)
    }
}

/// Compute standardized parameter vector `theta_std` from `theta` and model-implied `Sigma`.
pub(crate) fn compute_standardized_theta(
    params: &[SemParamMeta],
    theta: &[f64],
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
    n_groups: usize,
) -> Option<Vec<f64>> {
    let ne = n_oy + n_ly;
    let nx = n_ox + n_lx;
    let mut std_theta = theta.to_vec();

    for g in 0..n_groups {
        let gm = eval_group_matrices(params, theta, g, n_oy, n_ly, n_ox, n_lx)?;
        // Compute full variances of all endogenous (oy, ly) and exogenous (ox, lx) variables
        let mut i_minus_b = vec![vec![0.0; ne]; ne];
        for i in 0..ne {
            for j in 0..ne {
                i_minus_b[i][j] = if i == j { 1.0 } else { 0.0 } - gm.beta[i][j];
            }
        }
        let h = if ne > 0 {
            invert_matrix(&i_minus_b).ok()?
        } else {
            Vec::new()
        };
        let gp = mat_mul(&gm.gamma, &gm.phi);
        let mut inner = mat_mul(&gp, &mat_t(&gm.gamma));
        for i in 0..ne {
            for j in 0..ne {
                inner[i][j] += gm.psi[i][j];
            }
        }
        let sigma_yy = mat_mul(&mat_mul(&h, &inner), &mat_t(&h));

        let mut sd_e = vec![1.0; ne];
        for i in 0..ne {
            sd_e[i] = sigma_yy[i][i].max(1e-12).sqrt();
        }
        let mut sd_x = vec![1.0; nx];
        for i in 0..nx {
            sd_x[i] = gm.phi[i][i].max(1e-12).sqrt();
        }

        for (k, pm) in params.iter().enumerate() {
            if pm.group != g {
                continue;
            }
            let v = theta[k];
            std_theta[k] = match pm.kind {
                SemParamKind::MeasurementCoef | SemParamKind::StructuralCoef => {
                    let s_lhs = sd_e[pm.row_idx];
                    let s_rhs = if pm.col_idx < ne {
                        sd_e[pm.col_idx]
                    } else {
                        sd_x[pm.col_idx - ne]
                    };
                    v * s_rhs / s_lhs
                }
                SemParamKind::MeasurementCons | SemParamKind::StructuralCons => {
                    v / sd_e[pm.row_idx]
                }
                SemParamKind::ExogMean => v / sd_x[pm.row_idx],
                SemParamKind::MeasErrVar | SemParamKind::StructErrVar => {
                    v / (sd_e[pm.row_idx] * sd_e[pm.row_idx])
                }
                SemParamKind::ExogVar => 1.0,
                SemParamKind::MeasErrCov | SemParamKind::StructErrCov => {
                    let s1 = gm.psi[pm.row_idx][pm.row_idx].max(1e-12).sqrt();
                    let s2 = gm.psi[pm.col_idx][pm.col_idx].max(1e-12).sqrt();
                    v / (s1 * s2)
                }
                SemParamKind::ExogCov => v / (sd_x[pm.row_idx] * sd_x[pm.col_idx]),
            };
        }
    }
    Some(std_theta)
}

/// Compute standardized VCE via numerical delta method J V J'.
fn compute_standardized_vce(
    params: &[SemParamMeta],
    theta: &[f64],
    vce: &[Vec<f64>],
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
    n_groups: usize,
    xconditional: bool,
) -> (Vec<f64>, Vec<Vec<f64>>) {
    let m = params.len();
    let s0 = compute_standardized_theta(params, theta, n_oy, n_ly, n_ox, n_lx, n_groups)
        .unwrap_or_else(|| theta.to_vec());
    let mut j_mat = vec![vec![0.0; m]; m];
    let mut tp = theta.to_vec();
    let mut tm = theta.to_vec();
    for c in 0..m {
        if vce[c][c] <= 0.0 {
            continue;
        }
        let h = 1e-6 * theta[c].abs().max(1e-8);
        tp[c] = theta[c] + h;
        tm[c] = theta[c] - h;
        if let (Some(sp), Some(sm)) = (
            compute_standardized_theta(params, &tp, n_oy, n_ly, n_ox, n_lx, n_groups),
            compute_standardized_theta(params, &tm, n_oy, n_ly, n_ox, n_lx, n_groups),
        ) {
            for r in 0..m {
                j_mat[r][c] = (sp[r] - sm[r]) / (2.0 * h);
            }
        }
        tp[c] = theta[c];
        tm[c] = theta[c];
    }
    let mut v_std = mat_mul(&mat_mul(&j_mat, vce), &mat_t(&j_mat));
    if xconditional && n_oy > 0 && n_ox > 0 {
        let is_obs_exog = |pm: &SemParamMeta| -> bool {
            match pm.kind {
                SemParamKind::ExogMean | SemParamKind::ExogVar => pm.row_idx < n_ox,
                SemParamKind::ExogCov => pm.row_idx < n_ox && pm.col_idx < n_ox,
                _ => false,
            }
        };
        let mut v_cond = vce.to_vec();
        for i in 0..m {
            if is_obs_exog(&params[i]) {
                for j in 0..m {
                    v_cond[i][j] = 0.0;
                    v_cond[j][i] = 0.0;
                }
            }
        }
        let v_std_c = mat_mul(&mat_mul(&j_mat, &v_cond), &mat_t(&j_mat));
        for i in 0..m {
            if !is_obs_exog(&params[i]) {
                for j in 0..m {
                    if !is_obs_exog(&params[j]) {
                        v_std[i][j] = v_std_c[i][j];
                    }
                }
            }
        }
    }
    (s0, v_std)
}

/// Compute CD (overall coefficient of determination):
/// CD = 1 - |Psi_ee| / |Sigma_yy| (actually Stata uses 1 - det(cov(y|x_obs)) / det(cov(y)) ).
pub(crate) fn compute_cd(gm: &SemGroupMatrices, gd: &SemGroupData, n_oy: usize, n_ox: usize) -> f64 {
    if n_oy == 0 {
        return 0.0;
    }
    // Extract implied Sigma_{oy, oy}
    let mut s_yy = vec![vec![0.0; n_oy]; n_oy];
    for i in 0..n_oy {
        for j in 0..n_oy {
            s_yy[i][j] = gm.sigma[i][j];
        }
    }
    let Some((_, ld_yy)) = spd_inv_logdet(&s_yy) else {
        return 0.0;
    };
    if n_ox > 0 {
        let mut s_xx = vec![vec![0.0; n_ox]; n_ox];
        let mut s_yx = vec![vec![0.0; n_ox]; n_oy];
        for i in 0..n_ox {
            for j in 0..n_ox {
                s_xx[i][j] = gm.sigma[n_oy + i][n_oy + j];
            }
        }
        for i in 0..n_oy {
            for j in 0..n_ox {
                s_yx[i][j] = gm.sigma[i][n_oy + j];
            }
        }
        if let Some((s_xx_inv, _)) = spd_inv_logdet(&s_xx) {
            let pred = mat_mul(&mat_mul(&s_yx, &s_xx_inv), &mat_t(&s_yx));
            let mut resid = s_yy.clone();
            for i in 0..n_oy {
                for j in 0..n_oy {
                    resid[i][j] -= pred[i][j];
                }
            }
            if let Some((_, ld_res)) = spd_inv_logdet(&resid) {
                return (1.0 - (ld_res - ld_yy).exp()).clamp(0.0, 1.0);
            }
        }
    }
    // For measurement-only models (n_ox == 0): CD = 1 - det(Psi_oy) / det(Sigma_oy)
    let _ = gd;
    let mut psi_oy = vec![vec![0.0; n_oy]; n_oy];
    for i in 0..n_oy {
        for j in 0..n_oy {
            psi_oy[i][j] = gm.psi[i][j];
        }
    }
    if let Some((_, ld_psi)) = spd_inv_logdet(&psi_oy) {
        return (1.0 - (ld_psi - ld_yy).exp()).clamp(0.0, 1.0);
    }
    0.0
}

/// Compute observation-level score vectors g_i = d l_i / d theta_full for ML / MLMV.
fn compute_obs_scores_ml(
    gd: &SemGroupData,
    params: &[SemParamMeta],
    theta: &[f64],
    g: usize,
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
    mean_structure: bool,
) -> Option<Vec<Vec<f64>>> {
    let m = params.len();
    let p = n_oy + n_ox;
    let gm0 = eval_group_matrices(params, theta, g, n_oy, n_ly, n_ox, n_lx)?;
    let (sinv0, _) = spd_inv_logdet(&gm0.sigma)?;

    // Numerical derivatives d Sigma / d theta_k and d mu / d theta_k for group g params
    let mut active_k = Vec::new();
    let mut d_sigma = Vec::new();
    let mut d_mu = Vec::new();
    let mut tp = theta.to_vec();
    let mut tm = theta.to_vec();

    for k in 0..m {
        if params[k].group != g {
            continue;
        }
        let h = 1e-6 * theta[k].abs().max(1.0);
        tp[k] = theta[k] + h;
        tm[k] = theta[k] - h;
        if let (Some(gmp), Some(gmm)) = (
            eval_group_matrices(params, &tp, g, n_oy, n_ly, n_ox, n_lx),
            eval_group_matrices(params, &tm, g, n_oy, n_ly, n_ox, n_lx),
        ) {
            let mut ds = vec![vec![0.0; p]; p];
            let mut dm = vec![0.0; p];
            for i in 0..p {
                dm[i] = (gmp.mu[i] - gmm.mu[i]) / (2.0 * h);
                for j in 0..p {
                    ds[i][j] = (gmp.sigma[i][j] - gmm.sigma[i][j]) / (2.0 * h);
                }
            }
            active_k.push(k);
            d_sigma.push(ds);
            d_mu.push(dm);
        }
        tp[k] = theta[k];
        tm[k] = theta[k];
    }

    // Precompute A_k = Sigma^{-1} dSigma_k Sigma^{-1} and b_k = Sigma^{-1} dmu_k
    let mut a_mats = Vec::with_capacity(active_k.len());
    let mut tr_sinv_ds = Vec::with_capacity(active_k.len());
    let mut b_vecs = Vec::with_capacity(active_k.len());
    for idx in 0..active_k.len() {
        let sinv_ds = mat_mul(&sinv0, &d_sigma[idx]);
        let mut tr = 0.0;
        for i in 0..p {
            tr += sinv_ds[i][i];
        }
        tr_sinv_ds.push(tr);
        a_mats.push(mat_mul(&sinv_ds, &sinv0));
        let mut bv = vec![0.0; p];
        for i in 0..p {
            for j in 0..p {
                bv[i] += sinv0[i][j] * d_mu[idx][j];
            }
        }
        b_vecs.push(bv);
    }

    let n_rows = gd.raw_rows.len();
    let mut scores = vec![vec![0.0; m]; n_rows];
    for (ri, row) in gd.raw_rows.iter().enumerate() {
        let w = gd.row_weights[ri];
        let mut d = vec![0.0; p];
        for i in 0..p {
            d[i] = row[i] - if mean_structure { gm0.mu[i] } else { gd.means[i] };
        }
        for (idx, &k) in active_k.iter().enumerate() {
            let a = &a_mats[idx];
            let mut quad_a = 0.0;
            for i in 0..p {
                let mut rs = 0.0;
                for j in 0..p {
                    rs += a[i][j] * d[j];
                }
                quad_a += d[i] * rs;
            }
            let mut lin_b = 0.0;
            if mean_structure {
                for i in 0..p {
                    lin_b += d[i] * b_vecs[idx][i];
                }
            }
            scores[ri][k] = w * (0.5 * (quad_a - tr_sinv_ds[idx]) + lin_b);
        }
    }
    Some(scores)
}

/// Compute expected Fisher information matrix (EIM) in full theta space.
fn compute_eim_full(
    groups: &[SemGroupData],
    params: &[SemParamMeta],
    theta: &[f64],
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
    mean_structure: bool,
) -> Vec<Vec<f64>> {
    let m = params.len();
    let p = n_oy + n_ox;
    let mut eim = vec![vec![0.0; m]; m];

    for (g, gd) in groups.iter().enumerate() {
        let Some(gm0) = eval_group_matrices(params, theta, g, n_oy, n_ly, n_ox, n_lx) else {
            continue;
        };
        let Some((sinv, _)) = spd_inv_logdet(&gm0.sigma) else {
            continue;
        };
        let mut active_k = Vec::new();
        let mut sinv_ds = Vec::new();
        let mut d_mu = Vec::new();
        let mut tp = theta.to_vec();
        let mut tm = theta.to_vec();
        for k in 0..m {
            if params[k].group != g {
                continue;
            }
            let h = 1e-6 * theta[k].abs().max(1e-8);
            tp[k] = theta[k] + h;
            tm[k] = theta[k] - h;
            if let (Some(gmp), Some(gmm)) = (
                eval_group_matrices(params, &tp, g, n_oy, n_ly, n_ox, n_lx),
                eval_group_matrices(params, &tm, g, n_oy, n_ly, n_ox, n_lx),
            ) {
                let mut ds = vec![vec![0.0; p]; p];
                let mut dm = vec![0.0; p];
                for i in 0..p {
                    dm[i] = (gmp.mu[i] - gmm.mu[i]) / (2.0 * h);
                    for j in 0..p {
                        ds[i][j] = (gmp.sigma[i][j] - gmm.sigma[i][j]) / (2.0 * h);
                    }
                }
                active_k.push(k);
                sinv_ds.push(mat_mul(&sinv, &ds));
                d_mu.push(dm);
            }
            tp[k] = theta[k];
            tm[k] = theta[k];
        }
        let n_g = gd.w_sum;
        for (ia, &ka) in active_k.iter().enumerate() {
            for (ib, &kb) in active_k.iter().enumerate() {
                if kb < ka {
                    continue;
                }
                let tr_ab = trace_prod(&sinv_ds[ia], &sinv_ds[ib]);
                let mut mu_ab = 0.0;
                if mean_structure {
                    for i in 0..p {
                        for j in 0..p {
                            mu_ab += d_mu[ia][i] * sinv[i][j] * d_mu[ib][j];
                        }
                    }
                }
                let val = n_g * (0.5 * tr_ab + mu_ab);
                eim[ka][kb] += val;
                if ka != kb {
                    eim[kb][ka] += val;
                }
            }
        }
    }
    eim
}

pub fn fit_linear_sem(
    ds: &Dataset,
    mask: &[bool],
    mut spec: SemModelSpec,
    lookup_mat: impl Fn(&str) -> Option<StataMatrix>,
    raw_constraints: &[(usize, String)],
    svy: Option<&SvySemDesign>,
) -> Result<SemFitResult, String> {
        // Default pweight to vce(robust) unless user explicitly supplied vce()
        if let Some((WeightKind::PWeight, _)) = spec.weight {
            if !spec.svy_vce_explicit && svy.is_none() {
                spec.vce = SemVce::Robust;
            }
        }
        let ssd_opt = extract_ssd_data(ds)?;

        // Collect dataset variable names in order for hyphenated range expansion
        let ordered_vars: Vec<String> = if let Some(ref ssd) = ssd_opt {
            ssd.vars.clone()
        } else {
            ds.variables.iter().map(|v| v.name.clone()).collect()
        };
        let ds_vars: HashSet<String> = ordered_vars.iter().cloned().collect();
        let expand_sem_range = |tok: &str| -> Vec<String> {
            let t = tok.trim();
            if let Some((a, b)) = t.split_once('-') {
                let a = a.trim();
                let b = b.trim();
                if !a.is_empty() && !b.is_empty() && !b.contains('-') {
                    if let (Some(ia), Some(ib)) = (
                        ordered_vars.iter().position(|v| v == a),
                        ordered_vars.iter().position(|v| v == b),
                    ) {
                        if ia <= ib {
                            return ordered_vars[ia..=ib].to_vec();
                        }
                    }
                }
            }
            vec![t.to_string()]
        };

        // Determine all variables referenced in paths & whether endogenous/exogenous
        let mut all_vars: BTreeSet<String> = BTreeSet::new();
        let mut is_endog_set: HashSet<String> = HashSet::new();
        let mut path_edges: Vec<(Option<String>, String, String, ParamConstraint, Option<f64>)> = Vec::new();
        let mut cons_overrides: HashMap<(Option<String>, String), (ParamConstraint, Option<f64>)> = HashMap::new();

        for p in &spec.paths {
            let mut exp_lhs: Vec<String> = Vec::new();
            for lhs in &p.lhs {
                exp_lhs.extend(expand_sem_range(lhs));
            }
            for lhs in &exp_lhs {
                all_vars.insert(lhs.clone());
                is_endog_set.insert(lhs.clone());
                if let Some(ref cc) = p.opts.cons_constraint {
                    cons_overrides.insert((p.selector.clone(), lhs.clone()), (cc.clone(), p.opts.cons_init));
                }
            }
            for rhs in &p.rhs {
                for rname in expand_sem_range(&rhs.name) {
                    all_vars.insert(rname.clone());
                    for lhs in &exp_lhs {
                        path_edges.push((
                            p.selector.clone(),
                            lhs.clone(),
                            rname.clone(),
                            rhs.constraint.clone(),
                            rhs.init,
                        ));
                    }
                }
            }
        }

        if all_vars.is_empty() {
            return Err(rc_err(198, "no paths specified in sem"));
        }

        // Partition variables preserving appearance order
        let mut var_order: Vec<String> = Vec::new();
        let mut push_var = |v: &str| {
            if !var_order.iter().any(|x| x == v) {
                var_order.push(v.to_string());
            }
        };
        for p in &spec.paths {
            for l in &p.lhs {
                for v in expand_sem_range(l) {
                    push_var(&v);
                }
            }
            for r in &p.rhs {
                for v in expand_sem_range(&r.name) {
                    push_var(&v);
                }
            }
        }

        let mut oy_vars = Vec::new();
        let mut ly_vars = Vec::new();
        let mut ox_vars = Vec::new();
        let mut lx_vars = Vec::new();

        for v in &var_order {
            let lat = is_latent_name(v, &ds_vars, &spec);
            let end = is_endog_set.contains(v);
            match (lat, end) {
                (false, true) => oy_vars.push(v.clone()),
                (true, true) => ly_vars.push(v.clone()),
                (false, false) => ox_vars.push(v.clone()),
                (true, false) => lx_vars.push(v.clone()),
            }
        }

        let n_oy = oy_vars.len();
        let n_ly = ly_vars.len();
        let n_ox = ox_vars.len();
        let n_lx = lx_vars.len();
        let ne = n_oy + n_ly;
        let nx = n_ox + n_lx;

        let mut obs_vars = oy_vars.clone();
        obs_vars.extend(ox_vars.iter().cloned());
        let mut endog_vars = oy_vars.clone();
        endog_vars.extend(ly_vars.iter().cloned());
        let mut exog_vars = ox_vars.clone();
        exog_vars.extend(lx_vars.iter().cloned());
        let p_obs = obs_vars.len();

        // Check all observed vars exist in dataset / SSD
        for v in &obs_vars {
            if !ds_vars.contains(v) {
                return Err(rc_err(111, format!("variable {v} not found")));
            }
        }

        // Build per-group summary statistics (and raw rows if available)
        let (groups, e_sample, is_ssd, mean_structure) = if let Some(ref ssd) = ssd_opt {
            if spec.method == SemMethod::Mlmv {
                return Err(rc_err(198, "method(mlmv) not allowed with summary statistics data"));
            }
            if spec.method == SemMethod::Adf {
                return Err(rc_err(198, "method(adf) not allowed with summary statistics data"));
            }
            if svy.is_some() {
                return Err(rc_err(198, "svy: sem not allowed with summary statistics data"));
            }
            if matches!(spec.vce, SemVce::Robust | SemVce::Cluster(_) | SemVce::Sbentler | SemVce::Opg) {
                return Err(rc_err(198, "robust/cluster/sbentler/opg VCE not allowed with SSD"));
            }
            let groups = build_groups_from_ssd(ssd, &obs_vars, &spec)?;
            let has_m = groups.iter().all(|g| g.has_means) && !spec.nomeans && !spec.nomes;
            let es = vec![false; ds.row_count()];
            (groups, es, true, has_m)
        } else {
            let (groups, es) = build_groups_from_raw(ds, mask, &obs_vars, &spec, svy)?;
            let has_m = !spec.nomeans && !spec.nomes;
            (groups, es, false, has_m)
        };

        let n_groups = groups.len();
        let n_total: usize = groups.iter().map(|g| g.n_obs).sum();
        if n_total == 0 {
            return Err(rc_err(2000, "no observations"));
        }

        // Index lookups
        let endog_idx: HashMap<String, usize> = endog_vars
            .iter()
            .enumerate()
            .map(|(i, v)| (v.clone(), i))
            .collect();
        let exog_idx: HashMap<String, usize> = exog_vars
            .iter()
            .enumerate()
            .map(|(i, v)| (v.clone(), i))
            .collect();

        // Detect which latent variables are referenced by paths (for auto normalization)
        let mut lat_first_target: HashMap<String, String> = HashMap::new();
        for lat in ly_vars.iter().chain(lx_vars.iter()) {
            // Prefer first observed endogenous target, else first target
            let obs_target = path_edges
                .iter()
                .find(|(_, lhs, rhs, _, _)| rhs == lat && oy_vars.contains(lhs))
                .map(|(_, lhs, _, _, _)| lhs.clone());
            let any_target = obs_target.or_else(|| {
                path_edges
                    .iter()
                    .find(|(_, _lhs, rhs, _, _)| rhs == lat)
                    .map(|(_, lhs, _, _, _)| lhs.clone())
            });
            if let Some(t) = any_target {
                lat_first_target.insert(lat.clone(), t);
            }
        }
        // Check if user constrained latent variance or any loading of that latent
        let mut lat_has_user_norm: HashSet<String> = HashSet::new();
        for vs in &spec.var_specs {
            let (base, is_err) = strip_e_prefix(&vs.var);
            if !is_err && (ly_vars.contains(&base.to_string()) || lx_vars.contains(&base.to_string()))
                && matches!(vs.constraint, ParamConstraint::Fixed(_)) {
                    lat_has_user_norm.insert(base.to_string());
                }
        }
        for (_, _lhs, rhs, cns, _) in &path_edges {
            if matches!(cns, ParamConstraint::Fixed(_)) && (ly_vars.contains(rhs) || lx_vars.contains(rhs)) {
                lat_has_user_norm.insert(rhs.clone());
            }
        }

        // Determine ginvariant categories (default for multi-group: mcoef mcons)
        let ginv_set = expand_ginvariant(&spec.ginvariant, n_groups);

        // Construct full parameter list across all groups
        let mut params: Vec<SemParamMeta> = Vec::new();
        let mut init_vals: Vec<f64> = Vec::new();
        let gvar = spec.group_var.clone().or_else(|| {
            if n_groups > 1 {
                ssd_opt.as_ref().map(|s| s.group_var.clone())
            } else {
                None
            }
        });

        // Helper for finding default covariance override
        let mut cov_struct_exog = CovStructureKind::Unstructured;
        let mut cov_struct_e_oe = CovStructureKind::Diagonal;
        let mut e_var_struct: HashMap<String, (CovStructureKind, usize)> = HashMap::new();
        let mut e_cov_struct: HashMap<(String, String), (CovStructureKind, usize)> = HashMap::new();
        for (cs_idx, cs) in spec.cov_structures.iter().enumerate() {
            if matches!(cs.structure, CovStructureKind::Pattern(_)) {
                return Err(rc_err(198, "covstructure(..., pattern) is not supported"));
            }
            let tlow = cs.target.to_ascii_lowercase();
            if tlow.starts_with("exog") {
                cov_struct_exog = cs.structure;
            } else if tlow.starts_with("e._oen") || tlow.starts_with("e._endog") || tlow == "_oen" {
                cov_struct_e_oe = cs.structure;
            } else {
                let toks: Vec<&str> = cs.target.split_whitespace().collect();
                for a in 0..toks.len() {
                    let (ba, _) = strip_e_prefix(toks[a]);
                    e_var_struct.insert(ba.to_string(), (cs.structure, cs_idx));
                    for b in (a + 1)..toks.len() {
                        let (bb, _) = strip_e_prefix(toks[b]);
                        e_cov_struct.insert((ba.to_string(), bb.to_string()), (cs.structure, cs_idx));
                        e_cov_struct.insert((bb.to_string(), ba.to_string()), (cs.structure, cs_idx));
                    }
                }
            }
        }

        // Helper to push a parameter
        let push_param = |params: &mut Vec<SemParamMeta>,
                          init_vals: &mut Vec<f64>,
                          meta: SemParamMeta,
                          init: f64| {
            params.push(meta);
            init_vals.push(init);
        };

        // 1. Structural & Measurement Coefficients (grouped by equation lhs)
        for g in 0..n_groups {
            let gid = groups[g].group_id;
            for (ei, lhs) in endog_vars.iter().enumerate() {
                let lhs_is_obs = ei < n_oy;
                // Deduplicate predictors for this (g, lhs) keeping last override if group-specific
                let mut rhs_seen: Vec<(String, ParamConstraint, Option<f64>)> = Vec::new();
                for (sel, p_lhs, p_rhs, cns, init) in &path_edges {
                    if p_lhs != lhs || !selector_matches(sel, gid, g) {
                        continue;
                    }
                    if let Some(existing) = rhs_seen.iter_mut().find(|x| x.0 == *p_rhs) {
                        if sel.is_some() || !matches!(cns, ParamConstraint::Free) {
                            existing.1 = cns.clone();
                        }
                        if init.is_some() {
                            existing.2 = *init;
                        }
                    } else {
                        rhs_seen.push((p_rhs.clone(), cns.clone(), *init));
                    }
                }
                for (rhs, cns, init_opt) in rhs_seen {
                    let (col_idx, rhs_is_lat) = if let Some(&ri) = endog_idx.get(&rhs) {
                        (ri, ri >= n_oy)
                    } else if let Some(&ri) = exog_idx.get(&rhs) {
                        (ne + ri, ri >= n_ox)
                    } else {
                        continue;
                    };
                    let is_meas = lhs_is_obs && rhs_is_lat;
                    let kind = if is_meas {
                        SemParamKind::MeasurementCoef
                    } else {
                        SemParamKind::StructuralCoef
                    };
                    let mut is_fixed = false;
                    let mut fixed_val = None;
                    let mut cns_label = None;

                    match cns {
                        ParamConstraint::Fixed(v) => {
                            is_fixed = true;
                            fixed_val = Some(v);
                        }
                        ParamConstraint::Named(name) => {
                            cns_label = Some(format!("@user_{name}"));
                        }
                        ParamConstraint::Free => {
                            // Apply auto normalization rule 1: first indicator of each latent -> 1
                            if rhs_is_lat
                                && !spec.noanchor
                                && !lat_has_user_norm.contains(&rhs)
                                && lat_first_target.get(&rhs).map(|s| s.as_str()) == Some(lhs.as_str())
                            {
                                is_fixed = true;
                                fixed_val = Some(1.0);
                            } else if n_groups > 1 {
                                let inv_key = if is_meas { "mcoef" } else { "scoef" };
                                if ginv_set.contains(inv_key) {
                                    cns_label = Some(format!("ginv_{inv_key}_{lhs}_{rhs}"));
                                }
                            }
                        }
                    }

                    let default_init = if let Some(iv) = fixed_val {
                        iv
                    } else if let Some(iv) = init_opt {
                        iv
                    } else if is_meas {
                        // Estimate initial loading from ratio of covariance/variance
                        if let Some(obs_i) = obs_vars.iter().position(|v| v == lhs) {
                            let anchor = lat_first_target.get(&rhs);
                            if let Some(obs_a) = anchor.and_then(|a| obs_vars.iter().position(|v| v == a)) {
                                let va = groups[0].cov_ml[obs_a][obs_a].max(1e-6);
                                let c = groups[0].cov_ml[obs_i][obs_a];
                                if c.abs() > 1e-6 && obs_i != obs_a {
                                    (c / va).clamp(0.1, 10.0)
                                } else {
                                    1.0
                                }
                            } else {
                                1.0
                            }
                        } else {
                            1.0
                        }
                    } else {
                        0.0
                    };

                    let (name, eq, col) =
                        format_sem_param_name(lhs, &rhs, &gvar, g, n_groups, gid, false, false);
                    push_param(
                        &mut params,
                        &mut init_vals,
                        SemParamMeta {
                            name,
                            eq,
                            col,
                            kind,
                            group: g,
                            row_idx: ei,
                            col_idx,
                            is_fixed,
                            fixed_val,
                            cns_label,
                            lhs_var: lhs.clone(),
                            rhs_var: rhs.clone(),
                        },
                        default_init,
                    );
                }

                // Intercept `_cons` for endogenous variable
                if mean_structure {
                    let kind = if lhs_is_obs {
                        SemParamKind::MeasurementCons
                    } else {
                        SemParamKind::StructuralCons
                    };
                    let mut is_fixed = !lhs_is_obs;
                    let mut fixed_val = if !lhs_is_obs { Some(0.0) } else { None };
                    let mut cns_label = None;
                    let mut init_c = if lhs_is_obs {
                        obs_vars
                            .iter()
                            .position(|v| v == lhs)
                            .map(|idx| groups[g].means[idx])
                            .unwrap_or(0.0)
                    } else {
                        0.0
                    };

                    if let Some((cc, ci)) = cons_overrides
                        .get(&(Some(gid.to_string()), lhs.clone()))
                        .or_else(|| cons_overrides.get(&(None, lhs.clone())))
                    {
                        match cc {
                            ParamConstraint::Fixed(v) => {
                                is_fixed = true;
                                fixed_val = Some(*v);
                                init_c = *v;
                            }
                            ParamConstraint::Named(nm) => {
                                cns_label = Some(format!("@user_{nm}"));
                            }
                            ParamConstraint::Free => {
                                is_fixed = false;
                                fixed_val = None;
                            }
                        }
                        if let Some(v) = ci {
                            init_c = *v;
                        }
                    }
                    // Also check mean(var) overrides for latent endogenous
                    for ms in &spec.mean_specs {
                        if ms.var == *lhs && selector_matches(&ms.selector, gid, g) {
                            match &ms.constraint {
                                ParamConstraint::Fixed(v) => {
                                    is_fixed = true;
                                    fixed_val = Some(*v);
                                    init_c = *v;
                                }
                                ParamConstraint::Named(nm) => {
                                    cns_label = Some(format!("@user_{nm}"));
                                }
                                ParamConstraint::Free => {
                                    is_fixed = false;
                                    fixed_val = None;
                                }
                            }
                            if let Some(v) = ms.init {
                                init_c = v;
                            }
                        }
                    }
                    if !is_fixed && cns_label.is_none() && n_groups > 1 {
                        let inv_key = if lhs_is_obs { "mcons" } else { "scons" };
                        if ginv_set.contains(inv_key) {
                            cns_label = Some(format!("ginv_{inv_key}_{lhs}"));
                        }
                    }
                    let (name, eq, col) =
                        format_sem_param_name(lhs, "_cons", &gvar, g, n_groups, gid, true, false);
                    push_param(
                        &mut params,
                        &mut init_vals,
                        SemParamMeta {
                            name,
                            eq,
                            col,
                            kind,
                            group: g,
                            row_idx: ei,
                            col_idx: 0,
                            is_fixed,
                            fixed_val,
                            cns_label,
                            lhs_var: lhs.clone(),
                            rhs_var: "_cons".to_string(),
                        },
                        init_c,
                    );
                }
            }

            // 2. Means of exogenous variables (kappa)
            if mean_structure {
                for (xi, xv) in exog_vars.iter().enumerate() {
                    let is_obs = xi < n_ox;
                    // Auto rule: observed exogenous mean free; latent exogenous mean = 0 in group 0,
                    // free in group >= 1 if measurement intercepts are invariant (unless ginvariant(meanex/all))!
                    let mut is_fixed = !is_obs && (g == 0 || !ginv_set.contains("mcons") || ginv_set.contains("meanex"));
                    let mut fixed_val = if is_fixed { Some(0.0) } else { None };
                    let mut cns_label = None;
                    let mut init_m = if is_obs {
                        obs_vars
                            .iter()
                            .position(|v| v == xv)
                            .map(|idx| groups[g].means[idx])
                            .unwrap_or(0.0)
                    } else {
                        0.0
                    };
                    for ms in &spec.mean_specs {
                        if ms.var == *xv && selector_matches(&ms.selector, gid, g) {
                            match &ms.constraint {
                                ParamConstraint::Fixed(v) => {
                                    is_fixed = true;
                                    fixed_val = Some(*v);
                                    init_m = *v;
                                }
                                ParamConstraint::Named(nm) => {
                                    cns_label = Some(format!("@user_{nm}"));
                                    is_fixed = false;
                                    fixed_val = None;
                                }
                                ParamConstraint::Free => {
                                    is_fixed = false;
                                    fixed_val = None;
                                }
                            }
                            if let Some(v) = ms.init {
                                init_m = v;
                            }
                        }
                    }
                    if !is_fixed && cns_label.is_none() && n_groups > 1 && is_obs && ginv_set.contains("meanex") {
                        cns_label = Some(format!("ginv_meanex_{xv}"));
                    }
                    let eq_lbl = format!("mean({xv})");
                    let (name, eq, col) =
                        format_sem_param_name(&eq_lbl, "", &gvar, g, n_groups, gid, false, true);
                    push_param(
                        &mut params,
                        &mut init_vals,
                        SemParamMeta {
                            name,
                            eq,
                            col,
                            kind: SemParamKind::ExogMean,
                            group: g,
                            row_idx: xi,
                            col_idx: 0,
                            is_fixed,
                            fixed_val,
                            cns_label,
                            lhs_var: xv.clone(),
                            rhs_var: String::new(),
                        },
                        init_m,
                    );
                }
            }

            // 3. Error variances of endogenous variables (Psi diagonal)
            for (ei, yv) in endog_vars.iter().enumerate() {
                let is_obs = ei < n_oy;
                let kind = if is_obs {
                    SemParamKind::MeasErrVar
                } else {
                    SemParamKind::StructErrVar
                };
                let mut is_fixed = false;
                let mut fixed_val = None;
                let mut cns_label = None;
                let obs_var = obs_vars
                    .iter()
                    .position(|v| v == yv)
                    .map(|idx| groups[g].cov_ml[idx][idx].max(1e-4))
                    .unwrap_or(1.0);
                let mut init_v = (0.5 * obs_var).max(1e-3);

                // Apply covstructure() for endogenous error variances (before explicit var() overrides)
                let eff_e_var = e_var_struct
                    .get(yv)
                    .copied()
                    .or({
                        if is_obs {
                            Some((cov_struct_e_oe, usize::MAX))
                        } else {
                            None
                        }
                    });
                if let Some((st, idx)) = eff_e_var {
                    match st {
                        CovStructureKind::Identity => {
                            is_fixed = true;
                            fixed_val = Some(1.0);
                            init_v = 1.0;
                        }
                        CovStructureKind::Zero => {
                            is_fixed = true;
                            fixed_val = Some(0.0);
                            init_v = 0.0;
                        }
                        CovStructureKind::Exchangeable => {
                            let tag = if idx == usize::MAX { "e_oe".to_string() } else { format!("e_{idx}") };
                            cns_label = Some(format!("covstruct_exch_{tag}_var_g{g}"));
                        }
                        _ => {}
                    }
                }

                // Reliability constraint
                for rs in &spec.reliability_specs {
                    if rs.var == *yv && is_obs {
                        is_fixed = true;
                        let fv = (1.0 - rs.reliability) * obs_var;
                        fixed_val = Some(fv);
                        init_v = fv;
                    }
                }
                for vs in &spec.var_specs {
                    let (base, has_e) = strip_e_prefix(&vs.var);
                    if base == yv && (has_e || !is_obs) && selector_matches(&vs.selector, gid, g) {
                        match &vs.constraint {
                            ParamConstraint::Fixed(v) => {
                                is_fixed = true;
                                fixed_val = Some(*v);
                                init_v = *v;
                            }
                            ParamConstraint::Named(nm) => {
                                cns_label = Some(format!("@user_{nm}"));
                            }
                            ParamConstraint::Free => {}
                        }
                        if let Some(v) = vs.init {
                            init_v = v;
                        }
                    }
                }
                if !is_fixed && cns_label.is_none() && n_groups > 1 {
                    let inv_key = if is_obs { "merrvar" } else { "serrvar" };
                    if ginv_set.contains(inv_key) {
                        cns_label = Some(format!("ginv_{inv_key}_{yv}"));
                    }
                }
                let eq_lbl = format!("var(e.{yv})");
                let (name, eq, col) =
                    format_sem_param_name(&eq_lbl, "", &gvar, g, n_groups, gid, false, true);
                push_param(
                    &mut params,
                    &mut init_vals,
                    SemParamMeta {
                        name,
                        eq,
                        col,
                        kind,
                        group: g,
                        row_idx: ei,
                        col_idx: ei,
                        is_fixed,
                        fixed_val,
                        cns_label,
                        lhs_var: format!("e.{yv}"),
                        rhs_var: format!("e.{yv}"),
                    },
                    init_v,
                );
            }

            // 4. Variances of exogenous variables (Phi diagonal)
            for (xi, xv) in exog_vars.iter().enumerate() {
                let is_obs = xi < n_ox;
                let mut is_fixed = false;
                let mut fixed_val = None;
                let mut cns_label = None;
                let mut init_v = if is_obs {
                    obs_vars
                        .iter()
                        .position(|v| v == xv)
                        .map(|idx| groups[g].cov_ml[idx][idx].max(1e-4))
                        .unwrap_or(1.0)
                } else {
                    // Estimate latent variance from mean covariance among its indicators
                    let inds: Vec<usize> = path_edges
                        .iter()
                        .filter(|(_, l, r, _, _)| r == xv && oy_vars.contains(l))
                        .filter_map(|(_, l, _, _, _)| obs_vars.iter().position(|v| v == l))
                        .collect();
                    if inds.len() >= 2 {
                        let c = groups[g].cov_ml[inds[0]][inds[1]].abs();
                        c.max(0.1)
                    } else if inds.len() == 1 {
                        (0.5 * groups[g].cov_ml[inds[0]][inds[0]]).max(0.1)
                    } else {
                        1.0
                    }
                };
                if matches!(cov_struct_exog, CovStructureKind::Identity) {
                    is_fixed = true;
                    fixed_val = Some(1.0);
                    init_v = 1.0;
                } else if matches!(cov_struct_exog, CovStructureKind::Zero) {
                    is_fixed = true;
                    fixed_val = Some(0.0);
                    init_v = 0.0;
                } else if matches!(cov_struct_exog, CovStructureKind::Exchangeable) {
                    cns_label = Some(format!("covstruct_exch_exog_var_g{g}"));
                }
                for vs in &spec.var_specs {
                    let (base, has_e) = strip_e_prefix(&vs.var);
                    if !has_e && base == xv && selector_matches(&vs.selector, gid, g) {
                        match &vs.constraint {
                            ParamConstraint::Fixed(v) => {
                                is_fixed = true;
                                fixed_val = Some(*v);
                                init_v = *v;
                            }
                            ParamConstraint::Named(nm) => {
                                cns_label = Some(format!("@user_{nm}"));
                            }
                            ParamConstraint::Free => {
                                is_fixed = false;
                                fixed_val = None;
                            }
                        }
                        if let Some(v) = vs.init {
                            init_v = v;
                        }
                    }
                }
                if !is_fixed && cns_label.is_none() && n_groups > 1 && ginv_set.contains("covex") {
                    cns_label = Some(format!("ginv_covex_{xv}_{xv}"));
                }
                let eq_lbl = format!("var({xv})");
                let (name, eq, col) =
                    format_sem_param_name(&eq_lbl, "", &gvar, g, n_groups, gid, false, true);
                push_param(
                    &mut params,
                    &mut init_vals,
                    SemParamMeta {
                        name,
                        eq,
                        col,
                        kind: SemParamKind::ExogVar,
                        group: g,
                        row_idx: xi,
                        col_idx: xi,
                        is_fixed,
                        fixed_val,
                        cns_label,
                        lhs_var: xv.clone(),
                        rhs_var: xv.clone(),
                    },
                    init_v,
                );
            }

            // 5. Exogenous covariances (Phi off-diagonal): freely estimated by default
            for i in 0..nx {
                for j in (i + 1)..nx {
                    let v1 = &exog_vars[i];
                    let v2 = &exog_vars[j];
                    let both_obs = i < n_ox && j < n_ox;
                    let mut include = matches!(cov_struct_exog, CovStructureKind::Unstructured | CovStructureKind::Exchangeable);
                    let mut is_fixed = false;
                    let mut fixed_val = None;
                    let mut cns_label = None;
                    let mut init_cv = if both_obs {
                        let a = obs_vars.iter().position(|v| v == v1).unwrap();
                        let b = obs_vars.iter().position(|v| v == v2).unwrap();
                        groups[g].cov_ml[a][b]
                    } else {
                        0.0
                    };
                    for cs in &spec.cov_specs {
                        let (b1, e1) = strip_e_prefix(&cs.var1);
                        let (b2, e2) = strip_e_prefix(&cs.var2);
                        if !e1 && !e2 && ((b1 == v1 && b2 == v2) || (b1 == v2 && b2 == v1))
                            && selector_matches(&cs.selector, gid, g)
                        {
                            include = true;
                            match &cs.constraint {
                                ParamConstraint::Fixed(v) => {
                                    is_fixed = true;
                                    fixed_val = Some(*v);
                                    init_cv = *v;
                                }
                                ParamConstraint::Named(nm) => {
                                    cns_label = Some(format!("@user_{nm}"));
                                }
                                ParamConstraint::Free => {
                                    is_fixed = false;
                                    fixed_val = None;
                                }
                            }
                            if let Some(v) = cs.init {
                                init_cv = v;
                            }
                        }
                    }
                    if include {
                        if !is_fixed && cns_label.is_none() && matches!(cov_struct_exog, CovStructureKind::Exchangeable) {
                            cns_label = Some(format!("covstruct_exch_exog_cov_g{g}"));
                        }
                        if !is_fixed && cns_label.is_none() && n_groups > 1 && ginv_set.contains("covex") {
                            cns_label = Some(format!("ginv_covex_{v1}_{v2}"));
                        }
                        let eq_lbl = format!("cov({v1},{v2})");
                        let (name, eq, col) =
                            format_sem_param_name(&eq_lbl, "", &gvar, g, n_groups, gid, false, true);
                        push_param(
                            &mut params,
                            &mut init_vals,
                            SemParamMeta {
                                name,
                                eq,
                                col,
                                kind: SemParamKind::ExogCov,
                                group: g,
                                row_idx: i,
                                col_idx: j,
                                is_fixed,
                                fixed_val,
                                cns_label,
                                lhs_var: v1.clone(),
                                rhs_var: v2.clone(),
                            },
                            init_cv,
                        );
                    }
                }
            }

            // 6. Endogenous error covariances (Psi off-diagonal): only when explicitly specified or covstructure
            for i in 0..ne {
                for j in (i + 1)..ne {
                    let v1 = &endog_vars[i];
                    let v2 = &endog_vars[j];
                    let both_obs = i < n_oy && j < n_oy;
                    let eff_e_cov = e_cov_struct
                        .get(&(v1.clone(), v2.clone()))
                        .copied()
                        .or({
                            if both_obs {
                                Some((cov_struct_e_oe, usize::MAX))
                            } else {
                                None
                            }
                        });
                    let mut include = false;
                    let mut is_fixed = false;
                    let mut fixed_val = None;
                    let mut cns_label = None;
                    let mut init_cv = 0.0;
                    if let Some((st, idx)) = eff_e_cov {
                        match st {
                            CovStructureKind::Unstructured => {
                                include = true;
                            }
                            CovStructureKind::Exchangeable => {
                                include = true;
                                let tag = if idx == usize::MAX { "e_oe".to_string() } else { format!("e_{idx}") };
                                cns_label = Some(format!("covstruct_exch_{tag}_cov_g{g}"));
                            }
                            _ => {
                                include = false;
                            }
                        }
                    }
                    for cs in &spec.cov_specs {
                        let (b1, _) = strip_e_prefix(&cs.var1);
                        let (b2, _) = strip_e_prefix(&cs.var2);
                        if ((b1 == v1 && b2 == v2) || (b1 == v2 && b2 == v1))
                            && selector_matches(&cs.selector, gid, g)
                        {
                            include = true;
                            match &cs.constraint {
                                ParamConstraint::Fixed(v) => {
                                    is_fixed = true;
                                    fixed_val = Some(*v);
                                    init_cv = *v;
                                }
                                ParamConstraint::Named(nm) => {
                                    cns_label = Some(format!("@user_{nm}"));
                                }
                                ParamConstraint::Free => {
                                    is_fixed = false;
                                    fixed_val = None;
                                }
                            }
                            if let Some(v) = cs.init {
                                init_cv = v;
                            }
                        }
                    }
                    if include {
                        let kind = if both_obs {
                            SemParamKind::MeasErrCov
                        } else {
                            SemParamKind::StructErrCov
                        };
                        if !is_fixed && cns_label.is_none() && n_groups > 1 {
                            let inv_key = if both_obs { "merrcov" } else { "serrcov" };
                            if ginv_set.contains(inv_key) {
                                cns_label = Some(format!("ginv_{inv_key}_{v1}_{v2}"));
                            }
                        }
                        let eq_lbl = format!("cov(e.{v1},e.{v2})");
                        let (name, eq, col) =
                            format_sem_param_name(&eq_lbl, "", &gvar, g, n_groups, gid, false, true);
                        push_param(
                            &mut params,
                            &mut init_vals,
                            SemParamMeta {
                                name,
                                eq,
                                col,
                                kind,
                                group: g,
                                row_idx: i,
                                col_idx: j,
                                is_fixed,
                                fixed_val,
                                cns_label,
                                lhs_var: format!("e.{v1}"),
                                rhs_var: format!("e.{v2}"),
                            },
                            init_cv,
                        );
                    }
                }
            }
        }

        // Apply `from()` starting values if supplied
        if let Some(ref from_s) = spec.from_spec {
            apply_from_spec(from_s, &params, &mut init_vals, &lookup_mat);
        }

        // Parse any referenced `constraint define` equations
        let extra_cns = parse_user_constraints(raw_constraints, &params)?;

        // Build linear constraint reparameterization theta = T * free + c
        let (t_mat, c_vec, mut free_theta, cns_mat) =
            build_reparam(&params, &init_vals, &extra_cns);

        // Compute ADF weight matrices if method(adf)
        let adf_data: Option<(Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>)> = if spec.method == SemMethod::Adf {
            let mut ws = Vec::with_capacity(n_groups);
            let mut winvs = Vec::with_capacity(n_groups);
            for gd in &groups {
                let (w, winv) = compute_adf_weight_matrix(gd, mean_structure);
                ws.push(w);
                winvs.push(winv);
            }
            Some((ws, winvs))
        } else {
            None
        };
        let adf_winv_ref = adf_data.as_ref().map(|x| x.1.as_slice());

        // Make sure initial free_theta produces SPD Sigma
        if eval_sem_ll(
            &groups,
            &params,
            &expand_theta(&t_mat, &c_vec, &free_theta),
            n_oy,
            n_ly,
            n_ox,
            n_lx,
            spec.method,
            mean_structure,
            adf_winv_ref,
        )
        .is_none()
        {
            // Fallback safe diagonal starting values
            for (i, pm) in params.iter().enumerate() {
                if matches!(pm.kind, SemParamKind::ExogCov | SemParamKind::MeasErrCov | SemParamKind::StructErrCov) {
                    init_vals[i] = 0.0;
                } else if matches!(pm.kind, SemParamKind::MeasErrVar | SemParamKind::StructErrVar | SemParamKind::ExogVar) {
                    init_vals[i] = init_vals[i].max(0.5);
                }
            }
            let (_, _, f2, _) = build_reparam(&params, &init_vals, &extra_cns);
            free_theta = f2;
        }

        let max_iter = if spec.noestimate {
            0
        } else {
            spec.iterate.unwrap_or(200)
        };
        let tol = spec.tolerance.unwrap_or(1e-7);

        // Compute characteristic parameter scales so BFGS/Newton works uniformly across
        // variables with wildly different magnitudes (e.g. price ~ 1e3, weight2 ~ 1e7, foreign ~ 1).
        let n_free_opt = free_theta.len();
        let mut var_sds: HashMap<String, f64> = HashMap::new();
        for (idx, vn) in obs_vars.iter().enumerate() {
            let sd = groups[0].cov_ml[idx][idx].max(1e-12).sqrt();
            var_sds.insert(vn.clone(), sd);
            var_sds.insert(format!("e.{vn}"), sd);
        }
        let mut p_scales = vec![1.0; n_free_opt];
        for fi in 0..n_free_opt {
            // Find the first parameter driven by free index fi
            let mut sc = free_theta[fi].abs();
            for (i, pm) in params.iter().enumerate() {
                if t_mat[i][fi].abs() > 0.5 {
                    let s_lhs = *var_sds.get(&pm.lhs_var).unwrap_or(&1.0);
                    let s_rhs = *var_sds.get(&pm.rhs_var).unwrap_or(&1.0);
                    let nat = match pm.kind {
                        SemParamKind::MeasurementCoef | SemParamKind::StructuralCoef => s_lhs / s_rhs,
                        SemParamKind::MeasurementCons | SemParamKind::StructuralCons | SemParamKind::ExogMean => s_lhs,
                        SemParamKind::MeasErrVar | SemParamKind::StructErrVar | SemParamKind::ExogVar => s_lhs * s_lhs,
                        SemParamKind::MeasErrCov | SemParamKind::StructErrCov | SemParamKind::ExogCov => s_lhs * s_rhs,
                    };
                    sc = nat.max(sc * 0.1).max(1e-6);
                    break;
                }
            }
            p_scales[fi] = sc;
        }
        let u0: Vec<f64> = (0..n_free_opt).map(|fi| free_theta[fi] / p_scales[fi]).collect();

        let obj_u = |u: &[f64]| -> Option<f64> {
            let ft: Vec<f64> = (0..n_free_opt).map(|fi| u[fi] * p_scales[fi]).collect();
            let th = expand_theta(&t_mat, &c_vec, &ft);
            eval_sem_ll(
                &groups,
                &params,
                &th,
                n_oy,
                n_ly,
                n_ox,
                n_lx,
                spec.method,
                mean_structure,
                adf_winv_ref,
            )
            .map(|(ll, _)| ll)
        };
        let obj = |ft: &[f64]| -> Option<f64> {
            let th = expand_theta(&t_mat, &c_vec, ft);
            eval_sem_ll(
                &groups,
                &params,
                &th,
                n_oy,
                n_ly,
                n_ox,
                n_lx,
                spec.method,
                mean_structure,
                adf_winv_ref,
            )
            .map(|(ll, _)| ll)
        };

        let (opt_free, ll_opt, iterations, converged) = if spec.noestimate {
            let v = obj(&free_theta).unwrap_or(f64::NAN);
            (free_theta.clone(), v, 0, true)
        } else {
            let (u_opt, ll_v, it, conv) = maximize_bfgs(&obj_u, &u0, max_iter, tol);
            let ft_opt: Vec<f64> = (0..n_free_opt).map(|fi| u_opt[fi] * p_scales[fi]).collect();
            (ft_opt, ll_v, it, conv)
        };

        let theta = expand_theta(&t_mat, &c_vec, &opt_free);
        let (_, group_mats) = eval_sem_ll(
            &groups,
            &params,
            &theta,
            n_oy,
            n_ly,
            n_ox,
            n_lx,
            spec.method,
            mean_structure,
            adf_winv_ref,
        )
        .ok_or_else(|| rc_err(430, "convergence not achieved (non-positive-definite covariance)"))?;

        let n_free = opt_free.len();
        let m = params.len();

        let eim_full = compute_eim_full(&groups, &params, &theta, n_oy, n_ly, n_ox, n_lx, mean_structure);
        let info_free = if spec.noestimate || n_free == 0 {
            vec![vec![0.0; n_free]; n_free]
        } else {
            let u_opt: Vec<f64> = (0..n_free).map(|fi| opt_free[fi] / p_scales[fi]).collect();
            let h_u = fd_neg_hess(&obj_u, &u_opt);
            let mut h_ft = vec![vec![0.0; n_free]; n_free];
            for i in 0..n_free {
                for j in 0..n_free {
                    h_ft[i][j] = h_u[i][j] / (p_scales[i] * p_scales[j]);
                }
            }
            h_ft
        };
        let info_full = if n_free > 0 {
            // Embed or compute full Hessian via finite diff on theta where SPD
            let obj_full = |th: &[f64]| -> Option<f64> {
                eval_sem_ll(
                    &groups,
                    &params,
                    th,
                    n_oy,
                    n_ly,
                    n_ox,
                    n_lx,
                    spec.method,
                    mean_structure,
                    adf_winv_ref,
                )
                .map(|(ll, _)| ll)
            };
            fd_neg_hess(&obj_full, &theta)
        } else {
            vec![vec![0.0; m]; m]
        };

        let v_free_oim = if n_free > 0 {
            let scaled_inv = |h_raw: &[Vec<f64>]| -> Option<Vec<Vec<f64>>> {
                let mut d = vec![1.0; n_free];
                for i in 0..n_free {
                    d[i] = if h_raw[i][i].abs() > 1e-30 {
                        1.0 / h_raw[i][i].abs().sqrt()
                    } else {
                        1.0
                    };
                }
                let mut hs = vec![vec![0.0; n_free]; n_free];
                for i in 0..n_free {
                    for j in 0..n_free {
                        hs[i][j] = h_raw[i][j] * d[i] * d[j];
                    }
                }
                let inv_s = invert_matrix(&hs).ok()?;
                let mut v = vec![vec![0.0; n_free]; n_free];
                for i in 0..n_free {
                    for j in 0..n_free {
                        v[i][j] = inv_s[i][j] * d[i] * d[j];
                    }
                }
                Some(v)
            };
            let eim_free = mat_mul(&mat_mul(&mat_t(&t_mat), &eim_full), &t_mat);
            let is_exact_fit = spec.method == SemMethod::Ml
                && groups.iter().zip(group_mats.iter()).all(|(gd, gm)| {
                    let p = gm.sigma.len();
                    (0..p).all(|r| {
                        let diag_ok = (gm.sigma[r][r] - gd.cov_ml[r][r]).abs() <= 1e-4 * gd.cov_ml[r][r].abs().max(1.0);
                        let off_ok = (0..p).all(|c| {
                            let scale = (gd.cov_ml[r][r] * gd.cov_ml[c][c]).max(1e-12).sqrt();
                            (gm.sigma[r][c] - gd.cov_ml[r][c]).abs() <= 1e-4 * scale
                        });
                        let mu_ok = !mean_structure || (gm.mu[r] - gd.means[r]).abs() <= 1e-4 * gd.cov_ml[r][r].max(1.0).sqrt();
                        diag_ok && off_ok && mu_ok
                    })
                });
            if is_exact_fit {
                scaled_inv(&eim_free)
                    .filter(|v| (0..n_free).all(|i| v[i][i] > 0.0 && v[i][i].is_finite()))
                    .or_else(|| scaled_inv(&info_free))
                    .unwrap_or_else(|| {
                        let mut h = eim_free.clone();
                        for i in 0..n_free {
                            h[i][i] += 1e-8 * h[i][i].abs().max(1.0);
                        }
                        scaled_inv(&h).unwrap_or_else(|| vec![vec![0.0; n_free]; n_free])
                    })
            } else {
                scaled_inv(&info_free)
                    .filter(|v| (0..n_free).all(|i| v[i][i] > 0.0 && v[i][i].is_finite()))
                    .or_else(|| scaled_inv(&eim_free))
                    .unwrap_or_else(|| {
                        let mut h = eim_free.clone();
                        for i in 0..n_free {
                            h[i][i] += 1e-8 * h[i][i].abs().max(1.0);
                        }
                        scaled_inv(&h).unwrap_or_else(|| vec![vec![0.0; n_free]; n_free])
                    })
            }
        } else {
            Vec::new()
        };

        let is_xcond = spec.xconditional
            && !spec.noxconditional_explicit
            && n_oy > 0
            && n_ox > 0
            && spec.method == SemMethod::Ml
            && spec.mean_specs.is_empty()
            && spec.var_specs.is_empty()
            && spec.cov_specs.is_empty()
            && extra_cns.is_empty();
        let is_ox_moment_param = |pm: &SemParamMeta| -> bool {
            match pm.kind {
                SemParamKind::ExogMean | SemParamKind::ExogVar => pm.row_idx < n_ox,
                SemParamKind::ExogCov => pm.row_idx < n_ox && pm.col_idx < n_ox,
                _ => false,
            }
        };
        let v_free = if let Some(sd) = svy {
            if !is_ssd && n_free > 0 {
                let mut obs_scores_free: Vec<Vec<f64>> = Vec::new();
                let mut obs_strata: Vec<i64> = Vec::new();
                let mut obs_psus: Vec<i64> = Vec::new();
                for (g, gd) in groups.iter().enumerate() {
                    if let Some(sc_full) = compute_obs_scores_ml(
                        gd,
                        &params,
                        &theta,
                        g,
                        n_oy,
                        n_ly,
                        n_ox,
                        n_lx,
                        mean_structure,
                    ) {
                        for (ri, sf) in sc_full.iter().enumerate() {
                            let orig_r = gd.sample_indices[ri];
                            let mut sfree = vec![0.0; n_free];
                            for j in 0..n_free {
                                let mut val = 0.0;
                                for i in 0..m {
                                    val += t_mat[i][j] * sf[i];
                                }
                                sfree[j] = val;
                            }
                            obs_scores_free.push(sfree);
                            obs_strata.push(sd.strata_ids.get(orig_r).copied().unwrap_or(1));
                            obs_psus.push(sd.psu_ids.get(orig_r).copied().unwrap_or(orig_r as i64));
                        }
                    }
                }
                compute_svy_linearized_vce(
                    &v_free_oim,
                    &obs_scores_free,
                    &obs_strata,
                    &obs_psus,
                    &sd.design_psus,
                )
            } else {
                v_free_oim.clone()
            }
        } else {
            match &spec.vce {
                SemVce::Oim => v_free_oim.clone(),
                SemVce::Eim => {
                    let eim_free = mat_mul(&mat_mul(&mat_t(&t_mat), &eim_full), &t_mat);
                    invert_matrix(&eim_free).unwrap_or_else(|_| v_free_oim.clone())
                }
                SemVce::Opg | SemVce::Robust | SemVce::Cluster(_) | SemVce::Sbentler => {
                    if !is_ssd && n_free > 0 {
                        let is_fw = matches!(spec.weight, Some((WeightKind::FWeight, _)));
                        let is_cl = matches!(spec.vce, SemVce::Cluster(_));
                        // Build cluster-summed scores in free space
                        let mut cluster_scores: HashMap<(usize, i64), (f64, Vec<f64>)> =
                            HashMap::new();
                        for (g, gd) in groups.iter().enumerate() {
                            if let Some(sc_full) = compute_obs_scores_ml(
                                gd,
                                &params,
                                &theta,
                                g,
                                n_oy,
                                n_ly,
                                n_ox,
                                n_lx,
                                mean_structure,
                            ) {
                                for (ri, sf) in sc_full.iter().enumerate() {
                                    let cid = if is_cl {
                                        gd.row_clusters[ri]
                                    } else {
                                        ri as i64
                                    };
                                    let wi = if is_fw && !is_cl {
                                        gd.row_weights[ri]
                                    } else {
                                        1.0
                                    };
                                    let entry = cluster_scores
                                        .entry((g, cid))
                                        .or_insert_with(|| (wi, vec![0.0; n_free]));
                                    for j in 0..n_free {
                                        let mut val = 0.0;
                                        for i in 0..m {
                                            val += t_mat[i][j] * sf[i];
                                        }
                                        entry.1[j] += val;
                                    }
                                }
                            }
                        }
                        let mut meat = vec![vec![0.0; n_free]; n_free];
                        for (wi, u) in cluster_scores.values() {
                            let mult = if is_fw && !is_cl && *wi > 0.0 {
                                1.0 / *wi
                            } else {
                                1.0
                            };
                            for i in 0..n_free {
                                for j in 0..n_free {
                                    meat[i][j] += mult * u[i] * u[j];
                                }
                            }
                        }
                        if matches!(spec.vce, SemVce::Opg) {
                            if is_xcond {
                                let keep: Vec<usize> = (0..n_free)
                                    .filter(|&j| {
                                        !(0..m).any(|i| t_mat[i][j].abs() > 1e-12 && is_ox_moment_param(&params[i]))
                                    })
                                    .collect();
                                let nk = keep.len();
                                let mut sub = vec![vec![0.0; nk]; nk];
                                for a in 0..nk {
                                    for b in 0..nk {
                                        sub[a][b] = meat[keep[a]][keep[b]];
                                    }
                                }
                                if let Ok(si) = invert_matrix(&sub) {
                                    let mut out = vec![vec![0.0; n_free]; n_free];
                                    for a in 0..nk {
                                        for b in 0..nk {
                                            out[keep[a]][keep[b]] = si[a][b];
                                        }
                                    }
                                    out
                                } else {
                                    v_free_oim.clone()
                                }
                            } else {
                                invert_matrix(&meat).unwrap_or_else(|_| v_free_oim.clone())
                            }
                        } else {
                            let k_c = cluster_scores.len() as f64;
                            let n_eff: f64 = if is_fw {
                                groups.iter().map(|g| g.w_sum).sum()
                            } else {
                                n_total as f64
                            };
                            let scale = if k_c > 1.0 && is_cl {
                                k_c / (k_c - 1.0)
                            } else if n_eff > 1.0 {
                                n_eff / (n_eff - 1.0)
                            } else {
                                1.0
                            };
                            let sw = mat_mul(&mat_mul(&v_free_oim, &meat), &v_free_oim);
                            sw.into_iter()
                                .map(|r| r.into_iter().map(|v| v * scale).collect())
                                .collect()
                        }
                    } else {
                        v_free_oim.clone()
                    }
                }
            }
        };

        let mut vce_mat = if n_free > 0 {
            mat_mul(&mat_mul(&t_mat, &v_free), &mat_t(&t_mat))
        } else {
            vec![vec![0.0; m]; m]
        };
        // Under xconditional ML with observed exogenous variables, zero out the
        // conditioned observed-exogenous VCE block unless explicitly constrained.
        let mut n_xcond_params = 0usize;
        if is_xcond {
            for (i, pm) in params.iter().enumerate() {
                if is_ox_moment_param(pm) && !pm.is_fixed {
                    n_xcond_params += 1;
                    for j in 0..m {
                        vce_mat[i][j] = 0.0;
                        vce_mat[j][i] = 0.0;
                    }
                }
            }
        }
        let n_free_eff = n_free.saturating_sub(n_xcond_params);
        let v_modelbased = if n_free > 0 {
            mat_mul(&mat_mul(&t_mat, &v_free_oim), &mat_t(&t_mat))
        } else {
            vec![vec![0.0; m]; m]
        };
        let gradient = if spec.noestimate || m == 0 {
            vec![0.0; m]
        } else {
            let mut g_full = vec![0.0; m];
            if n_free > 0 {
                let mut g_free = vec![0.0; n_free];
                let mut fp_buf = opt_free.clone();
                for fi in 0..n_free {
                    let h = 1e-6 * opt_free[fi].abs().max(1.0);
                    fp_buf[fi] = opt_free[fi] + h;
                    let lp = obj(&fp_buf).unwrap_or(ll_opt);
                    fp_buf[fi] = opt_free[fi] - h;
                    let lm = obj(&fp_buf).unwrap_or(ll_opt);
                    fp_buf[fi] = opt_free[fi];
                    g_free[fi] = (lp - lm) / (2.0 * h);
                }
                for i in 0..m {
                    let mut s = 0.0;
                    for fi in 0..n_free {
                        s += t_mat[i][fi] * g_free[fi];
                    }
                    g_full[i] = s;
                }
            }
            g_full
        };
        let n_clust = if matches!(spec.vce, SemVce::Cluster(_)) && !is_ssd {
            let mut cset: HashSet<(usize, i64)> = HashSet::new();
            for (g, gd) in groups.iter().enumerate() {
                for &cid in &gd.row_clusters {
                    cset.insert((g, cid));
                }
            }
            Some(cset.len())
        } else {
            None
        };
        let n_missing = if is_ssd {
            0
        } else {
            mask.iter()
                .zip(e_sample.iter())
                .filter(|(&mk, &es)| mk && !es)
                .count()
        };

        // Saturated and baseline models & chi2 tests
        let (ll_s, ll_b, df_s, df_b) = match spec.method {
            SemMethod::Ml => compute_sat_and_base_ll_ml(&groups, n_oy, n_ox, mean_structure),
            SemMethod::Mlmv => {
                let mut lls = 0.0;
                let mut llb = 0.0;
                let mut dfs = 0usize;
                let mut dfb = 0usize;
                for gd in &groups {
                    let (ls, _, _) = em_saturated_mlmv(gd, p_obs, None);
                    let (lb, _, _) = em_saturated_mlmv(gd, p_obs, Some(n_oy));
                    lls += ls;
                    llb += lb;
                    dfs += p_obs * (p_obs + 1) / 2 + p_obs;
                    dfb += n_oy + n_ox * (n_ox + 1) / 2 + p_obs;
                }
                (lls, llb, dfs, dfb)
            }
            SemMethod::Adf => {
                let dfs = n_groups * (p_obs * (p_obs + 1) / 2 + if mean_structure { p_obs } else { 0 });
                let dfb = n_groups * (n_oy + n_ox * (n_ox + 1) / 2 + if mean_structure { p_obs } else { 0 });
                (0.0, 0.0, dfs, dfb)
            }
        };

        let df_ms = (df_s as f64 - n_free as f64).max(0.0);
        let df_bs = (df_s as f64 - df_b as f64).max(0.0);
        let is_pw_or_svy = svy.is_some()
            || matches!(spec.weight, Some((WeightKind::PWeight, _)));
        let chi2_scale = if is_pw_or_svy {
            let total_w: f64 = groups.iter().map(|g| g.w_sum).sum();
            if total_w > 0.0 {
                (n_total as f64) / total_w
            } else {
                1.0
            }
        } else {
            1.0
        };
        let chi2_ms = if spec.method == SemMethod::Adf {
            (-2.0 * ll_opt).max(0.0)
        } else {
            (2.0 * (ll_s - ll_opt) * chi2_scale).max(0.0)
        };
        let p_ms = if df_ms > 0.0 {
            chi2_sf(chi2_ms, df_ms)
        } else {
            f64::NAN
        };
        let chi2_bs = (2.0 * (ll_s - ll_b) * chi2_scale).max(0.0);
        let p_bs = if df_bs > 0.0 {
            chi2_sf(chi2_bs, df_bs)
        } else {
            f64::NAN
        };

        // Satorra-Bentler scaled chi-squared (if vce(sbentler))
        let (chi2_ms_sb, p_ms_sb, chi2_bs_sb, p_bs_sb, c_sb) =
            if matches!(spec.vce, SemVce::Sbentler) && !is_ssd && df_ms > 0.0 {
                let (c, chi_sb) =
                    compute_sbentler_scaled(&groups, &params, &theta, &t_mat, &v_free_oim, n_oy, n_ly, n_ox, n_lx, mean_structure, chi2_ms, df_ms);
                let p_sb = chi2_sf(chi_sb, df_ms);
                (Some(chi_sb), Some(p_sb), Some(chi2_bs / c.max(1e-6)), Some(chi2_sf(chi2_bs / c.max(1e-6), df_bs)), Some(c))
            } else {
                (None, None, None, None, None)
            };

        let (theta_std, vce_std) = compute_standardized_vce(
            &params,
            &theta,
            &vce_mat,
            n_oy,
            n_ly,
            n_ox,
            n_lx,
            n_groups,
            spec.xconditional && n_oy > 0 && n_ox > 0,
        );
        let cd = if !group_mats.is_empty() {
            compute_cd(&group_mats[0], &groups[0], n_oy, n_ox)
        } else {
            0.0
        };

        let svy_info = svy.map(|sd| {
            let mut strata_set = HashSet::new();
            for &(h, _c) in &sd.design_psus {
                strata_set.insert(h);
            }
            let mut pop_size = 0.0;
            for (ri, &keep) in e_sample.iter().enumerate() {
                if !keep {
                    continue;
                }
                pop_size += sd.weights.get(ri).copied().unwrap_or(1.0);
            }
            let ns = strata_set.len().max(1);
            let np = sd.design_psus.len().max(1);
            (ns, np, pop_size, np.saturating_sub(ns))
        });
        Ok(SemFitResult {
            spec,
            oy_vars,
            ox_vars,
            ly_vars,
            lx_vars,
            obs_vars,
            endog_vars,
            exog_vars,
            groups,
            params,
            theta,
            vce_mat,
            v_modelbased,
            theta_std,
            vce_std,
            gradient,
            t_mat,
            c_vec,
            free_theta: opt_free,
            group_mats,
            info_free,
            info_full,
            eim_full,
            n_total,
            n_free,
            rank: n_free_eff,
            n_clust,
            n_missing,
            ll: ll_opt,
            ll_s,
            ll_b,
            chi2_ms,
            df_ms,
            p_ms,
            chi2_bs,
            df_bs,
            p_bs,
            chi2_ms_sb,
            p_ms_sb,
            chi2_bs_sb,
            p_bs_sb,
            c_sb,
            cd,
            critvalue: if df_ms >= 0.0 { -ll_opt } else { 0.0 },
            df_b: df_b as f64,
            df_s: df_s as f64,
            critvalue_b: if df_bs >= 0.0 { -ll_b } else { 0.0 },
            critvalue_s: if df_s > 0 { -ll_s } else { 0.0 },
            iterations,
            converged,
            mean_structure,
            is_ssd,
            e_sample,
            cns_notes: Vec::new(),
            cns_mat,
            svy_info,
        })
    }

    fn build_groups_from_raw(
        ds: &Dataset,
        mask: &[bool],
        obs_vars: &[String],
        spec: &SemModelSpec,
        svy: Option<&SvySemDesign>,
    ) -> Result<(Vec<SemGroupData>, Vec<bool>), String> {
        let p = obs_vars.len();
        let cols: Vec<usize> = obs_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;
        let g_col = if let Some(ref gv) = spec.group_var {
            Some(ds.column_index(gv)?)
        } else {
            None
        };
        let w_col = if let Some((kind, ref wvar)) = spec.weight {
            Some((ds.column_index(wvar)?, kind))
        } else {
            None
        };
        let c_col = if let SemVce::Cluster(ref cv) = spec.vce {
            Some(ds.column_index(cv)?)
        } else {
            None
        };

        let mut e_sample = vec![false; ds.row_count()];
        let mut group_order: Vec<i64> = Vec::new();
        let mut group_rows: HashMap<i64, Vec<(usize, Vec<Option<f64>>, f64, i64)>> = HashMap::new();

        for (ri, row) in ds.rows.iter().enumerate() {
            if !mask[ri] {
                continue;
            }
            let gid = if let Some(gc) = g_col {
                match cell_f64(&row[gc]) {
                    Some(v) => v.round() as i64,
                    None => continue,
                }
            } else {
                1
            };
            if !spec.select_groups.is_empty() && !spec.select_groups.contains(&gid) {
                continue;
            }
            if let Some(sd) = svy {
                if let Some(ref sm) = sd.subpop_mask {
                    if !sm.get(ri).copied().unwrap_or(false) {
                        continue;
                    }
                }
            }
            let wt = if let Some(sd) = svy {
                let w = sd.weights.get(ri).copied().unwrap_or(0.0);
                if w > 0.0 && w.is_finite() {
                    w
                } else {
                    continue;
                }
            } else if let Some((wc, kind)) = w_col {
                match cell_f64(&row[wc]) {
                    Some(v) if v <= 0.0 => {
                        return Err(rc_err(402, "negative or zero weights encountered"));
                    }
                    Some(v)
                        if matches!(kind, WeightKind::FWeight)
                            && (v - v.round()).abs() > 1e-6 =>
                    {
                        return Err(rc_err(401, "may not use noninteger frequency weights"));
                    }
                    Some(v) => v,
                    None => continue,
                }
            } else {
                1.0
            };
            let cid = if let Some(cc) = c_col {
                match cell_f64(&row[cc]) {
                    Some(v) => v.round() as i64,
                    None => continue,
                }
            } else {
                ri as i64
            };
            let vals: Vec<Option<f64>> = cols.iter().map(|&c| cell_f64(&row[c])).collect();
            let n_present = vals.iter().filter(|v| v.is_some()).count();
            let keep = if spec.method == SemMethod::Mlmv {
                n_present > 0
            } else {
                n_present == p
            };
            if !keep {
                continue;
            }
            e_sample[ri] = true;
            if !group_rows.contains_key(&gid) {
                group_order.push(gid);
            }
            group_rows.entry(gid).or_default().push((ri, vals, wt, cid));
        }
        group_order.sort();

        let mut groups = Vec::with_capacity(group_order.len());
        for gid in group_order {
            let entries = &group_rows[&gid];
            let n_obs = if let Some((_, WeightKind::FWeight)) = w_col {
                entries.iter().map(|x| x.2.round() as usize).sum()
            } else {
                entries.len()
            };
            let raw_w_sum: f64 = entries.iter().map(|x| x.2).sum();
            let aw_scale = if matches!(w_col, Some((_, WeightKind::AWeight))) && raw_w_sum > 0.0 {
                (entries.len() as f64) / raw_w_sum
            } else {
                1.0
            };
            let w_sum: f64 = raw_w_sum * aw_scale;
            let mut raw_rows = Vec::with_capacity(entries.len());
            let mut row_weights = Vec::with_capacity(entries.len());
            let mut row_clusters = Vec::with_capacity(entries.len());
            let mut sample_indices = Vec::with_capacity(entries.len());
            let mut mlmv_map: HashMap<Vec<usize>, Vec<(usize, Vec<f64>, f64)>> = HashMap::new();
            let mut mlmv_order: Vec<Vec<usize>> = Vec::new();

            for (ri, vals, wt, cid) in entries {
                let wt_eff = wt * aw_scale;
                if spec.method == SemMethod::Mlmv {
                    let obs_cols: Vec<usize> = vals
                        .iter()
                        .enumerate()
                        .filter_map(|(j, v)| v.map(|_| j))
                        .collect();
                    let present_vals: Vec<f64> = vals.iter().filter_map(|&v| v).collect();
                    if !mlmv_map.contains_key(&obs_cols) {
                        mlmv_order.push(obs_cols.clone());
                    }
                    mlmv_map
                        .entry(obs_cols)
                        .or_default()
                        .push((*ri, present_vals, wt_eff));
                }
                let dense: Vec<f64> = vals.iter().map(|v| v.unwrap_or(f64::NAN)).collect();
                raw_rows.push(dense);
                row_weights.push(wt_eff);
                row_clusters.push(*cid);
                sample_indices.push(*ri);
            }

            // Compute means and cov (for MLMV use pairwise/available means for init)
            let mut means = vec![0.0; p];
            let mut m_w = vec![0.0; p];
            for (ri, r) in raw_rows.iter().enumerate() {
                let w = row_weights[ri];
                for j in 0..p {
                    if r[j].is_finite() {
                        means[j] += w * r[j];
                        m_w[j] += w;
                    }
                }
            }
            for j in 0..p {
                if m_w[j] > 0.0 {
                    means[j] /= m_w[j];
                }
            }
            let mut cov_ml = vec![vec![0.0; p]; p];
            let mut c_w = vec![vec![0.0; p]; p];
            for (ri, r) in raw_rows.iter().enumerate() {
                let w = row_weights[ri];
                for i in 0..p {
                    if !r[i].is_finite() {
                        continue;
                    }
                    let di = r[i] - means[i];
                    for j in 0..=i {
                        if !r[j].is_finite() {
                            continue;
                        }
                        cov_ml[i][j] += w * di * (r[j] - means[j]);
                        c_w[i][j] += w;
                    }
                }
            }
            let mut cov_unbiased = vec![vec![0.0; p]; p];
            for i in 0..p {
                for j in 0..=i {
                    let denom = c_w[i][j].max(1.0);
                    let v = cov_ml[i][j] / denom;
                    cov_ml[i][j] = v;
                    cov_ml[j][i] = v;
                    let u = if denom > 1.0 { v * denom / (denom - 1.0) } else { v };
                    cov_unbiased[i][j] = u;
                    cov_unbiased[j][i] = u;
                }
            }

            let mut mlmv_patterns = Vec::new();
            for obs_cols in mlmv_order {
                let list = &mlmv_map[&obs_cols];
                let pm = obs_cols.len();
                let pn = list.len();
                let pw: f64 = list.iter().map(|x| x.2).sum();
                let mut pm_mean = vec![0.0; pm];
                let mut p_rows = Vec::with_capacity(pn);
                let mut p_ws = Vec::with_capacity(pn);
                let mut p_idx = Vec::with_capacity(pn);
                for (orig, vals, wt) in list {
                    for j in 0..pm {
                        pm_mean[j] += wt * vals[j];
                    }
                    p_rows.push(vals.clone());
                    p_ws.push(*wt);
                    p_idx.push(*orig);
                }
                for j in 0..pm {
                    pm_mean[j] /= pw;
                }
                let mut pm_cov = vec![vec![0.0; pm]; pm];
                for (ri, r) in p_rows.iter().enumerate() {
                    let w = p_ws[ri];
                    for a in 0..pm {
                        let da = r[a] - pm_mean[a];
                        for b in 0..=a {
                            pm_cov[a][b] += w * da * (r[b] - pm_mean[b]);
                        }
                    }
                }
                for a in 0..pm {
                    for b in 0..=a {
                        let v = pm_cov[a][b] / pw;
                        pm_cov[a][b] = v;
                        pm_cov[b][a] = v;
                    }
                }
                mlmv_patterns.push(MlmvPattern {
                    obs_cols,
                    n_obs: pn,
                    w_sum: pw,
                    means: pm_mean,
                    cov_ml: pm_cov,
                    raw_rows: p_rows,
                    row_weights: p_ws,
                    sample_indices: p_idx,
                });
            }

            groups.push(SemGroupData {
                group_id: gid,
                group_label: gid.to_string(),
                n_obs,
                w_sum,
                has_means: true,
                means,
                cov_ml,
                cov_unbiased,
                raw_rows,
                row_weights,
                row_clusters,
                sample_indices,
                mlmv_patterns,
                is_ssd: false,
                is_corr_only: false,
            });
        }
        Ok((groups, e_sample))
    }

    fn apply_from_spec(
        from_s: &str,
        params: &[SemParamMeta],
        init_vals: &mut [f64],
        lookup_mat: &impl Fn(&str) -> Option<StataMatrix>,
    ) {
        let pnames: Vec<String> = params.iter().map(|p| p.name.clone()).collect();
        apply_from_spec_by_names(from_s, &pnames, init_vals, lookup_mat);
    }

    pub(crate) fn apply_from_spec_by_names(
        from_s: &str,
        param_names: &[String],
        init_vals: &mut [f64],
        lookup_mat: &impl Fn(&str) -> Option<StataMatrix>,
    ) {
        let mut parts = from_s.splitn(2, ',');
        let main = parts.next().unwrap_or("").trim();
        let skip = parts
            .next()
            .map(|o| o.to_ascii_lowercase().contains("skip"))
            .unwrap_or(false);
        if let Some(m) = lookup_mat(main) {
            if m.rows == 1 {
                let mut matched = 0usize;
                for (j, val) in m.data.iter().enumerate() {
                    let eq = m.col_eqs.get(j).map(|s| s.as_str()).unwrap_or("");
                    let col = m.col_names.get(j).map(|s| s.as_str()).unwrap_or("");
                    let full = if !eq.is_empty() && eq != "_" {
                        format!("{eq}:{col}")
                    } else {
                        col.to_string()
                    };
                    if let Some(pi) = param_names.iter().position(|n| n == &full || n == col) {
                        init_vals[pi] = *val;
                        matched += 1;
                    }
                }
                if matched == 0 && !skip && m.cols == param_names.len() {
                    init_vals[..m.cols].copy_from_slice(&m.data[..m.cols]);
                }
            }
            return;
        }
        // Parse named initial values: `x1:X = 0.8 x2:X = 0.5`
        for tok in main.split_whitespace() {
            if let Some((lhs, rhs)) = tok.split_once('=') {
                if let Ok(v) = rhs.trim().parse::<f64>() {
                    let key = lhs
                        .trim()
                        .strip_prefix("_b[")
                        .and_then(|s| s.strip_suffix(']'))
                        .unwrap_or(lhs.trim());
                    if let Some(pi) = param_names.iter().position(|n| n == key) {
                        init_vals[pi] = v;
                    }
                }
            }
        }
    }

    pub fn build_sem_r_table(fit: &SemFitResult, opts: &SemModelSpec) -> StataMatrix {
        let use_std = opts.standardized;
        let coefs = if use_std { &fit.theta_std } else { &fit.theta };
        let vce = if use_std { &fit.vce_std } else { &fit.vce_mat };
        let level = opts.level;
        let svy_df = fit.svy_info.and_then(|(_, _, _, df)| if df > 0 { Some(df as f64) } else { None });
        let crit = if let Some(df) = svy_df {
            crate::regression::t_inv_two_sided(1.0 - level / 100.0, df)
        } else {
            normal_inv_cdf(0.5 + level / 200.0)
        };
        let m = fit.params.len();
        let mut flat = vec![f64::NAN; 9 * m];
        for i in 0..m {
            let b = coefs[i];
            let se = vce[i][i].max(0.0).sqrt();
            flat[i] = b;
            flat[m + i] = if se > 0.0 { se } else { f64::NAN };
            if se > 0.0 {
                let z = b / se;
                flat[2 * m + i] = z;
                flat[3 * m + i] = if let Some(df) = svy_df {
                    crate::regression::t_two_sided_p(z.abs(), df)
                } else {
                    2.0 * (1.0 - normal_cdf(z.abs()))
                };
                flat[4 * m + i] = b - crit * se;
                flat[5 * m + i] = b + crit * se;
            }
            flat[6 * m + i] = svy_df.unwrap_or(f64::NAN);
            flat[7 * m + i] = crit;
            flat[8 * m + i] = 0.0;
        }
        let col_names: Vec<String> = fit.params.iter().map(|p| p.col.clone()).collect();
        let col_eqs: Vec<String> = fit.params.iter().map(|p| p.eq.clone()).collect();
        StataMatrix {
            rows: 9,
            cols: m,
            data: flat,
            row_names: vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
                .into_iter()
                .map(|s| s.to_string())
                .collect(),
            row_eqs: vec![String::new(); 9],
            col_names,
            col_eqs,
        }
    }

    pub fn print_sem_result(fit: &SemFitResult, opts: &SemModelSpec) {
        let use_std = opts.standardized;
        let coefs = if use_std { &fit.theta_std } else { &fit.theta };
        let vce = if use_std { &fit.vce_std } else { &fit.vce_mat };
        let level = opts.level;
        let svy_df = fit.svy_info.and_then(|(_, _, _, df)| if df > 0 { Some(df as f64) } else { None });
        let zcrit = if let Some(df) = svy_df {
            crate::regression::t_inv_two_sided(1.0 - level / 100.0, df)
        } else {
            normal_inv_cdf(0.5 + level / 200.0)
        };

        if !opts.noheader {
            let est_lbl = match fit.spec.method {
                SemMethod::Ml => "Maximum likelihood",
                SemMethod::Mlmv => "Maximum likelihood with missing values",
                SemMethod::Adf => "Asymptotic distribution free",
            };
            println!();
            println!(
                "{:<48} Number of obs = {:>10}",
                "Structural equation model", fit.n_total
            );
            println!("Estimation method: {est_lbl}");
            println!();
            if fit.spec.method == SemMethod::Adf {
                println!("Discrepancy   = {:>12.7}", -fit.ll * 2.0 / fit.n_total as f64);
            } else {
                println!("Log likelihood = {:>12.4}", fit.ll);
            }
        }

        if !opts.notable {
            let vce_lbl = if fit.svy_info.is_some() {
                "Linearized"
            } else {
                match &fit.spec.vce {
                    SemVce::Oim => "OIM",
                    SemVce::Eim => "EIM",
                    SemVce::Opg => "OPG",
                    SemVce::Robust | SemVce::Cluster(_) => "Robust",
                    SemVce::Sbentler => "Satorra-Bentler",
                }
            };
            let hdr_coef = if use_std { "Std. coef." } else { "Coefficient" };
            let (stat_hdr, p_hdr) = if svy_df.is_some() { ("t", "P>|t|") } else { ("z", "P>|z|") };
            println!("------------------------------------------------------------------------------");
            println!(
                "{:<16} | {:>11} {:>10} {:>7} {:>6} {:>11} {:>11}",
                "",
                hdr_coef,
                format!("{vce_lbl} std. err."),
                stat_hdr,
                p_hdr,
                format!("[{level:.0}% conf."),
                "interval]"
            );
            println!("-----------------+------------------------------------------------------------");

            let mut cur_section = String::new();
            let mut cur_eq = String::new();
            let mut cur_grp = usize::MAX;

            // Print Structural first, then Measurement, then mean/var/cov (matching Stata 19)
            let mut order: Vec<usize> = (0..fit.params.len()).collect();
            let by_parm = opts.byparm && fit.groups.len() > 1;
            if by_parm {
                // Keep first-appearance order of each (bucket, lhs, rhs), grouping all groups together
                let mut key_first: HashMap<(u8, String, String), usize> = HashMap::new();
                for &i in &order {
                    let pm = &fit.params[i];
                    let bucket = match pm.kind {
                        SemParamKind::StructuralCoef | SemParamKind::StructuralCons => 0,
                        SemParamKind::MeasurementCoef | SemParamKind::MeasurementCons => 1,
                        SemParamKind::ExogMean => 2,
                        SemParamKind::MeasErrVar | SemParamKind::StructErrVar | SemParamKind::ExogVar => 3,
                        SemParamKind::MeasErrCov | SemParamKind::StructErrCov | SemParamKind::ExogCov => 4,
                    };
                    let k = (bucket, pm.lhs_var.clone(), pm.rhs_var.clone());
                    key_first.entry(k).or_insert(i);
                }
                order.sort_by_key(|&i| {
                    let pm = &fit.params[i];
                    let bucket = match pm.kind {
                        SemParamKind::StructuralCoef | SemParamKind::StructuralCons => 0,
                        SemParamKind::MeasurementCoef | SemParamKind::MeasurementCons => 1,
                        SemParamKind::ExogMean => 2,
                        SemParamKind::MeasErrVar | SemParamKind::StructErrVar | SemParamKind::ExogVar => 3,
                        SemParamKind::MeasErrCov | SemParamKind::StructErrCov | SemParamKind::ExogCov => 4,
                    };
                    let k = (bucket, pm.lhs_var.clone(), pm.rhs_var.clone());
                    (bucket, key_first[&k], pm.group)
                });
            } else {
                order.sort_by_key(|&i| {
                    let pm = &fit.params[i];
                    let bucket = match pm.kind {
                        SemParamKind::StructuralCoef | SemParamKind::StructuralCons => 0,
                        SemParamKind::MeasurementCoef | SemParamKind::MeasurementCons => 1,
                        SemParamKind::ExogMean => 2,
                        SemParamKind::MeasErrVar | SemParamKind::StructErrVar | SemParamKind::ExogVar => 3,
                        SemParamKind::MeasErrCov | SemParamKind::StructErrCov | SemParamKind::ExogCov => 4,
                    };
                    (pm.group, bucket, i)
                });
            }

            let mut cur_parm_hdr = String::new();
            for i in order {
                let pm = &fit.params[i];
                let sec = match pm.kind {
                    SemParamKind::StructuralCoef | SemParamKind::StructuralCons => "Structural",
                    SemParamKind::MeasurementCoef | SemParamKind::MeasurementCons => "Measurement",
                    _ => "",
                };
                let is_aux = matches!(
                    pm.kind,
                    SemParamKind::ExogMean
                        | SemParamKind::MeasErrVar
                        | SemParamKind::StructErrVar
                        | SemParamKind::ExogVar
                        | SemParamKind::MeasErrCov
                        | SemParamKind::StructErrCov
                        | SemParamKind::ExogCov
                );
                if !by_parm && fit.groups.len() > 1 && pm.group != cur_grp {
                    cur_grp = pm.group;
                    cur_section.clear();
                    cur_eq.clear();
                    println!("Group: {:<9} |", fit.groups[pm.group].group_id);
                }
                if !sec.is_empty() && sec != cur_section {
                    cur_section = sec.to_string();
                    cur_eq.clear();
                    cur_parm_hdr.clear();
                    println!("{sec:<16} |");
                }
                let b = coefs[i];
                let se = vce[i][i].max(0.0).sqrt();
                let z_str = if se > 0.0 && !pm.is_fixed {
                    let z = b / se;
                    let pv = if let Some(df) = svy_df {
                        crate::regression::t_two_sided_p(z.abs(), df)
                    } else {
                        2.0 * (1.0 - normal_cdf(z.abs()))
                    };
                    let lo = b - zcrit * se;
                    let hi = b + zcrit * se;
                    format!("{:>10.7} {:>7.2} {:>6.3} {:>11.7} {:>11.7}", se, z, pv, lo, hi)
                } else if se > 0.0 {
                    let lo = b - zcrit * se;
                    let hi = b + zcrit * se;
                    format!("{:>10.7} {:>7} {:>6} {:>11.7} {:>11.7}", se, "", "", lo, hi)
                } else if !pm.is_fixed
                    && matches!(
                        pm.kind,
                        SemParamKind::ExogMean | SemParamKind::ExogVar | SemParamKind::ExogCov
                    )
                {
                    String::new()
                } else {
                    "(constrained)".to_string()
                };

                if is_aux {
                    let lbl = match pm.kind {
                        SemParamKind::ExogMean => format!("mean({})", pm.lhs_var),
                        SemParamKind::MeasErrVar | SemParamKind::StructErrVar | SemParamKind::ExogVar => {
                            format!("var({})", pm.lhs_var)
                        }
                        _ => format!("cov({},{})", pm.lhs_var, pm.rhs_var),
                    };
                    if by_parm {
                        if lbl != cur_parm_hdr {
                            cur_parm_hdr = lbl.clone();
                            println!("{lbl:<16} |");
                        }
                        let g_lbl = &fit.groups[pm.group].group_id;
                        if opts.coeflegend {
                            println!("{g_lbl:>16} | {:>11.7}  _b[{}]", b, pm.name);
                        } else {
                            println!("{g_lbl:>16} | {:>11.7} {}", b, z_str);
                        }
                    } else if opts.coeflegend {
                        println!("{lbl:<16} | {:>11.7}  _b[{}]", b, pm.name);
                    } else {
                        println!("{lbl:<16} | {:>11.7} {}", b, z_str);
                    }
                } else {
                    if pm.lhs_var != cur_eq {
                        cur_eq = pm.lhs_var.clone();
                        cur_parm_hdr.clear();
                        println!("  {:<14} |", cur_eq);
                    }
                    if by_parm {
                        if pm.rhs_var != cur_parm_hdr {
                            cur_parm_hdr = pm.rhs_var.clone();
                            println!("    {:<12} |", pm.rhs_var);
                        }
                        let g_lbl = &fit.groups[pm.group].group_id;
                        if opts.coeflegend {
                            println!("{g_lbl:>16} | {:>11.7}  _b[{}]", b, pm.name);
                        } else {
                            println!("{g_lbl:>16} | {:>11.7} {}", b, z_str);
                        }
                    } else {
                        let row_lbl = &pm.rhs_var;
                        if opts.coeflegend {
                            println!("{:>16} | {:>11.7}  _b[{}]", row_lbl, b, pm.name);
                        } else {
                            println!("{:>16} | {:>11.7} {}", row_lbl, b, z_str);
                        }
                    }
                }
            }
            println!("------------------------------------------------------------------------------");
        }

        if !opts.nofootnote {
            if let (Some(csb), Some(psb)) = (fit.chi2_ms_sb, fit.p_ms_sb) {
                println!(
                    "Satorra-Bentler scaled test: chi2({:.0}) = {:.2}   Prob > chi2 = {:.4}",
                    fit.df_ms, csb, psb
                );
            }
            let lbl = if fit.spec.method == SemMethod::Adf {
                "Goodness-of-fit test"
            } else {
                "LR test of model vs. saturated"
            };
            println!(
                "{lbl}: chi2({:.0}) = {:.2}   Prob > chi2 = {:.4}",
                fit.df_ms, fit.chi2_ms, fit.p_ms
            );
        }
    }

fn parse_user_constraints(
    raw_constraints: &[(usize, String)],
    params: &[SemParamMeta],
) -> Result<Vec<(Vec<f64>, f64)>, String> {
    let pnames: Vec<(String, String, String)> = params
        .iter()
        .map(|p| (p.name.clone(), p.eq.clone(), p.col.clone()))
        .collect();
    parse_user_constraints_by_names(raw_constraints, &pnames)
}

pub(crate) fn parse_user_constraints_by_names(
    raw_constraints: &[(usize, String)],
    param_names: &[(String, String, String)],
) -> Result<Vec<(Vec<f64>, f64)>, String> {
    let m = param_names.len();
    let mut out = Vec::new();
    let find_p = |tok: &str| -> Option<usize> {
        let t = tok.trim();
        let inner = t
            .strip_prefix("_b[")
            .and_then(|s| s.strip_suffix(']'))
            .unwrap_or(t);
        param_names.iter().position(|(name, eq, col)| {
            name == inner || format!("[{eq}]{col}") == inner || format!("{eq}:{col}") == inner
        })
    };
    let parse_linear_side = |side: &str, row: &mut [f64], rhs_val: &mut f64, side_sign: f64| -> Result<(), String> {
        let s = side.trim();
        if s.is_empty() {
            return Err(rc_err(198, "empty side in constraint"));
        }
        // Split top-level '+' and '-' outside brackets/parens
        let mut terms: Vec<(f64, String)> = Vec::new();
        let mut cur = String::new();
        let mut cur_sign = 1.0f64;
        let mut depth = 0usize;
        for ch in s.chars() {
            match ch {
                '[' | '(' => {
                    depth += 1;
                    cur.push(ch);
                }
                ']' | ')' => {
                    depth = depth.saturating_sub(1);
                    cur.push(ch);
                }
                '+' | '-' if depth == 0 && !cur.trim().is_empty() => {
                    terms.push((cur_sign, cur.trim().to_string()));
                    cur.clear();
                    cur_sign = if ch == '-' { -1.0 } else { 1.0 };
                }
                '+' | '-' if depth == 0 && cur.trim().is_empty() => {
                    if ch == '-' {
                        cur_sign = -cur_sign;
                    }
                }
                _ => cur.push(ch),
            }
        }
        if !cur.trim().is_empty() {
            terms.push((cur_sign, cur.trim().to_string()));
        }
        if terms.is_empty() {
            return Err(rc_err(198, format!("invalid constraint expression '{side}'")));
        }
        for (tsign, raw_t) in terms {
            let eff_sign = side_sign * tsign;
            if let Ok(c) = raw_t.parse::<f64>() {
                *rhs_val -= eff_sign * c;
                continue;
            }
            let (coef, pname) = if let Some((a, b)) = raw_t.split_once('*') {
                if let Ok(c) = a.trim().parse::<f64>() {
                    (c, b.trim())
                } else if let Ok(c) = b.trim().parse::<f64>() {
                    (c, a.trim())
                } else {
                    return Err(rc_err(198, format!("invalid constraint term '{raw_t}'")));
                }
            } else {
                (1.0, raw_t.as_str())
            };
            let idx = find_p(pname)
                .ok_or_else(|| rc_err(111, format!("parameter '{pname}' not found in constraint")))?;
            row[idx] += eff_sign * coef;
        }
        Ok(())
    };
    for (id, expr) in raw_constraints {
        let Some((lhs, rhs)) = expr.split_once('=') else {
            return Err(rc_err(198, format!("constraint {id} must contain '='")));
        };
        let mut row = vec![0.0; m];
        let mut rhs_val = 0.0;
        parse_linear_side(lhs, &mut row, &mut rhs_val, 1.0)?;
        parse_linear_side(rhs, &mut row, &mut rhs_val, -1.0)?;
        out.push((row, rhs_val));
    }
    Ok(out)
}

fn build_groups_from_ssd(
    ssd: &SsdData,
    obs_vars: &[String],
    spec: &SemModelSpec,
) -> Result<Vec<SemGroupData>, String> {
    let p = obs_vars.len();
    let idx: Vec<usize> = obs_vars
        .iter()
        .map(|v| {
            ssd.vars
                .iter()
                .position(|sv| sv == v)
                .ok_or_else(|| rc_err(111, format!("variable {v} not found in SSD")))
        })
        .collect::<Result<Vec<_>, _>>()?;

    let mut groups = Vec::new();
    for (gi, grp) in ssd.groups.iter().enumerate() {
        if !spec.select_groups.is_empty() && !spec.select_groups.contains(&grp.group_id) {
            continue;
        }
        let n_obs = grp
            .n_obs
            .ok_or_else(|| rc_err(459, "observations not set in SSD"))?;
        let full_cov_ml = ssd.group_cov_ml(gi, spec.nm1)?;
        let full_cov_u = ssd.group_cov_unbiased(gi)?;
        let mut cov_ml = vec![vec![0.0; p]; p];
        let mut cov_unbiased = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                cov_ml[i][j] = full_cov_ml[idx[i]][idx[j]];
                cov_unbiased[i][j] = full_cov_u[idx[i]][idx[j]];
            }
        }
        let has_means = grp.has_means;
        let means: Vec<f64> = if has_means {
            idx.iter().map(|&k| grp.means[k]).collect()
        } else {
            vec![0.0; p]
        };
        let is_corr_only = grp.cc_kind == "corr" && !grp.has_vs;
        groups.push(SemGroupData {
            group_id: grp.group_id,
            group_label: grp.group_id.to_string(),
            n_obs,
            w_sum: n_obs as f64,
            has_means,
            means,
            cov_ml,
            cov_unbiased,
            raw_rows: Vec::new(),
            row_weights: Vec::new(),
            row_clusters: Vec::new(),
            sample_indices: Vec::new(),
            mlmv_patterns: Vec::new(),
            is_ssd: true,
            is_corr_only,
        });
    }
    // Pool multi-group SSD into a single group when group() is not specified (Example 20)
    if groups.len() > 1 && spec.group_var.is_none() {
        let total_n: usize = groups.iter().map(|g| g.n_obs).sum();
        let w_tot = total_n as f64;
        let has_means = groups.iter().all(|g| g.has_means);
        let mut pooled_means = vec![0.0; p];
        if has_means {
            for g in &groups {
                for j in 0..p {
                    pooled_means[j] += g.w_sum * g.means[j];
                }
            }
            for j in 0..p {
                pooled_means[j] /= w_tot;
            }
        }
        let mut pooled_cov_ml = vec![vec![0.0; p]; p];
        for g in &groups {
            for i in 0..p {
                let di = if has_means { g.means[i] - pooled_means[i] } else { 0.0 };
                for j in 0..p {
                    let dj = if has_means { g.means[j] - pooled_means[j] } else { 0.0 };
                    pooled_cov_ml[i][j] += g.w_sum * (g.cov_ml[i][j] + di * dj);
                }
            }
        }
        let mut pooled_cov_u = vec![vec![0.0; p]; p];
        let denom_u = if total_n > 1 { (total_n - 1) as f64 } else { 1.0 };
        for i in 0..p {
            for j in 0..p {
                pooled_cov_ml[i][j] /= w_tot;
                pooled_cov_u[i][j] = pooled_cov_ml[i][j] * w_tot / denom_u;
            }
        }
        return Ok(vec![SemGroupData {
            group_id: 1,
            group_label: "1".to_string(),
            n_obs: total_n,
            w_sum: w_tot,
            has_means,
            means: pooled_means,
            cov_ml: pooled_cov_ml,
            cov_unbiased: pooled_cov_u,
            raw_rows: Vec::new(),
            row_weights: Vec::new(),
            row_clusters: Vec::new(),
            sample_indices: Vec::new(),
            mlmv_patterns: Vec::new(),
            is_ssd: true,
            is_corr_only: groups.iter().any(|g| g.is_corr_only),
        }]);
    }
    Ok(groups)
}

fn expand_ginvariant(opt: &Option<Vec<String>>, n_groups: usize) -> HashSet<String> {
    let mut s = HashSet::new();
    if n_groups <= 1 {
        return s;
    }
    let list = match opt {
        None => vec!["mcoef".to_string(), "mcons".to_string()],
        Some(v) => v.clone(),
    };
    for tok in list {
        match tok.as_str() {
            "none" | "non" => {
                s.clear();
                return s;
            }
            "all" => {
                for k in [
                    "mcoef", "mcons", "scoef", "scons", "merrvar", "serrvar", "merrcov", "serrcov",
                    "meanex", "covex",
                ] {
                    s.insert(k.to_string());
                }
            }
            "coef" => {
                s.insert("mcoef".to_string());
                s.insert("scoef".to_string());
            }
            "cons" => {
                s.insert("mcons".to_string());
                s.insert("scons".to_string());
            }
            "errvar" => {
                s.insert("merrvar".to_string());
                s.insert("serrvar".to_string());
            }
            "errcov" => {
                s.insert("merrcov".to_string());
                s.insert("serrcov".to_string());
            }
            other => {
                s.insert(other.to_string());
            }
        }
    }
    s
}

/// Satorra-Bentler (1994) scaling factor c = tr(U * Gamma) / df_ms (supports single and multiple groups).
fn compute_sbentler_scaled(
    groups: &[SemGroupData],
    params: &[SemParamMeta],
    theta: &[f64],
    t_mat: &[Vec<f64>],
    _v_free_oim: &[Vec<f64>],
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
    mean_structure: bool,
    chi2_ms: f64,
    df_ms: f64,
) -> (f64, f64) {
    let n_groups = groups.len();
    if n_groups == 0 {
        return (1.0, chi2_ms);
    }
    let total_w: f64 = groups.iter().map(|g| g.w_sum).sum::<f64>().max(1.0);
    let n_free = if t_mat.is_empty() { 0 } else { t_mat[0].len() };
    let m = params.len();

    let mut group_dims = Vec::with_capacity(n_groups);
    let mut offsets = Vec::with_capacity(n_groups);
    let mut total_dim = 0usize;
    for gd in groups {
        let p = gd.cov_ml.len();
        let nv = p * (p + 1) / 2;
        let dim = nv + if mean_structure { p } else { 0 };
        offsets.push(total_dim);
        group_dims.push((p, nv, dim));
        total_dim += dim;
    }

    let mut w_nt = vec![vec![0.0; total_dim]; total_dim];
    let mut gamma = vec![vec![0.0; total_dim]; total_dim];
    let mut delta = vec![vec![0.0; n_free]; total_dim];

    for (g, gd) in groups.iter().enumerate() {
        let (p, nv, dim) = group_dims[g];
        let off = offsets[g];
        let w_frac = if n_groups == 1 { 1.0 } else { gd.w_sum / total_w };
        let Some(gm) = eval_group_matrices(params, theta, g, n_oy, n_ly, n_ox, n_lx) else {
            return (1.0, chi2_ms);
        };
        let Some((sinv, _)) = spd_inv_logdet(&gm.sigma) else {
            return (1.0, chi2_ms);
        };
        let mut pairs = Vec::with_capacity(nv);
        for i in 0..p {
            for j in 0..=i {
                pairs.push((i, j));
            }
        }
        // Block-diagonal asymptotic weight matrix W_NT weighted by group fraction
        for (r, &(i, j)) in pairs.iter().enumerate() {
            for (c, &(k, l)) in pairs.iter().enumerate() {
                let mult_i = if i == j { 1.0 } else { 2.0 };
                let mult_k = if k == l { 1.0 } else { 2.0 };
                let val = 0.25 * mult_i * mult_k * (sinv[i][k] * sinv[j][l] + sinv[i][l] * sinv[j][k]);
                w_nt[off + r][off + c] = w_frac * val;
            }
        }
        if mean_structure {
            for i in 0..p {
                for j in 0..p {
                    w_nt[off + nv + i][off + nv + j] = w_frac * sinv[i][j];
                }
            }
        }
        // Group fourth-order covariance matrix Gamma scaled by 1/w_frac for block combination
        let (gamma_g, _) = compute_adf_weight_matrix(gd, mean_structure);
        let inv_w = if w_frac > 0.0 { 1.0 / w_frac } else { 1.0 };
        for r in 0..dim {
            for c in 0..dim {
                gamma[off + r][off + c] = inv_w * gamma_g[r][c];
            }
        }
        // Jacobian Delta_g = d [vech(Sigma_g), mu_g] / d free_theta
        let mut tp = theta.to_vec();
        let mut tm = theta.to_vec();
        for fi in 0..n_free {
            let h = 1e-6;
            for i in 0..m {
                tp[i] = theta[i] + h * t_mat[i][fi];
                tm[i] = theta[i] - h * t_mat[i][fi];
            }
            if let (Some(gmp), Some(gmm)) = (
                eval_group_matrices(params, &tp, g, n_oy, n_ly, n_ox, n_lx),
                eval_group_matrices(params, &tm, g, n_oy, n_ly, n_ox, n_lx),
            ) {
                for (r, &(i, j)) in pairs.iter().enumerate() {
                    delta[off + r][fi] = (gmp.sigma[i][j] - gmm.sigma[i][j]) / (2.0 * h);
                }
                if mean_structure {
                    for i in 0..p {
                        delta[off + nv + i][fi] = (gmp.mu[i] - gmm.mu[i]) / (2.0 * h);
                    }
                }
            }
        }
    }

    // U = W_NT - W_NT Delta (Delta' W_NT Delta)^{-1} Delta' W_NT
    let wd = mat_mul(&w_nt, &delta);
    let dwd = mat_mul(&mat_t(&delta), &wd);
    let u = if let Ok(dwd_inv) = invert_matrix(&dwd) {
        let proj = mat_mul(&mat_mul(&wd, &dwd_inv), &mat_t(&wd));
        let mut uu = w_nt.clone();
        for i in 0..total_dim {
            for j in 0..total_dim {
                uu[i][j] -= proj[i][j];
            }
        }
        uu
    } else {
        w_nt
    };

    let c = (trace_prod(&u, &gamma) / df_ms).max(1e-6);
    (c, chi2_ms / c)
}
