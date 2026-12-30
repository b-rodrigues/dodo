use crate::dataset::{Cell, Dataset};
use crate::mi::{cholesky_lower, is_soft_missing, MiRng};
use crate::regression::{expand_rhs_design, invert_matrix};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MvnPrior {
    Uniform,
    Jeffreys,
    Ridge(f64),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MvnInit {
    Ac,
    Cc,
}

#[derive(Debug, Clone)]
pub struct MvnEmResult {
    pub beta_em: Vec<Vec<f64>>, // q x p (rows = predictors + _cons, cols = ivars)
    pub sigma_em: Vec<Vec<f64>>, // p x p
    pub beta0_em: Vec<Vec<f64>>, // q x p
    pub sigma0_em: Vec<Vec<f64>>, // p x p
    pub llobs_em: f64,
    pub lpobs_em: f64,
    pub niter_em: usize,
    pub converged_em: bool,
    pub n_em: usize,
    pub n_e_em: usize,
    pub n_mis_em: usize,
    pub n_s_em: usize,
    pub n_pat: [f64; 3], // min, avg, max
    pub wlf_wgt: Vec<f64>,
    pub x_names: Vec<String>,
    pub ac_mse: Vec<f64>,
}

/// Invert a lower-triangular matrix `L` via forward substitution.
#[allow(clippy::needless_range_loop)]
fn invert_lower_triangular(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let mut inv = vec![vec![0.0; n]; n];
    for i in 0..n {
        let diag = if l[i][i].abs() > 1e-12 {
            l[i][i]
        } else {
            1e-12
        };
        inv[i][i] = 1.0 / diag;
        for j in 0..i {
            let mut sum = 0.0;
            for k in j..i {
                sum += l[i][k] * inv[k][j];
            }
            inv[i][j] = -sum / diag;
        }
    }
    inv
}

fn log_det_pd(m: &[Vec<f64>]) -> f64 {
    let l = cholesky_lower(m);
    let mut ld = 0.0;
    for (i, row) in l.iter().enumerate() {
        let d = row[i];
        if d <= 1e-30 {
            return f64::NEG_INFINITY;
        }
        ld += 2.0 * d.ln();
    }
    ld
}

/// Pack unique parameters `[vec(Beta), vech(Sigma)]` matching Stata WLF ordering.
fn pack_params(beta: &[Vec<f64>], sigma: &[Vec<f64>]) -> Vec<f64> {
    let q = beta.len();
    let p = sigma.len();
    let mut out = Vec::with_capacity(q * p + p * (p + 1) / 2);
    for col in 0..p {
        for row in beta {
            out.push(row[col]);
        }
    }
    for i in 0..p {
        for j in 0..=i {
            out.push(sigma[i][j]);
        }
    }
    out
}

/// Exact observed-data EM algorithm for multivariate normal regression
/// (`mi impute mvn`, Schafer 1997 / Stata `[MI] mi impute mvn` pp. 25-27).
#[allow(clippy::needless_range_loop, clippy::too_many_arguments)]
pub fn mvn_em(
    dataset: &Dataset,
    ivars: &[String],
    rhs_tokens: &[String],
    noconstant: bool,
    prior: MvnPrior,
    init: MvnInit,
    max_iter: usize,
    tol: f64,
) -> Result<MvnEmResult, String> {
    let p = ivars.len();
    if p == 0 {
        return Err("mi impute mvn requires at least one imputation variable".to_string());
    }
    let n_rows = dataset.row_count();
    let all_rows: Vec<usize> = (0..n_rows).collect();
    let ivar_cols: Vec<usize> = ivars
        .iter()
        .map(|v| dataset.column_index(v))
        .collect::<Result<Vec<_>, _>>()?;
    let (mut x_names, terms) = expand_rhs_design(dataset, rhs_tokens, &all_rows)?;
    if !noconstant {
        x_names.push("_cons".to_string());
    }
    let q = x_names.len();
    if q == 0 {
        return Err("mi impute mvn: no predictors and noconstant specified".to_string());
    }

    // Build matrices over rows with non-missing RHS and no hard-missing ivars
    let mut z_all: Vec<Vec<f64>> = Vec::new();
    let mut x_all: Vec<Vec<f64>> = Vec::new();
    let mut miss_all: Vec<Vec<bool>> = Vec::new();
    let mut obs_any_rows: Vec<usize> = Vec::new();

    for r in 0..n_rows {
        let row = &dataset.rows[r];
        let mut zrow = Vec::with_capacity(q);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(row) {
                zrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        if !noconstant {
            zrow.push(1.0);
        }
        let mut xrow = Vec::with_capacity(p);
        let mut mrow = Vec::with_capacity(p);
        let mut n_obs_j = 0usize;
        for &c in &ivar_cols {
            if let Some(v) = row[c].as_number() {
                xrow.push(v);
                mrow.push(false);
                n_obs_j += 1;
            } else if is_soft_missing(&row[c]) {
                xrow.push(0.0);
                mrow.push(true);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        let idx = z_all.len();
        z_all.push(zrow);
        x_all.push(xrow);
        miss_all.push(mrow);
        if n_obs_j > 0 {
            obs_any_rows.push(idx);
        }
    }

    let n_em = z_all.len();
    let n_e_em = obs_any_rows.len();
    if n_e_em <= q {
        return Err("mi impute mvn: insufficient observations for EM estimation".to_string());
    }

    let n_mis_em = obs_any_rows
        .iter()
        .filter(|&&i| miss_all[i].iter().any(|&m| m))
        .count();

    // Group estimation observations by missing-value pattern
    let mut pat_map: std::collections::BTreeMap<Vec<bool>, Vec<usize>> =
        std::collections::BTreeMap::new();
    for &i in &obs_any_rows {
        pat_map.entry(miss_all[i].clone()).or_default().push(i);
    }
    let n_s_em = pat_map.len();
    let pat_sizes: Vec<usize> = pat_map.values().map(Vec::len).collect();
    let pat_min = pat_sizes.iter().copied().min().unwrap_or(0) as f64;
    let pat_max = pat_sizes.iter().copied().max().unwrap_or(0) as f64;
    let pat_avg = (n_e_em as f64) / (n_s_em.max(1) as f64);

    // Compute available-case univariate OLS MSEs (needed for init(ac) AND prior(ridge))
    let mut ac_beta = vec![vec![0.0; p]; q];
    let mut ac_mse = vec![1.0; p];
    for j in 0..p {
        let mut ztz = vec![vec![0.0; q]; q];
        let mut ztx = vec![0.0; q];
        let mut cnt = 0usize;
        for &i in &obs_any_rows {
            if !miss_all[i][j] {
                cnt += 1;
                for a in 0..q {
                    ztx[a] += z_all[i][a] * x_all[i][j];
                    for b in 0..q {
                        ztz[a][b] += z_all[i][a] * z_all[i][b];
                    }
                }
            }
        }
        for a in 0..q {
            ztz[a][a] += 1e-12;
        }
        if cnt > q {
            if let Ok(inv) = invert_matrix(&ztz) {
                for a in 0..q {
                    let mut s = 0.0;
                    for b in 0..q {
                        s += inv[a][b] * ztx[b];
                    }
                    ac_beta[a][j] = s;
                }
                let mut rss = 0.0;
                for &i in &obs_any_rows {
                    if !miss_all[i][j] {
                        let pred: f64 = (0..q).map(|a| z_all[i][a] * ac_beta[a][j]).sum();
                        let e = x_all[i][j] - pred;
                        rss += e * e;
                    }
                }
                ac_mse[j] = (rss / (cnt as f64)).max(1e-10);
            }
        }
    }

    // Initial parameters (beta0, sigma0)
    let (beta0_em, sigma0_em) = match init {
        MvnInit::Ac => {
            let mut s0 = vec![vec![0.0; p]; p];
            for j in 0..p {
                s0[j][j] = ac_mse[j];
            }
            (ac_beta.clone(), s0)
        }
        MvnInit::Cc => {
            let cc_rows: Vec<usize> = obs_any_rows
                .iter()
                .copied()
                .filter(|&i| !miss_all[i].iter().any(|&m| m))
                .collect();
            if cc_rows.len() <= q + p {
                let mut s0 = vec![vec![0.0; p]; p];
                for j in 0..p {
                    s0[j][j] = ac_mse[j];
                }
                (ac_beta.clone(), s0)
            } else {
                let mut ztz = vec![vec![0.0; q]; q];
                let mut ztx = vec![vec![0.0; p]; q];
                for &i in &cc_rows {
                    for a in 0..q {
                        for b in 0..q {
                            ztz[a][b] += z_all[i][a] * z_all[i][b];
                        }
                        for j in 0..p {
                            ztx[a][j] += z_all[i][a] * x_all[i][j];
                        }
                    }
                }
                for a in 0..q {
                    ztz[a][a] += 1e-12;
                }
                let inv = invert_matrix(&ztz)?;
                let mut b0 = vec![vec![0.0; p]; q];
                for a in 0..q {
                    for j in 0..p {
                        b0[a][j] = (0..q).map(|c| inv[a][c] * ztx[c][j]).sum();
                    }
                }
                let mut s0 = vec![vec![0.0; p]; p];
                for &i in &cc_rows {
                    let mut res = vec![0.0; p];
                    for j in 0..p {
                        let pred: f64 = (0..q).map(|a| z_all[i][a] * b0[a][j]).sum();
                        res[j] = x_all[i][j] - pred;
                    }
                    for j in 0..p {
                        for k in 0..p {
                            s0[j][k] += res[j] * res[k];
                        }
                    }
                }
                let denom = cc_rows.len() as f64;
                for j in 0..p {
                    for k in 0..p {
                        s0[j][k] /= denom;
                    }
                    s0[j][j] = s0[j][j].max(1e-10);
                }
                (b0, s0)
            }
        }
    };

    // Prior parameters (lambda, Lambda_inv) per Stata [MI] mi impute mvn p. 25
    let (lambda, lam_inv) = match prior {
        MvnPrior::Uniform => (-((p + 1) as f64), vec![vec![0.0; p]; p]),
        MvnPrior::Jeffreys => (0.0, vec![vec![0.0; p]; p]),
        MvnPrior::Ridge(df) => {
            let mut li = vec![vec![0.0; p]; p];
            for j in 0..p {
                li[j][j] = df * ac_mse[j];
            }
            (df, li)
        }
    };

    // Precompute (Z'Z)^-1 over estimation sample obs_any_rows
    let mut ztz = vec![vec![0.0; q]; q];
    for &i in &obs_any_rows {
        for a in 0..q {
            for b in 0..q {
                ztz[a][b] += z_all[i][a] * z_all[i][b];
            }
        }
    }
    for a in 0..q {
        ztz[a][a] += 1e-12;
    }
    let ztz_inv = invert_matrix(&ztz)?;

    let obs_ll = |beta: &[Vec<f64>], sigma: &[Vec<f64>]| -> (f64, f64) {
        let mut ll = 0.0;
        for (miss_pat, rows) in &pat_map {
            let o_idx: Vec<usize> = (0..p).filter(|&j| !miss_pat[j]).collect();
            let no = o_idx.len();
            if no == 0 {
                continue;
            }
            let sig_oo: Vec<Vec<f64>> = (0..no)
                .map(|a| (0..no).map(|b| sigma[o_idx[a]][o_idx[b]]).collect())
                .collect();
            let ld = log_det_pd(&sig_oo);
            let Ok(sig_oo_inv) = invert_matrix(&sig_oo) else {
                return (f64::NEG_INFINITY, f64::NEG_INFINITY);
            };
            let mut pat_sum = 0.0;
            for &i in rows {
                let mut res = vec![0.0; no];
                for a in 0..no {
                    let j = o_idx[a];
                    let pred: f64 = (0..q).map(|k| z_all[i][k] * beta[k][j]).sum();
                    res[a] = x_all[i][j] - pred;
                }
                let mut quad = 0.0;
                for a in 0..no {
                    for b in 0..no {
                        quad += res[a] * sig_oo_inv[a][b] * res[b];
                    }
                }
                pat_sum += -0.5 * ld - 0.5 * quad;
            }
            ll += pat_sum;
        }
        let lp = match prior {
            MvnPrior::Uniform => ll,
            MvnPrior::Jeffreys | MvnPrior::Ridge(_) => {
                let ld_s = log_det_pd(sigma);
                let tr_term = if let Ok(s_inv) = invert_matrix(sigma) {
                    (0..p).map(|j| lam_inv[j][j] * s_inv[j][j]).sum::<f64>()
                } else {
                    0.0
                };
                ll - 0.5 * (lambda + (p + 1) as f64) * ld_s - 0.5 * tr_term
            }
        };
        (ll, lp)
    };

    let mut beta = beta0_em.clone();
    let mut sigma = sigma0_em.clone();
    let mut prev_theta = pack_params(&beta, &sigma);
    let mut wlf_wgt = vec![0.0; prev_theta.len()];

    let mut converged = false;
    let mut niter = 0usize;
    let denom_sigma = ((n_e_em as f64) + lambda + ((p + 1) as f64)).max(1.0);

    for iter in 1..=max_iter {
        niter = iter;
        let mut e_t1 = vec![vec![0.0; p]; q];
        let mut e_t2 = vec![vec![0.0; p]; p];

        for (miss_pat, rows) in &pat_map {
            let o_idx: Vec<usize> = (0..p).filter(|&j| !miss_pat[j]).collect();
            let m_idx: Vec<usize> = (0..p).filter(|&j| miss_pat[j]).collect();
            let no = o_idx.len();
            let nm = m_idx.len();

            let (k_gain, c_mat) = if nm > 0 && no > 0 {
                let sig_oo: Vec<Vec<f64>> = (0..no)
                    .map(|a| (0..no).map(|b| sigma[o_idx[a]][o_idx[b]]).collect())
                    .collect();
                let sig_oo_inv = invert_matrix(&sig_oo)?;
                let mut k_g = vec![vec![0.0; no]; nm];
                for a in 0..nm {
                    for b in 0..no {
                        k_g[a][b] = (0..no)
                            .map(|c| sigma[m_idx[a]][o_idx[c]] * sig_oo_inv[c][b])
                            .sum();
                    }
                }
                let mut c_m = vec![vec![0.0; nm]; nm];
                for a in 0..nm {
                    for b in 0..nm {
                        let sub: f64 = (0..no).map(|c| k_g[a][c] * sigma[o_idx[c]][m_idx[b]]).sum();
                        c_m[a][b] = sigma[m_idx[a]][m_idx[b]] - sub;
                    }
                }
                (k_g, c_m)
            } else {
                let c_m: Vec<Vec<f64>> = (0..nm)
                    .map(|a| (0..nm).map(|b| sigma[m_idx[a]][m_idx[b]]).collect())
                    .collect();
                (Vec::new(), c_m)
            };

            for &i in rows {
                let mut x_star = x_all[i].clone();
                if nm > 0 {
                    let mut mu_i = vec![0.0; p];
                    for j in 0..p {
                        mu_i[j] = (0..q).map(|a| z_all[i][a] * beta[a][j]).sum();
                    }
                    for a in 0..nm {
                        let mut val = mu_i[m_idx[a]];
                        for b in 0..no {
                            val += k_gain[a][b] * (x_all[i][o_idx[b]] - mu_i[o_idx[b]]);
                        }
                        x_star[m_idx[a]] = val;
                    }
                }
                for a in 0..q {
                    for j in 0..p {
                        e_t1[a][j] += z_all[i][a] * x_star[j];
                    }
                }
                for j in 0..p {
                    for k in 0..p {
                        e_t2[j][k] += x_star[j] * x_star[k];
                    }
                }
                for a in 0..nm {
                    for b in 0..nm {
                        e_t2[m_idx[a]][m_idx[b]] += c_mat[a][b];
                    }
                }
            }
        }

        // M-step
        let mut new_beta = vec![vec![0.0; p]; q];
        for a in 0..q {
            for j in 0..p {
                new_beta[a][j] = (0..q).map(|c| ztz_inv[a][c] * e_t1[c][j]).sum();
            }
        }
        let mut new_sigma = vec![vec![0.0; p]; p];
        for j in 0..p {
            for k in 0..p {
                let cross: f64 = (0..q).map(|a| e_t1[a][j] * new_beta[a][k]).sum();
                new_sigma[j][k] = (e_t2[j][k] - cross + lam_inv[j][k]) / denom_sigma;
            }
        }
        // Symmetrize
        for j in 0..p {
            for k in (j + 1)..p {
                let avg = 0.5 * (new_sigma[j][k] + new_sigma[k][j]);
                new_sigma[j][k] = avg;
                new_sigma[k][j] = avg;
            }
            new_sigma[j][j] = new_sigma[j][j].max(1e-12);
        }

        let new_theta = pack_params(&new_beta, &new_sigma);
        let mut max_rel = 0.0_f64;
        for (a, b) in new_theta.iter().zip(&prev_theta) {
            let rel = (a - b).abs() / (b.abs().max(1e-8));
            if rel > max_rel {
                max_rel = rel;
            }
        }
        wlf_wgt = new_theta
            .iter()
            .zip(&prev_theta)
            .map(|(a, b)| a - b)
            .collect();
        beta = new_beta;
        sigma = new_sigma;
        prev_theta = new_theta;

        if max_rel < tol {
            converged = true;
            break;
        }
    }

    let (llobs_em, lpobs_em) = obs_ll(&beta, &sigma);
    Ok(MvnEmResult {
        beta_em: beta,
        sigma_em: sigma,
        beta0_em,
        sigma0_em,
        llobs_em,
        lpobs_em,
        niter_em: niter,
        converged_em: converged,
        n_em,
        n_e_em,
        n_mis_em,
        n_s_em,
        n_pat: [pat_min, pat_avg, pat_max],
        wlf_wgt,
        x_names,
        ac_mse,
    })
}

/// MCMC Data Augmentation for MVN with prior support, initial values, WLF & parameter trace.
#[allow(clippy::needless_range_loop, clippy::too_many_arguments)]
pub fn impute_mvn_da(
    dataset: &Dataset,
    ivars: &[String],
    rhs_tokens: &[String],
    noconstant: bool,
    m_new: usize,
    burnin: usize,
    burnbetween: usize,
    prior: MvnPrior,
    init_beta: &[Vec<f64>],
    init_sigma: &[Vec<f64>],
    ridge_scale: Option<&[f64]>,
    wlf_wgt: Option<&[f64]>,
    force: bool,
    rng: &MiRng<'_>,
) -> Result<
    (
        Vec<Vec<Vec<Cell>>>,
        Vec<(i64, i64, Vec<Vec<f64>>, Vec<Vec<f64>>)>,
        Vec<(i64, i64, f64)>,
    ),
    String,
> {
    let p = ivars.len();
    let n_rows = dataset.row_count();
    let all_rows: Vec<usize> = (0..n_rows).collect();
    let ivar_cols: Vec<usize> = ivars
        .iter()
        .map(|v| dataset.column_index(v))
        .collect::<Result<Vec<_>, _>>()?;
    let (_, terms) = expand_rhs_design(dataset, rhs_tokens, &all_rows)?;
    let q = terms.len() + if noconstant { 0 } else { 1 };

    let mut valid_rows = Vec::new();
    let mut z_mat = Vec::new();
    let mut x_mat = Vec::new();
    let mut is_miss = Vec::new();
    for r in 0..n_rows {
        let row = &dataset.rows[r];
        let mut zrow = Vec::with_capacity(q);
        let mut ok = true;
        for t in &terms {
            if let Some(v) = t.eval(row) {
                zrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            if !force && ivar_cols.iter().any(|&c| is_soft_missing(&row[c])) {
                return Err(crate::errors::rc_err(
                    498,
                    "missing imputed values produced; specify force to proceed",
                ));
            }
            continue;
        }
        if !noconstant {
            zrow.push(1.0);
        }
        let mut xrow = Vec::with_capacity(p);
        let mut mrow = Vec::with_capacity(p);
        for &c in &ivar_cols {
            if let Some(v) = row[c].as_number() {
                xrow.push(v);
                mrow.push(false);
            } else if is_soft_missing(&row[c]) {
                xrow.push(0.0);
                mrow.push(true);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        valid_rows.push(r);
        z_mat.push(zrow);
        x_mat.push(xrow);
        is_miss.push(mrow);
    }

    let n = valid_rows.len();
    if n <= q + p {
        return Err("mi impute mvn: insufficient observations".to_string());
    }

    let (lambda, lam_inv) = match prior {
        MvnPrior::Uniform => (-((p + 1) as f64), vec![vec![0.0; p]; p]),
        MvnPrior::Jeffreys => (0.0, vec![vec![0.0; p]; p]),
        MvnPrior::Ridge(df) => {
            let mut li = vec![vec![0.0; p]; p];
            if let Some(scale) = ridge_scale {
                for j in 0..p {
                    let s_jj = scale.get(j).copied().unwrap_or(1.0);
                    li[j][j] = df * s_jj.max(1e-10);
                }
            } else {
                // Compute available-case univariate OLS MSEs to match EM ridge prior.
                for j in 0..p {
                    let mut ztz_j = vec![vec![0.0; q]; q];
                    let mut ztx_j = vec![0.0; q];
                    let mut cnt = 0usize;
                    for i in 0..n {
                        if !is_miss[i][j] {
                            cnt += 1;
                            for a in 0..q {
                                ztx_j[a] += z_mat[i][a] * x_mat[i][j];
                                for b in 0..q {
                                    ztz_j[a][b] += z_mat[i][a] * z_mat[i][b];
                                }
                            }
                        }
                    }
                    for a in 0..q {
                        ztz_j[a][a] += 1e-12;
                    }
                    let mse = if cnt > q {
                        if let Ok(inv) = invert_matrix(&ztz_j) {
                            let bj: Vec<f64> = (0..q)
                                .map(|a| (0..q).map(|b| inv[a][b] * ztx_j[b]).sum())
                                .collect();
                            let rss: f64 = (0..n)
                                .filter(|&i| !is_miss[i][j])
                                .map(|i| {
                                    let pred: f64 =
                                        (0..q).map(|a| z_mat[i][a] * bj[a]).sum();
                                    let e = x_mat[i][j] - pred;
                                    e * e
                                })
                                .sum();
                            (rss / (cnt as f64)).max(1e-10)
                        } else {
                            1.0
                        }
                    } else {
                        1.0
                    };
                    li[j][j] = df * mse;
                }
            }
            (df, li)
        }
    };

    let mut ztz = vec![vec![0.0; q]; q];
    for i in 0..n {
        for a in 0..q {
            for b in 0..q {
                ztz[a][b] += z_mat[i][a] * z_mat[i][b];
            }
        }
    }
    for a in 0..q {
        ztz[a][a] += 1e-10;
    }
    let ztz_inv = invert_matrix(&ztz)?;
    let chol_ztz_inv = cholesky_lower(&ztz_inv);

    let mut beta_cur = init_beta.to_vec();
    let mut sigma_cur = init_sigma.to_vec();
    let theta_hat = pack_params(init_beta, init_sigma);

    let total_steps = if m_new == 0 {
        burnin
    } else {
        burnin + (m_new.saturating_sub(1)) * burnbetween.max(1)
    };
    let mut saved_draws = Vec::with_capacity(m_new);
    let mut ptrace = Vec::new();
    let mut wlf_series = Vec::new();

    for step in 1..=total_steps {
        // I-step: draw X_miss | X_obs, Z, beta_cur, sigma_cur
        for i in 0..n {
            let m_idx: Vec<usize> = (0..p).filter(|&j| is_miss[i][j]).collect();
            if m_idx.is_empty() {
                continue;
            }
            let o_idx: Vec<usize> = (0..p).filter(|&j| !is_miss[i][j]).collect();
            let mut mu_i = vec![0.0; p];
            for j in 0..p {
                mu_i[j] = (0..q).map(|a| z_mat[i][a] * beta_cur[a][j]).sum();
            }
            let nm = m_idx.len();
            let no = o_idx.len();
            let mut cond_mean: Vec<f64> = m_idx.iter().map(|&j| mu_i[j]).collect();
            let mut cond_cov: Vec<Vec<f64>> = (0..nm)
                .map(|a| (0..nm).map(|b| sigma_cur[m_idx[a]][m_idx[b]]).collect())
                .collect();
            if no > 0 {
                let sig_oo: Vec<Vec<f64>> = (0..no)
                    .map(|a| (0..no).map(|b| sigma_cur[o_idx[a]][o_idx[b]]).collect())
                    .collect();
                if let Ok(sig_oo_inv) = invert_matrix(&sig_oo) {
                    let mut kg = vec![vec![0.0; no]; nm];
                    for a in 0..nm {
                        for b in 0..no {
                            kg[a][b] = (0..no)
                                .map(|c| sigma_cur[m_idx[a]][o_idx[c]] * sig_oo_inv[c][b])
                                .sum();
                        }
                    }
                    for a in 0..nm {
                        for b in 0..no {
                            cond_mean[a] += kg[a][b] * (x_mat[i][o_idx[b]] - mu_i[o_idx[b]]);
                        }
                        for b in 0..nm {
                            let sub: f64 = (0..no)
                                .map(|c| kg[a][c] * sigma_cur[o_idx[c]][m_idx[b]])
                                .sum();
                            cond_cov[a][b] -= sub;
                        }
                    }
                }
            }
            for a in 0..nm {
                cond_cov[a][a] = cond_cov[a][a].max(1e-12);
            }
            let chol_c = cholesky_lower(&cond_cov);
            let z: Vec<f64> = (0..nm).map(|_| rng.normal()).collect();
            for a in 0..nm {
                let mut draw = cond_mean[a];
                for b in 0..=a {
                    draw += chol_c[a][b] * z[b];
                }
                x_mat[i][m_idx[a]] = draw;
            }
        }

        // P-step: draw Sigma* ~ IW(lambda + n - q, S + Lam_inv), Beta* ~ MN(B_hat, Sigma*, (Z'Z)^-1)
        let mut ztx = vec![vec![0.0; p]; q];
        for i in 0..n {
            for a in 0..q {
                for j in 0..p {
                    ztx[a][j] += z_mat[i][a] * x_mat[i][j];
                }
            }
        }
        let mut b_hat = vec![vec![0.0; p]; q];
        for a in 0..q {
            for j in 0..p {
                b_hat[a][j] = (0..q).map(|c| ztz_inv[a][c] * ztx[c][j]).sum();
            }
        }
        let mut s_mat = lam_inv.clone();
        for i in 0..n {
            let mut res = vec![0.0; p];
            for j in 0..p {
                let pred: f64 = (0..q).map(|a| z_mat[i][a] * b_hat[a][j]).sum();
                res[j] = x_mat[i][j] - pred;
            }
            for j in 0..p {
                for k in 0..p {
                    s_mat[j][k] += res[j] * res[k];
                }
            }
        }
        for j in 0..p {
            s_mat[j][j] += 1e-8;
        }
        let chol_s = cholesky_lower(&s_mat);
        let df_star = ((n as f64) - (q as f64) + lambda).max((p as f64) + 1e-6);
        let mut a_bart = vec![vec![0.0; p]; p];
        for j in 0..p {
            let nu_j = (df_star - (j as f64)).max(1e-6);
            a_bart[j][j] = (2.0 * crate::mi::impute::draw_gamma(0.5 * nu_j, rng))
                .max(1e-12)
                .sqrt();
            for k in 0..j {
                a_bart[j][k] = rng.normal();
            }
        }
        let a_inv = invert_lower_triangular(&a_bart);
        let mut c_mat = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                c_mat[i][j] = (0..p).map(|k| chol_s[i][k] * a_inv[j][k]).sum();
            }
        }
        let mut new_sigma = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                new_sigma[i][j] = (0..p).map(|k| c_mat[i][k] * c_mat[j][k]).sum();
            }
        }
        let chol_sigma = cholesky_lower(&new_sigma);
        let mut z_draw = vec![vec![0.0; p]; q];
        for a in 0..q {
            for j in 0..p {
                z_draw[a][j] = rng.normal();
            }
        }
        let mut lz = vec![vec![0.0; p]; q];
        for a in 0..q {
            for j in 0..p {
                lz[a][j] = (0..=a).map(|c| chol_ztz_inv[a][c] * z_draw[c][j]).sum();
            }
        }
        let mut new_beta = b_hat;
        for a in 0..q {
            for j in 0..p {
                new_beta[a][j] += (0..=j).map(|k| lz[a][k] * chol_sigma[j][k]).sum::<f64>();
            }
        }
        beta_cur = new_beta;
        sigma_cur = new_sigma;

        let iter_label = (step as i64) - (burnin as i64);
        let m_label = if m_new == 0 {
            0i64
        } else if step <= burnin {
            1i64
        } else {
            2 + (((step - burnin - 1) / burnbetween.max(1)) as i64)
        };
        ptrace.push((m_label, iter_label, beta_cur.clone(), sigma_cur.clone()));
        if let Some(w) = wlf_wgt {
            let th = pack_params(&beta_cur, &sigma_cur);
            let wval: f64 = w
                .iter()
                .zip(th.iter().zip(&theta_hat))
                .map(|(&wi, (&ti, &hi))| wi * (ti - hi))
                .sum();
            wlf_series.push((m_label, iter_label, wval));
        }

        if m_new > 0
            && step >= burnin
            && (step - burnin).is_multiple_of(burnbetween.max(1))
            && saved_draws.len() < m_new
        {
            let mut cols: Vec<Vec<Cell>> = (0..p)
                .map(|j| {
                    (0..n_rows)
                        .map(|r| dataset.rows[r][ivar_cols[j]].clone())
                        .collect()
                })
                .collect();
            for (i, &orig_r) in valid_rows.iter().enumerate() {
                for j in 0..p {
                    if is_miss[i][j] {
                        cols[j][orig_r] = Cell::Number(x_mat[i][j]);
                    }
                }
            }
            saved_draws.push(cols);
        }
    }

    Ok((saved_draws, ptrace, wlf_series))
}
