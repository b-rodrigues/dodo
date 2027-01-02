#![allow(clippy::needless_range_loop)]
//! Pure numerical engines for linear IV, Hausman–Taylor, and stochastic frontier
//! panel estimators:
//! - `xtivreg` (`fe`, `re` G2SLS/`ec2sls`/`nosa`, `be`, `fd`)
//! - `xthtaylor` (Hausman–Taylor 1981 & Amemiya–MaCurdy 1986)
//! - `xtfrontier` (Battese–Coelli 1992 `ti` and `tvd`, `cost`, linear constraints)

use crate::regression::{
    chi2_sf, f_sf, ln_normal_cdf, normal_cdf, sandwich_matrix,
};
use crate::xt::linear::{
    are_keys_nested, corr_sq, diag_sqrt, group_indices, group_size_stats, invert_or_pinv,
    mat_mul, mat_vec, ols_with_omitted, pinv_symmetric, scale_mat, wald_zero_subset,
    xtx_matrix,
};
use crate::xt::{maximize_bfgs, oim_vcov, PanelKey};

// ---------------------------------------------------------------------------
// Shared 2SLS helper (exact projection Z (Z'Z)^+ Z')
// ---------------------------------------------------------------------------

/// Fit linear 2SLS of `y` on `x` (length n × p) with instruments `z` (length n × l).
/// Returns `(beta, bread, omitted, rank, resids)` where `bread = (X_hat' X_hat)^-1`
/// and `resids = y - X * beta`.
#[allow(clippy::type_complexity)]
pub fn two_sls_core(
    y: &[f64],
    x: &[Vec<f64>],
    z: &[Vec<f64>],
) -> (Vec<f64>, Vec<Vec<f64>>, Vec<bool>, usize, Vec<f64>) {
    let (beta, bread, omitted, rank, resids, _) = two_sls_core_with_xhat(y, x, z);
    (beta, bread, omitted, rank, resids)
}

/// Like [`two_sls_core`], but also returns the first-stage projected regressors `x_hat`.
#[allow(clippy::type_complexity)]
pub fn two_sls_core_with_xhat(
    y: &[f64],
    x: &[Vec<f64>],
    z: &[Vec<f64>],
) -> (Vec<f64>, Vec<Vec<f64>>, Vec<bool>, usize, Vec<f64>, Vec<Vec<f64>>) {
    let n = y.len();
    let p = x.first().map_or(0, Vec::len);
    let l = z.first().map_or(0, Vec::len);
    if n == 0 || p == 0 || l == 0 {
        return (
            vec![0.0; p],
            vec![vec![0.0; p]; p],
            vec![true; p],
            0,
            vec![0.0; n],
            vec![vec![0.0; p]; n],
        );
    }
    // Scale-invariant first-stage projection X_hat = Z * (Z'Z)^+ * Z' * X
    // Keep only linearly independent columns of Z
    let mut z_col_ss = vec![0.0; l];
    for row in z {
        for j in 0..l {
            z_col_ss[j] += row[j] * row[j];
        }
    }
    let mut q_z: Vec<Vec<f64>> = Vec::with_capacity(l);
    for j in 0..l {
        if z_col_ss[j] <= 1e-24 {
            continue;
        }
        let mut v: Vec<f64> = z.iter().map(|r| r[j]).collect();
        for _ in 0..2 {
            for q in &q_z {
                let dot: f64 = v.iter().zip(q).map(|(a, b)| a * b).sum();
                for (vi, &qi) in v.iter_mut().zip(q) {
                    *vi -= dot * qi;
                }
            }
        }
        let nsq: f64 = v.iter().map(|&a| a * a).sum();
        if nsq > 1e-12 * z_col_ss[j] {
            let inv = 1.0 / nsq.sqrt();
            for vi in &mut v {
                *vi *= inv;
            }
            q_z.push(v);
        }
    }
    // Project each column of X onto span(Q_z): x_hat[:, j] = sum_q (q' x[:, j]) q
    let mut x_hat = vec![vec![0.0; p]; n];
    for j in 0..p {
        for q in &q_z {
            let dot: f64 = (0..n).map(|i| q[i] * x[i][j]).sum();
            for i in 0..n {
                x_hat[i][j] += dot * q[i];
            }
        }
    }
    // Second stage: OLS of y on x_hat (exact normal equations equal (X_hat'X_hat)^{-1} X_hat' y)
    let (beta, bread, omitted, rank) = ols_with_omitted(&x_hat, y, None);
    let resids: Vec<f64> = (0..n)
        .map(|i| y[i] - x[i].iter().zip(&beta).map(|(a, b)| a * b).sum::<f64>())
        .collect();
    // Wait: make sure x_hat' y == x' P_z y (true because P_z symmetric idempotent!)
    (beta, bread, omitted, rank, resids, x_hat)
}

// ---------------------------------------------------------------------------
// 1. xtivreg (`fe`, `be`, `re` G2SLS / EC2SLS / nosa, `fd`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XtivregModel {
    Fe,
    Be,
    G2sls,
    Ec2sls,
    Fd,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtivregOutput {
    pub model: &'static str, // "fe", "be", "g2sls", "ec2sls", "fd"
    pub coefs: Vec<f64>,     // [endog..., exog..., cons]
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub omitted: Vec<bool>,
    pub n_obs: usize,
    pub n_g: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub df_m: usize,
    pub df_a: usize,
    pub df_rz: usize,
    pub rank: usize,
    pub r2_w: f64,
    pub r2_b: f64,
    pub r2_o: f64,
    pub chi2: f64,
    pub chi2_p: f64,
    pub fn_val: Option<f64>,
    pub fn_p: Option<f64>,
    pub f_f: Option<f64>,
    pub f_fp: Option<f64>,
    pub corr: f64,
    pub sigma_u: f64,
    pub sigma_e: f64,
    pub rho: f64,
    pub n_clust: Option<usize>,
    pub panel_u: Vec<f64>,
}

fn r2_wbo_xtiv(
    y: &[f64],
    z: &[Vec<f64>],
    beta: &[f64],
    groups: &[(PanelKey, Vec<usize>)],
) -> (f64, f64, f64) {
    let n = y.len();
    let k = z.first().map_or(0, Vec::len);
    let mut y_dm = vec![0.0; n];
    let mut xb_dm = vec![0.0; n];
    let mut y_b = Vec::with_capacity(groups.len());
    let mut xb_b = Vec::with_capacity(groups.len());
    let mut xb_o = vec![0.0; n];
    for (_, g) in groups {
        let ti = g.len() as f64;
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut zb = vec![0.0; k];
        for &i in g {
            for j in 0..k {
                zb[j] += z[i][j];
            }
        }
        for v in &mut zb {
            *v /= ti;
        }
        let xbb: f64 = zb.iter().zip(beta).map(|(a, b)| a * b).sum();
        y_b.push(yb);
        xb_b.push(xbb);
        for &i in g {
            let xbi: f64 = z[i].iter().zip(beta).map(|(a, b)| a * b).sum();
            xb_o[i] = xbi;
            y_dm[i] = y[i] - yb;
            xb_dm[i] = xbi - xbb;
        }
    }
    (corr_sq(&xb_dm, &y_dm), corr_sq(&xb_b, &y_b), corr_sq(&xb_o, y))
}

fn cluster_sandwich_2sls(
    z_hat: &[Vec<f64>],
    resids: &[f64],
    cluster_keys: &[PanelKey],
    bread: &[Vec<f64>],
    scale: f64,
) -> (Vec<Vec<f64>>, usize) {
    let p = bread.len();
    let mut map: std::collections::HashMap<&PanelKey, Vec<f64>> = std::collections::HashMap::new();
    for (i, ck) in cluster_keys.iter().enumerate() {
        let entry = map.entry(ck).or_insert_with(|| vec![0.0; p]);
        let ei = resids[i];
        let row = &z_hat[i];
        for j in 0..p {
            entry[j] += row[j] * ei;
        }
    }
    let g = map.len();
    let mut meat = vec![vec![0.0; p]; p];
    for s in map.values() {
        for a in 0..p {
            for b in a..p {
                meat[a][b] += s[a] * s[b];
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            meat[a][b] = meat[b][a];
        }
    }
    (sandwich_matrix(bread, &meat, scale), g)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtivreg_engine(
    y: &[f64],
    z_reg: &[Vec<f64>],     // [endog..., exog...] (length n × k, NO constant)
    x_inst: &[Vec<f64>],    // [exog..., excl_inst...] (length n × m, NO constant)
    panel_keys: &[PanelKey],
    model: XtivregModel,
    nosa: bool,
    robust: bool,
    small: bool,
    cluster_keys: Option<&[PanelKey]>,
    noconstant: bool,
) -> Result<XtivregOutput, String> {
    let n = y.len();
    let k = z_reg.first().map_or(0, Vec::len);
    let m = x_inst.first().map_or(0, Vec::len);
    let p = k + usize::from(!noconstant);
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, _) = group_size_stats(&groups);
    if n <= p || n_g == 0 {
        return Err("insufficient observations for xtivreg".to_string());
    }

    // Helper: within-transform & panel-means
    let y_grand = y.iter().sum::<f64>() / (n as f64);
    let mut z_grand = vec![0.0; k];
    let mut x_grand = vec![0.0; m];
    for i in 0..n {
        for j in 0..k {
            z_grand[j] += z_reg[i][j];
        }
        for j in 0..m {
            x_grand[j] += x_inst[i][j];
        }
    }
    for v in &mut z_grand {
        *v /= n as f64;
    }
    for v in &mut x_grand {
        *v /= n as f64;
    }

    let mut y_dm = vec![0.0; n];
    let mut z_dm = vec![vec![0.0; k]; n];
    let mut x_dm = vec![vec![0.0; m]; n];
    let mut y_bar = vec![0.0; n];
    let mut z_bar = vec![vec![0.0; k]; n];
    let mut x_bar = vec![vec![0.0; m]; n];
    let mut y_b = Vec::with_capacity(n_g);
    let mut z_b = Vec::with_capacity(n_g);
    let mut x_b = Vec::with_capacity(n_g);
    let mut t_b = Vec::with_capacity(n_g);

    for (_, g) in &groups {
        let ti = g.len() as f64;
        t_b.push(ti);
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut zb = vec![0.0; k];
        let mut xb = vec![0.0; m];
        for &i in g {
            for j in 0..k {
                zb[j] += z_reg[i][j];
            }
            for j in 0..m {
                xb[j] += x_inst[i][j];
            }
        }
        for v in &mut zb {
            *v /= ti;
        }
        for v in &mut xb {
            *v /= ti;
        }
        y_b.push(yb);
        z_b.push(zb.clone());
        x_b.push(xb.clone());
        for &i in g {
            y_bar[i] = yb;
            y_dm[i] = y[i] - yb;
            for j in 0..k {
                z_bar[i][j] = zb[j];
                z_dm[i][j] = z_reg[i][j] - zb[j];
            }
            for j in 0..m {
                x_bar[i][j] = xb[j];
                x_dm[i][j] = x_inst[i][j] - xb[j];
            }
        }
    }

    // Helper: compute within 2SLS beta & sigma_e^2
    #[allow(clippy::type_complexity)]
    let compute_fe = || -> (Vec<f64>, Vec<Vec<f64>>, Vec<bool>, usize, f64, f64, Vec<f64>, f64, f64, Vec<Vec<f64>>) {
        let (b_w, bread_w, om_w, rank_w, res_w, z_hat_w) =
            two_sls_core_with_xhat(&y_dm, &z_dm, &x_dm);
        let mut cons = y_grand;
        for j in 0..k {
            cons -= z_grand[j] * b_w[j];
        }
        let mut coefs = Vec::with_capacity(p);
        coefs.extend_from_slice(&b_w);
        coefs.push(cons);
        let mut omitted = om_w;
        omitted.push(false);
        let rss_w: f64 = res_w.iter().map(|e| e * e).sum();
        let df_rz = n.saturating_sub(n_g + rank_w);
        let s2_e = rss_w / (df_rz.max(1) as f64);
        let sigma_e = s2_e.sqrt();
        // Full bread including intercept
        let mut bread_full = vec![vec![0.0; p]; p];
        for a in 0..k {
            for b in 0..k {
                bread_full[a][b] = bread_w[a][b];
            }
        }
        let mut vx = vec![0.0; k];
        for a in 0..k {
            for b in 0..k {
                vx[a] += bread_w[a][b] * z_grand[b];
            }
            bread_full[a][k] = -vx[a];
            bread_full[k][a] = -vx[a];
        }
        let qx: f64 = (0..k).map(|a| z_grand[a] * vx[a]).sum();
        bread_full[k][k] = 1.0 / (n as f64) + qx;
        let vcov = scale_mat(&bread_full, s2_e);
        // u_i and corr(u_i, Xb) at observation level (matching Stata [XT] xtivreg, fe)
        let (u_vals, su, corr) = crate::xt::linear::panel_u_stats(y, z_reg, &b_w, cons, &groups);
        (coefs, vcov, omitted, rank_w + 1, sigma_e, su, u_vals, corr, rss_w, z_hat_w)
    };

    // Helper: compute unweighted between 2SLS (matching Stata [XT] xtivreg, re / be)
    let compute_be = || -> (Vec<f64>, Vec<Vec<f64>>, Vec<bool>, usize) {
        let mut z_bw = Vec::with_capacity(n_g);
        let mut x_bw = Vec::with_capacity(n_g);
        for gi in 0..n_g {
            let mut zr = Vec::with_capacity(p);
            for j in 0..k {
                zr.push(z_b[gi][j]);
            }
            zr.push(1.0);
            z_bw.push(zr);
            let mut xr = Vec::with_capacity(m + 1);
            for j in 0..m {
                xr.push(x_b[gi][j]);
            }
            xr.push(1.0);
            x_bw.push(xr);
        }
        let (beta, bread, omitted, rank, res_bw) = two_sls_core(&y_b, &z_bw, &x_bw);
        let rss_b: f64 = res_bw.iter().map(|e| e * e).sum();
        let s2 = rss_b / (n_g.saturating_sub(rank).max(1) as f64);
        (beta, scale_mat(&bread, s2), omitted, rank)
    };

    match model {
        XtivregModel::Fe => {
            let (coefs, mut vcov, omitted, rank, sigma_e, sigma_u, panel_u, corr, rss_w, z_hat_w) =
                compute_fe();
            let df_a = n_g.saturating_sub(1);
            let df_rz = n.saturating_sub(df_a + rank);
            let s2_e = rss_w / (df_rz.max(1) as f64);
            let n_clust = if let Some(ckeys) = cluster_keys {
                if !are_keys_nested(panel_keys, ckeys) {
                    return Err(crate::errors::rc_err(
                        498,
                        "panels are not nested within clusters",
                    ));
                }
                let c_groups = crate::xt::linear::group_indices(ckeys);
                let n_c = c_groups.len();
                if n_c < 2 {
                    return Err(crate::errors::rc_err(
                        498,
                        "insufficient clusters to compute cluster-robust VCE",
                    ));
                }
                let res_w: Vec<f64> = (0..n)
                    .map(|i| y_dm[i] - z_dm[i].iter().zip(&coefs[..k]).map(|(a, b)| a * b).sum::<f64>())
                    .collect();
                let mut bread_b = vec![vec![0.0; k]; k];
                for a in 0..k {
                    for b in 0..k {
                        bread_b[a][b] = vcov[a][b] / s2_e.max(1e-30);
                    }
                }
                let mut meat_b = vec![vec![0.0; k]; k];
                for (_, idxs) in &c_groups {
                    let mut sc = vec![0.0; k];
                    for &i in idxs {
                        let e = res_w[i];
                        for j in 0..k {
                            if !omitted[j] {
                                sc[j] += z_hat_w[i][j] * e;
                            }
                        }
                    }
                    for a in 0..k {
                        for b in 0..k {
                            meat_b[a][b] += sc[a] * sc[b];
                        }
                    }
                }
                let k_act = (0..k).filter(|&j| !omitted[j]).count();
                let dof_scale = if small && n > n_g + k_act {
                    ((n_c as f64) / ((n_c - 1) as f64))
                        * (((n - 1) as f64) / ((n - k_act - 1) as f64))
                } else {
                    (n_c as f64) / ((n_c - 1) as f64)
                };
                let v_b = crate::regression::sandwich_matrix(&bread_b, &meat_b, dof_scale);
                let mut v_full = vec![vec![0.0; p]; p];
                for a in 0..k {
                    for b in 0..k {
                        v_full[a][b] = v_b[a][b];
                    }
                }
                let mut vz = vec![0.0; k];
                for a in 0..k {
                    let mut s = 0.0;
                    for b in 0..k {
                        s += v_b[a][b] * z_grand[b];
                    }
                    vz[a] = s;
                    v_full[a][k] = -s;
                    v_full[k][a] = -s;
                }
                let z_vz: f64 = z_grand.iter().zip(&vz).map(|(z, v)| z * v).sum();
                v_full[k][k] = z_vz;
                vcov = v_full;
                Some(n_c)
            } else {
                None
            };
            let ses = diag_sqrt(&vcov);
            let (_, r2_b, r2_o) = r2_wbo_xtiv(y, z_reg, &coefs[..k], &groups);
            let tss_w: f64 = y_dm.iter().map(|v| v * v).sum();
            let r2_w = if tss_w > 0.0 {
                let rw = 1.0 - rss_w / tss_w;
                if rw < 0.0 { f64::NAN } else { rw }
            } else {
                f64::NAN
            };
            let slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
            let df_m = slopes.len();
            // For cluster VCE the (k+1)x(k+1) matrix is singular (_cons is a linear
            // combination of slopes), so test only active slope indices. With
            // conventional VCE, Stata's xtivreg, fe Wald chi2 includes _cons.
            let wald_idx: Vec<usize> = if cluster_keys.is_some() {
                slopes.clone()
            } else {
                (0..p).filter(|&j| j >= k || !omitted[j]).collect()
            };
            let (chi2, _, _) = wald_zero_subset(&coefs, &vcov, &wald_idx);
            let chi2_p = chi2_sf(chi2, df_m as f64);
            // Wooldridge (1990) F test that all u_i = 0:
            // Compare restricted 2nd-stage RSS (regressing y on [Z_hat_within + Z_bar, 1]) against within 2nd-stage RSS.
            let rss_w_hat: f64 = (0..n)
                .map(|i| {
                    let yh: f64 = z_hat_w[i].iter().zip(&coefs[..k]).map(|(a, b)| a * b).sum();
                    (y_dm[i] - yh).powi(2)
                })
                .sum();
            let mut z_hat_plus_bar = vec![vec![0.0; p]; n];
            for i in 0..n {
                for j in 0..k {
                    z_hat_plus_bar[i][j] = z_hat_w[i][j] + z_bar[i][j];
                }
                z_hat_plus_bar[i][k] = 1.0;
            }
            let (b_r2, _, _, _) = ols_with_omitted(&z_hat_plus_bar, y, None);
            let rss_r2_hat: f64 = (0..n)
                .map(|i| {
                    let yh: f64 = z_hat_plus_bar[i].iter().zip(&b_r2).map(|(a, b)| a * b).sum();
                    (y[i] - yh).powi(2)
                })
                .sum();
            let s2_e = rss_w / (df_rz.max(1) as f64);
            let f_f = if df_a > 0 && s2_e > 0.0 {
                (((rss_r2_hat - rss_w_hat) / (df_a as f64)) / s2_e).max(0.0)
            } else {
                0.0
            };
            let f_fp = f_sf(f_f, df_a as f64, df_rz.max(1) as f64);
            let rho = if sigma_u * sigma_u + sigma_e * sigma_e > 0.0 {
                (sigma_u * sigma_u) / (sigma_u * sigma_u + sigma_e * sigma_e)
            } else {
                0.0
            };
            // Note: in Stata xtivreg, fe, Header Wald chi2(k) = b' V_b^{-1} b where b is full slope vector!
            // Actually check test-027 Ex 1: Wald chi2(4) = 147926.58 (uncentered b'V^-1 b or centered? Check!).
            let (fn_val, fn_p) = if small && df_m > 0 && df_rz > 0 {
                let fv = chi2 / (df_m as f64);
                (Some(fv), Some(f_sf(fv, df_m as f64, df_rz as f64)))
            } else {
                (None, None)
            };
            Ok(XtivregOutput {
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
                df_m,
                df_a,
                df_rz,
                rank,
                r2_w,
                r2_b,
                r2_o,
                chi2,
                chi2_p,
                fn_val,
                fn_p,
                f_f: Some(f_f),
                f_fp: Some(f_fp),
                corr,
                sigma_u,
                sigma_e,
                rho,
                n_clust,
                panel_u,
            })
        }
        XtivregModel::Be => {
            let (coefs, vcov, omitted, rank) = compute_be();
            let ses = diag_sqrt(&vcov);
            let (r2_w, r2_b, r2_o) = r2_wbo_xtiv(y, z_reg, &coefs[..k], &groups);
            let slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
            let (chi2, df_m, chi2_p) = wald_zero_subset(&coefs, &vcov, &slopes);
            let df_rz_be = n_g.saturating_sub(rank);
            let (fn_val, fn_p) = if small && df_m > 0 && df_rz_be > 0 {
                let fv = chi2 / (df_m as f64);
                (Some(fv), Some(f_sf(fv, df_m as f64, df_rz_be as f64)))
            } else {
                (None, None)
            };
            Ok(XtivregOutput {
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
                df_m,
                df_a: 0,
                df_rz: df_rz_be,
                rank,
                r2_w,
                r2_b,
                r2_o,
                chi2,
                chi2_p,
                fn_val,
                fn_p,
                f_f: None,
                f_fp: None,
                corr: 0.0,
                sigma_u: 0.0,
                sigma_e: 0.0,
                rho: 0.0,
                n_clust: None,
                panel_u: Vec::new(),
            })
        }
        XtivregModel::G2sls | XtivregModel::Ec2sls => {
            // Variance components from within & between 2SLS
            let (_, _, _, _, _, _, _, _, rss_w, _) = compute_fe();
            let (b_be, _, _, _) = compute_be();
            let df_w = if nosa {
                n.saturating_sub(n_g)
            } else {
                n.saturating_sub(n_g + k)
            }
            .max(1) as f64;
            let sigma_e2 = rss_w / df_w;

            // Between residual sum of squares sum T_i * (y_bar_i - z_bar_i * b_be)^2
            let mut rss_b_star = 0.0;
            let mut z_b_full = Vec::with_capacity(n_g);
            let mut w_b = Vec::with_capacity(n_g);
            for gi in 0..n_g {
                let mut row = z_b[gi].clone();
                row.push(1.0);
                let yh: f64 = row.iter().zip(&b_be).map(|(a, b)| a * b).sum();
                let e = y_b[gi] - yh;
                rss_b_star += t_b[gi] * e * e;
                z_b_full.push(row);
                w_b.push(t_b[gi]);
            }
            let sigma_u2 = if nosa {
                ((rss_b_star - (n_g as f64) * sigma_e2) / (n as f64)).max(0.0)
            } else {
                let zpx = xtx_matrix(&z_b_full, Some(&w_b));
                let (zpx_inv, _) = invert_or_pinv(&zpx);
                let w_sq: Vec<f64> = w_b.iter().map(|t| t * t).collect();
                let zzz = xtx_matrix(&z_b_full, Some(&w_sq));
                let mut c_tr = 0.0;
                for a in 0..p {
                    for b in 0..p {
                        c_tr += zpx_inv[a][b] * zzz[b][a];
                    }
                }
                let den = (n as f64) - c_tr;
                if den > 0.0 {
                    ((rss_b_star - ((n_g.saturating_sub(p)) as f64) * sigma_e2) / den).max(0.0)
                } else {
                    0.0
                }
            };
            let sigma_e = sigma_e2.sqrt();
            let sigma_u = sigma_u2.sqrt();
            let rho = if sigma_u2 + sigma_e2 > 0.0 {
                sigma_u2 / (sigma_u2 + sigma_e2)
            } else {
                0.0
            };

            // GLS transform
            let mut y_star = vec![0.0; n];
            let mut z_star = vec![vec![0.0; p]; n];
            let mut x_g2 = vec![vec![0.0; m + 1]; n];
            let mut x_ec = vec![vec![0.0; 2 * m + 2]; n];
            for (_, g) in &groups {
                let ti = g.len() as f64;
                let denom = ti * sigma_u2 + sigma_e2;
                let theta_i = if denom > 0.0 {
                    1.0 - (sigma_e2 / denom).sqrt()
                } else {
                    0.0
                };
                for &i in g {
                    y_star[i] = y[i] - theta_i * y_bar[i];
                    for j in 0..k {
                        z_star[i][j] = z_reg[i][j] - theta_i * z_bar[i][j];
                    }
                    z_star[i][k] = 1.0 - theta_i;
                    for j in 0..m {
                        x_g2[i][j] = x_inst[i][j] - theta_i * x_bar[i][j];
                        x_ec[i][j] = x_dm[i][j];
                        x_ec[i][m + j] = x_bar[i][j];
                    }
                    x_g2[i][m] = 1.0 - theta_i;
                    x_ec[i][2 * m] = 1.0;
                    x_ec[i][2 * m + 1] = 1.0 - theta_i;
                }
            }
            let inst_mat = if matches!(model, XtivregModel::Ec2sls) {
                &x_ec
            } else {
                &x_g2
            };
            let (coefs, bread, omitted, rank, res, z_hat_re) =
                two_sls_core_with_xhat(&y_star, &z_star, inst_mat);
            let rss: f64 = res.iter().map(|e| e * e).sum();
            let df_r = n.saturating_sub(rank).max(1);
            let (vcov, n_clust) = if let Some(ckeys) = cluster_keys {
                let (v_raw, g) = cluster_sandwich_2sls(&z_hat_re, &res, ckeys, &bread, 1.0);
                let scale = if g > 1 {
                    (g as f64 / (g - 1) as f64) * (n.saturating_sub(1) as f64 / df_r as f64)
                } else {
                    1.0
                };
                (scale_mat(&v_raw, scale), Some(g))
            } else {
                let s2 = rss / (n.saturating_sub(p).max(1) as f64);
                (scale_mat(&bread, s2), None)
            };
            let ses = diag_sqrt(&vcov);
            let (r2_w, r2_b, r2_o) = r2_wbo_xtiv(y, z_reg, &coefs[..k], &groups);
            let slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
            let (chi2, df_m, chi2_p) = wald_zero_subset(&coefs, &vcov, &slopes);
            let df_rz_re = if small { n.saturating_sub(rank) } else { 0 };
            let (fn_val, fn_p) = if small && df_m > 0 && df_rz_re > 0 {
                let fv = chi2 / (df_m as f64);
                (Some(fv), Some(f_sf(fv, df_m as f64, df_rz_re as f64)))
            } else {
                (None, None)
            };
            Ok(XtivregOutput {
                model: if matches!(model, XtivregModel::Ec2sls) {
                    "ec2sls"
                } else {
                    "g2sls"
                },
                coefs,
                ses,
                vcov,
                omitted,
                n_obs: n,
                n_g,
                g_min,
                g_avg,
                g_max,
                df_m,
                df_a: 0,
                df_rz: df_rz_re,
                rank,
                r2_w,
                r2_b,
                r2_o,
                chi2,
                chi2_p,
                fn_val,
                fn_p,
                f_f: None,
                f_fp: None,
                corr: 0.0,
                sigma_u,
                sigma_e,
                rho,
                n_clust,
                panel_u: Vec::new(),
            })
        }
        XtivregModel::Fd => {
            // Note: caller must already supply differenced (y, z_reg, x_inst) with constant column
            let mut z_fd = Vec::with_capacity(n);
            let mut x_fd = Vec::with_capacity(n);
            for i in 0..n {
                let mut zr = z_reg[i].clone();
                let mut xr = x_inst[i].clone();
                if !noconstant {
                    zr.push(1.0);
                    xr.push(1.0);
                }
                z_fd.push(zr);
                x_fd.push(xr);
            }
            let (coefs, bread, omitted, rank, res, z_hat_fd) =
                two_sls_core_with_xhat(y, &z_fd, &x_fd);
            let rss: f64 = res.iter().map(|e| e * e).sum();
            let df_r = n.saturating_sub(rank).max(1);
            let (vcov, n_clust) = if let Some(ckeys) = cluster_keys {
                let (v_raw, g) = cluster_sandwich_2sls(&z_hat_fd, &res, ckeys, &bread, 1.0);
                let scale = if g > 1 {
                    (g as f64 / (g - 1) as f64) * (n.saturating_sub(1) as f64 / df_r as f64)
                } else {
                    1.0
                };
                (scale_mat(&v_raw, scale), Some(g))
            } else if robust {
                let mut meat = vec![vec![0.0; p]; p];
                for i in 0..n {
                    let e2 = res[i] * res[i];
                    for a in 0..p {
                        for b in a..p {
                            meat[a][b] += e2 * z_hat_fd[i][a] * z_hat_fd[i][b];
                        }
                    }
                }
                for a in 0..p {
                    for b in 0..a {
                        meat[a][b] = meat[b][a];
                    }
                }
                (sandwich_matrix(&bread, &meat, (n as f64) / (df_r as f64)), None)
            } else {
                (scale_mat(&bread, rss / (df_r as f64)), None)
            };
            let ses = diag_sqrt(&vcov);
            let slopes: Vec<usize> = (0..k).filter(|&j| !omitted[j]).collect();
            let (chi2, df_m, chi2_p) = wald_zero_subset(&coefs, &vcov, &slopes);
            let df_e = n_clust.map(|g| g.saturating_sub(1).max(1)).unwrap_or(df_r);
            let sigma_e = (rss / (df_e as f64)).sqrt();
            let (fn_val, fn_p) = if small && df_m > 0 && df_r > 0 {
                let fv = chi2 / (df_m as f64);
                (Some(fv), Some(f_sf(fv, df_m as f64, df_r as f64)))
            } else {
                (None, None)
            };
            Ok(XtivregOutput {
                model: "fd",
                coefs,
                ses,
                vcov,
                omitted,
                n_obs: n,
                n_g,
                g_min,
                g_avg,
                g_max,
                df_m,
                df_a: 0,
                df_rz: df_r,
                rank,
                r2_w: 0.0,
                r2_b: 0.0,
                r2_o: 0.0,
                chi2,
                chi2_p,
                fn_val,
                fn_p,
                f_f: None,
                f_fp: None,
                corr: 0.0,
                sigma_u: 0.0,
                sigma_e,
                rho: 0.0,
                n_clust,
                panel_u: Vec::new(),
            })
        }
    }
}

// ---------------------------------------------------------------------------
// 2. xthtaylor (Hausman–Taylor 1981 & Amemiya–MaCurdy 1986)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct XthtaylorOutput {
    pub title: &'static str, // "Hausman-Taylor" or "Amemiya-MaCurdy"
    pub coefs: Vec<f64>,     // [tv_exog, tv_endog, ti_exog, ti_endog, _cons]
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub n_obs: usize,
    pub n_g: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub t_con: bool,
    pub t_bar: f64,
    pub df_m: usize,
    pub rank: usize,
    pub chi2: f64,
    pub p: f64,
    pub sigma_u: f64,
    pub sigma_e: f64,
    pub rho: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xthtaylor_engine(
    y: &[f64],
    x1: &[Vec<f64>], // TV exogenous (n × k1)
    x2: &[Vec<f64>], // TV endogenous (n × k2)
    z1: &[Vec<f64>], // TI exogenous (n × g1)
    z2: &[Vec<f64>], // TI endogenous (n × g2)
    panel_keys: &[PanelKey],
    amacurdy: bool,
    time_vals: Option<&[f64]>,
) -> Result<XthtaylorOutput, String> {
    let n = y.len();
    let k1 = x1.first().map_or(0, Vec::len);
    let k2 = x2.first().map_or(0, Vec::len);
    let g1 = z1.first().map_or(0, Vec::len);
    let g2 = z2.first().map_or(0, Vec::len);
    if g2 == 0 && k2 == 0 {
        return Err(crate::errors::rc_err(
            198,
            "endog() required; no endogenous variables specified",
        ));
    }
    if k1 < g2 {
        return Err(crate::errors::rc_err(
            481,
            "model not identified; number of time-varying exogenous variables must be at least the number of time-invariant endogenous variables",
        ));
    }
    let k_all = k1 + k2 + g1 + g2;
    let p = k_all + 1;
    let mut groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, t_con) = group_size_stats(&groups);
    if amacurdy {
        let Some(tvals) = time_vals else {
            return Err(crate::errors::rc_err(
                459,
                "time variable required for option amacurdy; use xtset",
            ));
        };
        let first_len = groups[0].1.len();
        let mut ref_times: Option<Vec<f64>> = None;
        for (_, g) in &mut groups {
            if g.len() != first_len {
                return Err(crate::errors::rc_err(
                    498,
                    "amacurdy requires balanced panels",
                ));
            }
            g.sort_by(|&a, &b| tvals[a].total_cmp(&tvals[b]));
            let cur_t: Vec<f64> = g.iter().map(|&i| tvals[i]).collect();
            if let Some(ref rt) = ref_times {
                if cur_t.iter().zip(rt).any(|(a, b)| (a - b).abs() > 1e-9) {
                    return Err(crate::errors::rc_err(
                        498,
                        "amacurdy requires common time periods across panels",
                    ));
                }
            } else {
                ref_times = Some(cur_t);
            }
        }
    }
    let t_bar = (n_g as f64) / groups.iter().map(|(_, g)| 1.0 / (g.len() as f64)).sum::<f64>();

    // Step 1: within regression on [x1, x2]
    let k_tv = k1 + k2;
    let mut y_dm = vec![0.0; n];
    let mut x_dm = vec![vec![0.0; k_tv]; n];
    let mut y_bar = vec![0.0; n];
    let mut x1_bar = vec![vec![0.0; k1]; n];
    let mut x2_bar = vec![vec![0.0; k2]; n];
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let yb = g.iter().map(|&i| y[i]).sum::<f64>() / ti;
        let mut m1 = vec![0.0; k1];
        let mut m2 = vec![0.0; k2];
        for &i in g {
            for j in 0..k1 {
                m1[j] += x1[i][j];
            }
            for j in 0..k2 {
                m2[j] += x2[i][j];
            }
        }
        for v in &mut m1 {
            *v /= ti;
        }
        for v in &mut m2 {
            *v /= ti;
        }
        for &i in g {
            y_bar[i] = yb;
            y_dm[i] = y[i] - yb;
            for j in 0..k1 {
                x1_bar[i][j] = m1[j];
                x_dm[i][j] = x1[i][j] - m1[j];
            }
            for j in 0..k2 {
                x2_bar[i][j] = m2[j];
                x_dm[i][k1 + j] = x2[i][j] - m2[j];
            }
        }
    }
    let (beta_w, _, _, _) = ols_with_omitted(&x_dm, &y_dm, None);
    let rss_w: f64 = (0..n)
        .map(|i| (y_dm[i] - x_dm[i].iter().zip(&beta_w).map(|(a, b)| a * b).sum::<f64>()).powi(2))
        .sum();
    let sigma_e2 = rss_w / (n.saturating_sub(n_g).max(1) as f64);

    // Step 2: Intermediate IV regression of d_it = y_bar - x1_bar*b1w - x2_bar*b2w on [z1, z2, 1] with instruments [x1, z1, 1]
    let d_it: Vec<f64> = (0..n)
        .map(|i| {
            let mut v = y_bar[i];
            for j in 0..k1 {
                v -= x1_bar[i][j] * beta_w[j];
            }
            for j in 0..k2 {
                v -= x2_bar[i][j] * beta_w[k1 + j];
            }
            v
        })
        .collect();
    let mut z_rhs = Vec::with_capacity(n);
    let mut z_iv = Vec::with_capacity(n);
    for i in 0..n {
        let mut r = Vec::with_capacity(g1 + g2 + 1);
        r.extend_from_slice(&z1[i]);
        r.extend_from_slice(&z2[i]);
        r.push(1.0);
        z_rhs.push(r);
        let mut iv = Vec::with_capacity(k1 + g1 + 1);
        iv.extend_from_slice(&x1[i]);
        iv.extend_from_slice(&z1[i]);
        iv.push(1.0);
        z_iv.push(iv);
    }
    let (delta_iv, _, _, _, _) = two_sls_core(&d_it, &z_rhs, &z_iv);

    // Step 3: Estimate sigma_u^2 from panel means of e_hat
    let mut s2 = 0.0;
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let mut ebar = 0.0;
        for &i in g {
            let mut pred = delta_iv[g1 + g2];
            for j in 0..k1 {
                pred += x1[i][j] * beta_w[j];
            }
            for j in 0..k2 {
                pred += x2[i][j] * beta_w[k1 + j];
            }
            for j in 0..g1 {
                pred += z1[i][j] * delta_iv[j];
            }
            for j in 0..g2 {
                pred += z2[i][j] * delta_iv[g1 + j];
            }
            ebar += y[i] - pred;
        }
        ebar /= ti;
        s2 += ebar * ebar;
    }
    s2 /= n_g as f64;
    let sigma_u2 = (s2 - sigma_e2 / t_bar).max(0.0);
    let sigma_e = sigma_e2.sqrt();
    let sigma_u = sigma_u2.sqrt();
    let rho = if sigma_u2 + sigma_e2 > 0.0 {
        sigma_u2 / (sigma_u2 + sigma_e2)
    } else {
        0.0
    };

    // Step 4: GLS transform all vars; instruments are [X_dm, X1_bar (or X1_breve for AM), Z1, 1]
    let t_am = if amacurdy { g_min } else { 0 };
    let n_inst = k_tv + (if amacurdy { t_am * k1 } else { k1 }) + g1 + 1;
    let mut y_star = vec![0.0; n];
    let mut w_star = vec![vec![0.0; p]; n];
    let mut iv_mat = vec![vec![0.0; n_inst]; n];
    for (_, g) in &groups {
        let ti = g.len() as f64;
        let th = 1.0 - (sigma_e2 / (ti * sigma_u2 + sigma_e2)).sqrt();
        // Precompute AM row of x1 across all t for panel i
        let x1_panel: Vec<f64> = if amacurdy {
            let mut v = Vec::with_capacity(t_am * k1);
            for &row_t in &g[..t_am] {
                v.extend_from_slice(&x1[row_t]);
            }
            v
        } else {
            Vec::new()
        };
        for &i in g {
            y_star[i] = y[i] - th * y_bar[i];
            let mut c = 0;
            for j in 0..k1 {
                w_star[i][c] = x1[i][j] - th * x1_bar[i][j];
                c += 1;
            }
            for j in 0..k2 {
                w_star[i][c] = x2[i][j] - th * x2_bar[i][j];
                c += 1;
            }
            for j in 0..g1 {
                w_star[i][c] = (1.0 - th) * z1[i][j];
                c += 1;
            }
            for j in 0..g2 {
                w_star[i][c] = (1.0 - th) * z2[i][j];
                c += 1;
            }
            w_star[i][c] = 1.0 - th;

            let mut ic = 0;
            for j in 0..k_tv {
                iv_mat[i][ic] = x_dm[i][j];
                ic += 1;
            }
            if amacurdy {
                for &v in &x1_panel {
                    iv_mat[i][ic] = v;
                    ic += 1;
                }
            } else {
                for j in 0..k1 {
                    iv_mat[i][ic] = x1_bar[i][j];
                    ic += 1;
                }
            }
            for j in 0..g1 {
                iv_mat[i][ic] = z1[i][j];
                ic += 1;
            }
            iv_mat[i][ic] = 1.0;
        }
    }

    let (coefs, bread, _, rank, res) = two_sls_core(&y_star, &w_star, &iv_mat);
    let rss: f64 = res.iter().map(|e| e * e).sum();
    let s2_final = rss / (n.saturating_sub(p).max(1) as f64);
    let vcov = scale_mat(&bread, s2_final);
    let ses = diag_sqrt(&vcov);
    let slopes: Vec<usize> = (0..k_all).collect();
    let (chi2, df_m, p_val) = wald_zero_subset(&coefs, &vcov, &slopes);

    Ok(XthtaylorOutput {
        title: if amacurdy {
            "Amemiya-MaCurdy"
        } else {
            "Hausman-Taylor"
        },
        coefs,
        ses,
        vcov,
        n_obs: n,
        n_g,
        g_min,
        g_avg,
        g_max,
        t_con,
        t_bar,
        df_m,
        rank,
        chi2,
        p: p_val,
        sigma_u,
        sigma_e,
        rho,
    })
}

// ---------------------------------------------------------------------------
// 3. xtfrontier (Battese–Coelli 1992 ti / tvd, production / cost, constraints)
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct XtfrontierOutput {
    pub model: &'static str, // "ti" or "tvd"
    pub is_cost: bool,
    pub coefs: Vec<f64>,     // [beta..., _cons, lnsigma2, lgtgamma, mu (, eta)]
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
    pub ll: f64,
    pub chi2: f64,
    pub p: f64,
    pub sigma2: f64,
    pub se_sigma2: f64,
    pub gamma: f64,
    pub se_gamma: f64,
    pub sigma_u2: f64,
    pub se_sigma_u2: f64,
    pub sigma_v2: f64,
    pub se_sigma_v2: f64,
    pub sigma_u: f64,
    pub sigma_v: f64,
    pub converged: bool,
}

#[allow(clippy::too_many_arguments)]
pub fn fit_xtfrontier_engine(
    y: &[f64],
    x: &[Vec<f64>], // NO constant (added internally unless noconstant)
    panel_keys: &[PanelKey],
    time_vals: Option<&[f64]>,
    is_tvd: bool,
    is_cost: bool,
    eta_zero_constrained: bool,
    noconstant: bool,
) -> Result<XtfrontierOutput, String> {
    let n = y.len();
    let k_full = x.first().map_or(0, Vec::len);
    let s = if is_cost { -1.0 } else { 1.0 };
    let groups = group_indices(panel_keys);
    let (n_g, g_min, g_avg, g_max, t_con) = group_size_stats(&groups);
    if is_tvd && (time_vals.is_none() || time_vals.unwrap().iter().any(|t| !t.is_finite())) {
        return Err(crate::errors::rc_err(
            459,
            "must specify panelvar and timevar; use xtset",
        ));
    }
    let cons_flag = usize::from(!noconstant);
    let p_b = k_full + cons_flag; // beta + optional cons

    // Precompute t_i - T_i per panel for tvd
    let mut dt_vec = vec![0.0; n];
    if is_tvd {
        if let Some(tv) = time_vals {
            for (_, g) in &groups {
                let t_max = g.iter().map(|&i| tv[i]).fold(f64::NEG_INFINITY, f64::max);
                for &i in g {
                    dt_vec[i] = tv[i] - t_max; // <= 0
                }
            }
        }
    }

    // Detect collinear regressor columns left-to-right before BFGS.
    let mut x_c = Vec::with_capacity(n);
    for row in x {
        let mut r = row.clone();
        if !noconstant {
            r.push(1.0);
        }
        x_c.push(r);
    }
    let (b0_full, _, om_c, _) = ols_with_omitted(&x_c, y, None);
    let active_cols: Vec<usize> = (0..k_full).filter(|&j| !om_c[j]).collect();
    let k = active_cols.len();
    let xw: Vec<Vec<f64>> = x
        .iter()
        .map(|r| active_cols.iter().map(|&j| r[j]).collect())
        .collect();
    let pw = k + cons_flag;
    let b0: Vec<f64> = if k == k_full {
        b0_full[..p_b].to_vec()
    } else {
        let mut xc = Vec::with_capacity(n);
        for row in &xw {
            let mut r = row.clone();
            if !noconstant {
                r.push(1.0);
            }
            xc.push(r);
        }
        ols_with_omitted(&xc, y, None).0
    };
    let rss0: f64 = (0..n)
        .map(|i| (y[i] - xw[i].iter().zip(&b0).map(|(a, b)| a * b).sum::<f64>()).powi(2))
        .sum();
    let s2_0 = (rss0 / (n as f64)).max(0.05);

    // Free parameter vector:
    //   [beta_w (0..k), (cons), lnsigma2, lgtgamma, mu (, eta)]
    let fit_eta = is_tvd && !eta_zero_constrained;
    let d_free = pw + 3 + if fit_eta { 1 } else { 0 };
    let mut init = vec![0.0; d_free];
    init[..pw].copy_from_slice(&b0[..pw]);
    init[pw] = (s2_0 * 2.0).ln();
    init[pw + 1] = 0.0; // gamma = 0.5
    init[pw + 2] = 0.0; // mu = 0
    if fit_eta {
        init[pw + 3] = 0.0;
    }

    let neg_sf_ll = |theta: &[f64]| -> f64 {
        let lns2 = theta[pw].clamp(-12.0, 12.0);
        let lgtg = theta[pw + 1].clamp(-12.0, 12.0);
        let mu = theta[pw + 2];
        let eta = if fit_eta { theta[pw + 3] } else { 0.0 };
        let sigma2 = lns2.exp();
        let gamma = 1.0 / (1.0 + (-lgtg).exp());
        let one_m_g = (1.0 - gamma).max(1e-12);
        let g_s2 = (gamma * sigma2).max(1e-15);
        let z_tilde = mu / g_s2.sqrt();
        let ln_phi_zt = ln_normal_cdf(z_tilde);
        let mut ll = -0.5 * (n as f64) * ((2.0 * std::f64::consts::PI).ln() + lns2)
            - 0.5 * ((n - n_g) as f64) * one_m_g.ln()
            - (n_g as f64) * ln_phi_zt
            - 0.5 * (n_g as f64) * z_tilde * z_tilde;
        let inv_omgs2 = 1.0 / (one_m_g * sigma2);
        for (_, g) in &groups {
            let mut sum_eta2 = 0.0;
            let mut sum_eta_e = 0.0;
            let mut sum_e2 = 0.0;
            for &i in g {
                let mut xb = if noconstant { 0.0 } else { theta[k] };
                let row = &xw[i];
                for j in 0..k {
                    xb += row[j] * theta[j];
                }
                let e = y[i] - xb;
                let eta_it = if fit_eta {
                    (-eta * dt_vec[i]).clamp(-500.0, 500.0).exp()
                } else {
                    1.0
                };
                sum_eta2 += eta_it * eta_it;
                sum_eta_e += eta_it * e;
                sum_e2 += e * e;
            }
            let denom_f = 1.0 + (sum_eta2 - 1.0) * gamma;
            if denom_f <= 1e-15 || !denom_f.is_finite() {
                return f64::NEG_INFINITY;
            }
            let z_star = (mu * one_m_g - s * gamma * sum_eta_e)
                / (gamma * one_m_g * sigma2 * denom_f).sqrt();
            ll += -0.5 * denom_f.ln() + ln_normal_cdf(z_star) + 0.5 * z_star * z_star
                - 0.5 * sum_e2 * inv_omgs2;
        }
        ll
    };

    let (mut theta_hat, mut ll, mut n_iters) = maximize_bfgs(&neg_sf_ll, &init, 250, 1e-9);
    // Try a second start with larger variance if optimization looks flat
    let mut init2 = init.clone();
    init2[pw] = (s2_0 * 3.0).ln();
    init2[pw + 1] = 1.0;
    let (th2, ll2, iters2) = maximize_bfgs(&neg_sf_ll, &init2, 250, 1e-9);
    if ll2.is_finite() && (!ll.is_finite() || ll2 > ll) {
        theta_hat = th2;
        ll = ll2;
        n_iters = iters2;
    }
    let converged = n_iters < 250 && ll.is_finite();

    let vcov_free = oim_vcov(&neg_sf_ll, &theta_hat);
    let ses_free = diag_sqrt(&vcov_free);

    // Pack output vector in Stata's display/storage order: [beta, (cons), lnsigma2, lgtgamma, mu (, eta)]
    let d_full = k_full + cons_flag + 3 + usize::from(is_tvd);
    let aux_off_full = k_full + cons_flag;
    let mut free_to_full: Vec<(usize, usize)> = Vec::new();
    for (a, &j) in active_cols.iter().enumerate() {
        free_to_full.push((a, j));
    }
    if !noconstant {
        free_to_full.push((k, k_full));
    }
    for a in 0..(3 + usize::from(fit_eta)) {
        free_to_full.push((pw + a, aux_off_full + a));
    }
    let mut coefs = vec![0.0; d_full];
    let mut ses = vec![0.0; d_full];
    let mut vcov = vec![vec![0.0; d_full]; d_full];
    let mut omitted = vec![false; d_full];
    for j in 0..k_full {
        if om_c[j] {
            omitted[j] = true;
        }
    }
    for &(a, fa) in &free_to_full {
        coefs[fa] = theta_hat[a];
        ses[fa] = ses_free[a];
        for &(b, fb) in &free_to_full {
            vcov[fa][fb] = vcov_free[a][b];
        }
    }
    if is_tvd && eta_zero_constrained {
        omitted[d_full - 1] = true;
    }

    // Transform lnsigma2, lgtgamma -> sigma2, gamma, sigma_u2, sigma_v2 with delta-method SEs
    let lns2 = theta_hat[pw];
    let lgtg = theta_hat[pw + 1];
    let sigma2 = lns2.exp();
    let gamma = 1.0 / (1.0 + (-lgtg).exp());
    let dg = gamma * (1.0 - gamma);
    let sigma_u2 = gamma * sigma2;
    let sigma_v2 = (1.0 - gamma) * sigma2;
    let v_ll = vcov_free[pw][pw];
    let v_gg = vcov_free[pw + 1][pw + 1];
    let v_lg = vcov_free[pw][pw + 1];
    let se_sigma2 = (sigma2 * sigma2 * v_ll).max(0.0).sqrt();
    let se_gamma = (dg * dg * v_gg).max(0.0).sqrt();
    let se_sigma_u2 = (sigma_u2 * sigma_u2 * v_ll
        + 2.0 * sigma_u2 * (sigma2 * dg) * v_lg
        + (sigma2 * dg).powi(2) * v_gg)
        .max(0.0)
        .sqrt();
    let se_sigma_v2 = (sigma_v2 * sigma_v2 * v_ll
        - 2.0 * sigma_v2 * (sigma2 * dg) * v_lg
        + (sigma2 * dg).powi(2) * v_gg)
        .max(0.0)
        .sqrt();

    let slopes: Vec<usize> = (0..k_full).filter(|&j| !omitted[j]).collect();
    let (chi2, df_m, p_val) = wald_zero_subset(&coefs, &vcov, &slopes);
    let _ = (mat_mul, mat_vec, pinv_symmetric, normal_cdf);

    Ok(XtfrontierOutput {
        model: if is_tvd { "tvd" } else { "ti" },
        is_cost,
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
        ll,
        chi2,
        p: p_val,
        sigma2,
        se_sigma2,
        gamma,
        se_gamma,
        sigma_u2,
        se_sigma_u2,
        sigma_v2,
        se_sigma_v2,
        sigma_u: sigma_u2.sqrt(),
        sigma_v: sigma_v2.sqrt(),
        converged,
    })
}

/// Compute Battese–Coelli (1992) panel frontier predictions `(u, m, te)` for each row.
#[allow(clippy::too_many_arguments)]
pub fn xtfrontier_predict_ume(
    y: &[f64],
    x: &[Vec<f64>],
    panel_keys: &[PanelKey],
    time_vals: Option<&[f64]>,
    beta: &[f64],
    cons: f64,
    sigma_u2: f64,
    sigma_v2: f64,
    mu: f64,
    eta: f64,
    is_tvd: bool,
    is_cost: bool,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = y.len();
    let s = if is_cost { -1.0 } else { 1.0 };
    let groups = group_indices(panel_keys);
    let mut u_out = vec![f64::NAN; n];
    let mut m_out = vec![f64::NAN; n];
    let mut te_out = vec![f64::NAN; n];

    let mut dt_vec = vec![0.0; n];
    if is_tvd {
        if let Some(tvs) = time_vals {
            for (_, g) in &groups {
                let t_max = g
                    .iter()
                    .map(|&i| tvs[i])
                    .fold(f64::NEG_INFINITY, f64::max);
                for &i in g {
                    dt_vec[i] = tvs[i] - t_max;
                }
            }
        }
    }

    let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
    for (_, g) in &groups {
        let mut sum_eta_e = 0.0;
        let mut sum_eta2 = 0.0;
        let mut etas = Vec::with_capacity(g.len());
        for &i in g {
            let eta_it = if is_tvd {
                (-eta * dt_vec[i]).clamp(-500.0, 500.0).exp()
            } else {
                1.0
            };
            let xb: f64 = cons + x[i].iter().zip(beta).map(|(xv, bv)| xv * bv).sum::<f64>();
            let e_it = y[i] - xb;
            sum_eta_e += eta_it * e_it;
            sum_eta2 += eta_it * eta_it;
            etas.push((i, eta_it));
        }
        let denom = (sigma_v2 + sigma_u2 * sum_eta2).max(1e-300);
        let mu_star = (mu * sigma_v2 - s * sigma_u2 * sum_eta_e) / denom;
        let sig_star = (sigma_u2 * sigma_v2 / denom).max(1e-300).sqrt();
        let z_star = mu_star / sig_star;
        let ln_phi_z = ln_normal_cdf(z_star);
        let mill_z = (-0.5 * z_star * z_star - ln_phi_z).exp() * inv_sqrt_2pi;
        let e_ui = mu_star + sig_star * mill_z;
        let m_ui = mu_star.max(0.0);

        for (i, eta_it) in etas {
            u_out[i] = eta_it * e_ui;
            m_out[i] = eta_it * m_ui;
            // E[exp(-s * eta_it * u_i) | e_i] where s = +1 (production) or s = -1 (cost)
            let z_shift = z_star - s * eta_it * sig_star;
            let ln_phi_shift = ln_normal_cdf(z_shift);
            let ln_te = ln_phi_shift - ln_phi_z - s * eta_it * mu_star
                + 0.5 * (eta_it * sig_star).powi(2);
            te_out[i] = ln_te.exp();
        }
    }
    (u_out, m_out, te_out)
}

#[cfg(test)]
mod pr2_tests {
    use super::*;
    use crate::xt::PanelKey;

    #[test]
    fn xtfrontier_cost_te_exceeds_unity_and_inverts_production_sign() {
        let pkeys = vec![
            PanelKey::from_num(1.0).unwrap(),
            PanelKey::from_num(1.0).unwrap(),
            PanelKey::from_num(2.0).unwrap(),
            PanelKey::from_num(2.0).unwrap(),
        ];
        let x = vec![vec![1.0], vec![2.0], vec![1.5], vec![2.5]];
        let y_prod = vec![1.1, 1.6, 1.65, 2.15];
        let y_cost = vec![1.9, 2.4, 1.85, 2.35];

        let (u_p, _, te_p) = xtfrontier_predict_ume(
            &y_prod, &x, &pkeys, None, &[0.5], 1.0, 0.25, 0.04, 0.2, 0.0, false, false,
        );
        let (u_c, _, te_c) = xtfrontier_predict_ume(
            &y_cost, &x, &pkeys, None, &[0.5], 1.0, 0.25, 0.04, 0.2, 0.0, false, true,
        );
        for i in 0..4 {
            assert!((u_p[i] - u_c[i]).abs() < 1e-12, "u mismatch at {i}: {} vs {}", u_p[i], u_c[i]);
            assert!(te_p[i] > 0.0 && te_p[i] < 1.0, "prod te = {}", te_p[i]);
            assert!(te_c[i] > 1.0, "cost te = {}", te_c[i]);
        }
    }

    #[test]
    fn xtivreg_fe_cluster_wald_chi2_is_nonzero_and_uses_projected_endog() {
        let mut y = Vec::new();
        let mut z_reg = Vec::new();
        let mut x_inst = Vec::new();
        let mut pkeys = Vec::new();
        let mut ckeys = Vec::new();
        for p in 0..6 {
            let c = (p / 2) as f64;
            for t in 0..4 {
                let iv = ((p * 7 + t * 3) % 5) as f64 - 2.0 + 0.3 * (t as f64);
                let ex = (t as f64) * 0.5 - 0.1 * (p as f64);
                let u_endog = 0.4 * (((p + t) % 3) as f64 - 1.0);
                let endog = 0.8 * iv + 0.3 * ex + u_endog;
                let y_it = (p as f64) + 1.5 * endog - 0.7 * ex + 0.5 * u_endog;
                y.push(y_it);
                z_reg.push(vec![endog, ex]);
                x_inst.push(vec![ex, iv]);
                pkeys.push(PanelKey::from_num(p as f64).unwrap());
                ckeys.push(PanelKey::from_num(c).unwrap());
            }
        }
        let res = fit_xtivreg_engine(
            &y,
            &z_reg,
            &x_inst,
            &pkeys,
            XtivregModel::Fe,
            false,
            true,
            false,
            Some(&ckeys),
            false,
        )
        .expect("xtivreg fe cluster");
        assert_eq!(res.df_m, 2);
        assert!(res.chi2 > 10.0, "expected nonzero slope Wald chi2, got {}", res.chi2);
    }
}
