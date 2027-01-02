use std::collections::HashMap;

use crate::dataset::{default_format, Cell, Dataset, VariableMeta};
use crate::errors::rc_err;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::regression::{chi2_sf, invert_matrix, normal_cdf, normal_inv_cdf};
use crate::sem::linear_engine::{
    compute_cd, eval_group_matrices, mat_mul, mat_t, spd_inv_logdet,
};
use crate::sem::{SemFitResult, SemGroupData, SemGroupMatrices, SemParamKind, SemParamMeta};
use dta::stata::dta::variable_type::VariableType;

/// Helper: make a StataMatrix from 2D Vec.
pub(crate) fn mat2d_to_stata(
    data: &[Vec<f64>],
    row_names: Vec<String>,
    col_names: Vec<String>,
) -> StataMatrix {
    let rows = data.len();
    let cols = if rows > 0 { data[0].len() } else { 0 };
    let flat: Vec<f64> = data.iter().flat_map(|r| r.iter().copied()).collect();
    StataMatrix {
        rows,
        cols,
        data: flat,
        row_eqs: vec![String::new(); rows],
        col_eqs: vec![String::new(); cols],
        row_names,
        col_names,
    }
}

/// Noncentral chi-square CDF P(chi2(df, ncp) <= x) via Poisson-mixture of central chi2 CDFs.
fn nc_chi2_cdf(x: f64, df: f64, ncp: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if ncp <= 1e-12 {
        return 1.0 - chi2_sf(x, df);
    }
    let half = 0.5 * ncp;
    // Start near mode j0 = floor(half)
    let j0 = half.floor().max(0.0) as usize;
    let log_p = |j: usize| -> f64 {
        let jf = j as f64;
        -half + jf * half.ln() - ln_gamma(jf + 1.0)
    };
    let mut sum = 0.0;
    // Sum upward
    for j in j0..j0 + 200 {
        let w = log_p(j).exp();
        if w < 1e-14 && j > j0 + 5 {
            break;
        }
        sum += w * (1.0 - chi2_sf(x, df + 2.0 * j as f64));
    }
    // Sum downward
    if j0 > 0 {
        for j in (0..j0).rev() {
            let w = log_p(j).exp();
            if w < 1e-14 {
                break;
            }
            sum += w * (1.0 - chi2_sf(x, df + 2.0 * j as f64));
        }
    }
    sum.clamp(0.0, 1.0)
}

fn ln_gamma(z: f64) -> f64 {
    // Lanczos approximation (g=7, n=9)
    const COEF: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.5203681218851,
        -1259.1392167224028,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507343278686905,
        -0.13857109526572012,
        9.984_369_578_019_572e-6,
        1.5056327351493116e-7,
    ];
    if z < 0.5 {
        std::f64::consts::PI.ln() - (std::f64::consts::PI * z).sin().ln() - ln_gamma(1.0 - z)
    } else {
        let zm = z - 1.0;
        let mut x = COEF[0];
        for (i, &c) in COEF[1..].iter().enumerate() {
            x += c / (zm + (i + 1) as f64);
        }
        let t = zm + 7.5;
        0.5 * (2.0 * std::f64::consts::PI).ln() + (zm + 0.5) * t.ln() - t + x.ln()
    }
}

/// Invert noncentral chi-square CDF for ncp given observed x, df, target CDF probability.
fn solve_ncp(x: f64, df: f64, target_cdf: f64) -> f64 {
    if (1.0 - chi2_sf(x, df)) < target_cdf {
        return 0.0;
    }
    let mut lo = 0.0;
    let mut hi = (x - df).max(1.0) * 2.0 + 20.0;
    while nc_chi2_cdf(x, df, hi) > target_cdf && hi < 1e7 {
        hi *= 2.0;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if nc_chi2_cdf(x, df, mid) > target_cdf {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Compute SRMR for a single group.
fn compute_srmr_group(gd: &SemGroupData, gm: &SemGroupMatrices, mean_structure: bool) -> f64 {
    let p = gd.cov_ml.len();
    if p == 0 {
        return 0.0;
    }
    let mut sum_sq = 0.0;
    let mut cnt = 0.0;
    for i in 0..p {
        let si = gd.cov_ml[i][i].max(1e-12).sqrt();
        for j in 0..=i {
            let sj = gd.cov_ml[j][j].max(1e-12).sqrt();
            let sr = (gd.cov_ml[i][j] - gm.sigma[i][j]) / (si * sj);
            sum_sq += sr * sr;
            cnt += 1.0;
        }
    }
    if mean_structure && gd.has_means {
        for i in 0..p {
            let si = gd.cov_ml[i][i].max(1e-12).sqrt();
            let sm = (gd.means[i] - gm.mu[i]) / si;
            sum_sq += sm * sm;
            cnt += 1.0;
        }
    }
    if cnt > 0.0 {
        (sum_sq / cnt).sqrt()
    } else {
        0.0
    }
}

pub fn estat_gof(
    fit: &SemFitResult,
    args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let mut r_sc = HashMap::new();
    let r_mat = HashMap::new();
    let n = fit.n_total as f64;
    let k = fit.rank as f64;
    let g = fit.groups.len() as f64;
    let df_ms = fit.df_ms;
    let df_bs = fit.df_bs;
    let chi2_ms = fit.chi2_ms;
    let chi2_bs = fit.chi2_bs;

    let rmsea = if df_ms > 0.0 && n > g {
        (((chi2_ms - df_ms) / (df_ms * (n - g))).max(0.0)).sqrt()
    } else {
        0.0
    };
    let ncp_lo = solve_ncp(chi2_ms, df_ms, 0.95);
    let ncp_hi = solve_ncp(chi2_ms, df_ms, 0.05);
    let lb90 = if df_ms > 0.0 && n > g {
        (ncp_lo / (df_ms * (n - g))).max(0.0).sqrt()
    } else {
        0.0
    };
    let ub90 = if df_ms > 0.0 && n > g {
        (ncp_hi / (df_ms * (n - g))).max(0.0).sqrt()
    } else {
        0.0
    };
    let pclose = if df_ms > 0.0 && n > g {
        let ncp05 = 0.05 * 0.05 * df_ms * (n - g);
        1.0 - nc_chi2_cdf(chi2_ms, df_ms, ncp05)
    } else {
        1.0
    };

    let aic = -2.0 * fit.ll + 2.0 * k;
    let bic = -2.0 * fit.ll + k * n.ln();

    let cfi = if (chi2_bs - df_bs) > 0.0 {
        (1.0 - (chi2_ms - df_ms).max(0.0) / (chi2_bs - df_bs).max(1e-12)).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let tli = if df_ms > 0.0 && df_bs > 0.0 && (chi2_bs / df_bs - 1.0).abs() > 1e-12 {
        (chi2_bs / df_bs - chi2_ms / df_ms) / (chi2_bs / df_bs - 1.0)
    } else {
        1.0
    };

    // Multi-group SRMR: unweighted RMS across groups (covariance residuals only)
    let mut srmr_sum = 0.0;
    for (gi, gd) in fit.groups.iter().enumerate() {
        let s_g = compute_srmr_group(gd, &fit.group_mats[gi], false);
        srmr_sum += s_g * s_g;
    }
    let srmr = if !fit.groups.is_empty() {
        (srmr_sum / fit.groups.len() as f64).sqrt()
    } else {
        0.0
    };
    let cd = if fit.groups.len() > 1 {
        // Weighted overall CD across groups
        let mut s = 0.0;
        let mut wt = 0.0;
        for (gi, gd) in fit.groups.iter().enumerate() {
            s += gd.w_sum * compute_cd(&fit.group_mats[gi], gd, fit.oy_vars.len(), fit.ox_vars.len());
            wt += gd.w_sum;
        }
        if wt > 0.0 { s / wt } else { fit.cd }
    } else {
        fit.cd
    };

    if !quiet {
        println!();
        println!("+------------------------------------------------------------------------+");
        println!("| Fit statistic        |      Value   Description                        |");
        println!("|----------------------+-------------------------------------------------|");
        println!("| Likelihood ratio     |                                                 |");
        println!("|         chi2_ms({:>3.0}) | {:>10.3}   model vs. saturated                |", df_ms, chi2_ms);
        println!("|            p > chi2  | {:>10.4}                                      |", fit.p_ms);
        println!("|        chi2_bs({:>3.0}) | {:>10.3}   baseline vs. saturated             |", df_bs, chi2_bs);
        println!("|            p > chi2  | {:>10.4}                                      |", fit.p_bs);
        println!("|----------------------+-------------------------------------------------|");
        println!("| Population error     |                                                 |");
        println!("|                RMSEA | {:>10.3}   Root mean squared error of approx. |", rmsea);
        println!("| 90% CI, lower bound  | {:>10.3}                                      |", lb90);
        println!("|         upper bound  | {:>10.3}                                      |", ub90);
        println!("|               pclose | {:>10.3}   Probability RMSEA <= 0.05          |", pclose);
        println!("|----------------------+-------------------------------------------------|");
        println!("| Information criteria |                                                 |");
        println!("|                  AIC | {:>10.3}   Akaike's information criterion     |", aic);
        println!("|                  BIC | {:>10.3}   Bayesian information criterion     |", bic);
        println!("|----------------------+-------------------------------------------------|");
        println!("| Baseline comparison  |                                                 |");
        println!("|                  CFI | {:>10.3}   Comparative fit index              |", cfi);
        println!("|                  TLI | {:>10.3}   Tucker-Lewis index                 |", tli);
        println!("|----------------------+-------------------------------------------------|");
        println!("| Size of residuals    |                                                 |");
        println!("|                 SRMR | {:>10.3}   Standardized root mean sq. resid.  |", srmr);
        println!("|                   CD | {:>10.3}   Coefficient of determination       |", cd);
        println!("+------------------------------------------------------------------------+");
        if args.to_ascii_lowercase().contains("resid") {
            println!("                SRMR   {:>10.3}", srmr);
            println!("                  CD   {:>10.3}", cd);
        }
    }

    r_sc.insert("chi2_ms".to_string(), Cell::Number(chi2_ms));
    r_sc.insert("df_ms".to_string(), Cell::Number(df_ms));
    r_sc.insert("p_ms".to_string(), Cell::Number(fit.p_ms));
    r_sc.insert("chi2_bs".to_string(), Cell::Number(chi2_bs));
    r_sc.insert("df_bs".to_string(), Cell::Number(df_bs));
    r_sc.insert("p_bs".to_string(), Cell::Number(fit.p_bs));
    r_sc.insert("rmsea".to_string(), Cell::Number(rmsea));
    r_sc.insert("lb90_rmsea".to_string(), Cell::Number(lb90));
    r_sc.insert("ub90_rmsea".to_string(), Cell::Number(ub90));
    r_sc.insert("pclose".to_string(), Cell::Number(pclose));
    r_sc.insert("aic".to_string(), Cell::Number(aic));
    r_sc.insert("bic".to_string(), Cell::Number(bic));
    r_sc.insert("cfi".to_string(), Cell::Number(cfi));
    r_sc.insert("tli".to_string(), Cell::Number(tli));
    r_sc.insert("srmr".to_string(), Cell::Number(srmr));
    r_sc.insert("cd".to_string(), Cell::Number(cd));
    if let Some(csb) = fit.chi2_ms_sb {
        r_sc.insert("chi2sb_ms".to_string(), Cell::Number(csb));
        let rmsea_sb = if df_ms > 0.0 && n > g {
            (((csb - df_ms) / (df_ms * (n - g))).max(0.0)).sqrt()
        } else {
            0.0
        };
        r_sc.insert("rmsea_sb".to_string(), Cell::Number(rmsea_sb));
    }
    if let Some(psb) = fit.p_ms_sb {
        r_sc.insert("psb_ms".to_string(), Cell::Number(psb));
    }
    (r_sc, r_mat)
}

pub fn estat_ggof(
    fit: &SemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let mut rows = Vec::new();
    let mut rnames = Vec::new();
    if !quiet {
        println!();
        println!("Group-level fit statistics");
        println!("-------------------------------------------------");
        println!("Group |   N        SRMR          CD");
        println!("------+------------------------------------------");
    }
    for (gi, gd) in fit.groups.iter().enumerate() {
        let gm = &fit.group_mats[gi];
        let srmr = compute_srmr_group(gd, gm, false);
        let cd = compute_cd(gm, gd, fit.oy_vars.len(), fit.ox_vars.len());
        let p = gd.cov_ml.len();
        let chi2_g = if let (Some((sinv, ld_m)), Some((_, ld_s))) =
            (spd_inv_logdet(&gm.sigma), spd_inv_logdet(&gd.cov_ml))
        {
            let mut tr = 0.0;
            for i in 0..p {
                for j in 0..p {
                    tr += sinv[i][j] * gd.cov_ml[j][i];
                }
            }
            let mut q = 0.0;
            if fit.mean_structure && gd.has_means {
                for i in 0..p {
                    let di = gd.means[i] - gm.mu[i];
                    for j in 0..p {
                        q += di * sinv[i][j] * (gd.means[j] - gm.mu[j]);
                    }
                }
            }
            (gd.w_sum * (ld_m - ld_s + tr - p as f64 + q)).max(0.0)
        } else {
            0.0
        };
        if !quiet {
            println!(
                "{:>5} | {:>4} {:>11.3} {:>11.3}",
                gd.group_id, gd.n_obs, srmr, cd
            );
        }
        rows.push(vec![gd.n_obs as f64, chi2_g, srmr, cd]);
        rnames.push(format!("g{}", gd.group_id));
    }
    r_mat.insert(
        "ggof".to_string(),
        mat2d_to_stata(
            &rows,
            rnames,
            vec!["N", "chi2", "SRMR", "CD"]
                .into_iter()
                .map(|s| s.to_string())
                .collect(),
        ),
    );
    (r_sc, r_mat)
}

pub fn estat_eqgof(
    fit: &SemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let mut r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let n_oy = fit.oy_vars.len();
    let ng = fit.groups.len();
    let mut rows = Vec::new();
    let mut rnames = Vec::new();

    if !quiet {
        println!();
        println!("Equation-level goodness of fit");
        println!("------------------------------------------------------------------------------");
        println!(
            "{:<14} | {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}",
            "depvars", "fitted", "predicted", "residual", "R-squared", "mc", "mc2"
        );
        println!("---------------+--------------------------------------------------------------");
    }
    for gi in 0..ng {
        let gm = &fit.group_mats[gi];
        let gid = fit.groups[gi].group_id;
        if !quiet && ng > 1 {
            println!("Group {gid}:");
        }
        for (i, yname) in fit.oy_vars.iter().enumerate() {
            let fitted = gm.sigma[i][i].max(0.0);
            let resid = gm.psi[i][i].max(0.0);
            let pred = (fitted - resid).max(0.0);
            let r2 = if fitted > 1e-12 {
                (pred / fitted).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mc = r2.sqrt();
            if !quiet {
                println!(
                    "  {:<12} | {:>10.4} {:>10.4} {:>10.4} {:>10.7} {:>10.7} {:>10.7}",
                    yname, fitted, pred, resid, r2, mc, r2
                );
            }
            rows.push(vec![fitted, pred, resid, r2, mc, r2]);
            if ng > 1 {
                rnames.push(format!("{yname}:g{gid}"));
            } else {
                rnames.push(yname.clone());
            }
        }
    }
    let cd = fit.cd;
    if !quiet {
        println!("---------------+--------------------------------------------------------------");
        println!("  {:<12} | {:>43.7}", "Overall", cd);
        println!("------------------------------------------------------------------------------");
    }
    let _ = n_oy;
    r_sc.insert("cd".to_string(), Cell::Number(cd));
    r_mat.insert(
        "eqfit".to_string(),
        mat2d_to_stata(
            &rows,
            rnames,
            vec!["fitted", "predicted", "residual", "R2", "mc", "mc2"]
                .into_iter()
                .map(|s| s.to_string())
                .collect(),
        ),
    );
    (r_sc, r_mat)
}

pub fn estat_eqtest(
    fit: &SemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let mut rows = Vec::new();
    let mut rnames = Vec::new();
    if !quiet {
        println!();
        println!("Wald tests for equations");
        println!("-----------------------------------------");
        println!("{:<14} | {:>10} {:>5} {:>8}", "", "chi2", "df", "p");
        println!("---------------+-------------------------");
    }
    for yname in &fit.endog_vars {
        let cand: Vec<usize> = fit
            .params
            .iter()
            .enumerate()
            .filter(|(i, p)| {
                matches!(p.kind, SemParamKind::MeasurementCoef | SemParamKind::StructuralCoef)
                    && p.lhs_var == *yname
                    && !p.is_fixed
                    && fit.vce_mat[*i][*i] > 0.0
            })
            .map(|(i, _)| i)
            .collect();
        // Select a linearly independent basis of constrained parameters using incremental
        // Gaussian elimination on `fit.t_mat[i]` so `@b` / `ginvariant` equalities stay full-rank.
        let mut idx: Vec<usize> = Vec::new();
        let mut basis: Vec<(usize, Vec<f64>)> = Vec::new();
        for ci in cand {
            if let Some(mut row) = fit.t_mat.get(ci).cloned() {
                for &(pcol, ref brow) in &basis {
                    let f = row[pcol];
                    if f.abs() > 1e-12 {
                        for (c, &bv) in brow.iter().enumerate() {
                            row[c] -= f * bv;
                        }
                    }
                }
                if let Some((pcol, &pval)) = row
                    .iter()
                    .enumerate()
                    .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
                {
                    if pval.abs() > 1e-10 {
                        let inv_p = 1.0 / pval;
                        for v in &mut row {
                            *v *= inv_p;
                        }
                        basis.push((pcol, row));
                        idx.push(ci);
                    }
                }
            } else {
                idx.push(ci);
            }
        }
        let df = idx.len();
        let (chi2, pv) = if df > 0 {
            let b: Vec<f64> = idx.iter().map(|&i| fit.theta[i]).collect();
            let v: Vec<Vec<f64>> = idx
                .iter()
                .map(|&i| idx.iter().map(|&j| fit.vce_mat[i][j]).collect())
                .collect();
            let chi = if let Ok(vinv) = invert_matrix(&v) {
                let mut q = 0.0;
                for a in 0..df {
                    for c in 0..df {
                        q += b[a] * vinv[a][c] * b[c];
                    }
                }
                q.max(0.0)
            } else {
                0.0
            };
            (chi, chi2_sf(chi, df as f64))
        } else {
            (0.0, f64::NAN)
        };
        if !quiet {
            println!("  {:<12} | {:>10.2} {:>5} {:>8.4}", yname, chi2, df, pv);
        }
        rows.push(vec![chi2, df as f64, pv]);
        rnames.push(yname.clone());
    }
    r_mat.insert(
        "eqtest".to_string(),
        mat2d_to_stata(
            &rows,
            rnames,
            vec!["chi2", "df", "p"]
                .into_iter()
                .map(|s| s.to_string())
                .collect(),
        ),
    );
    (r_sc, r_mat)
}

pub fn estat_framework(
    fit: &SemFitResult,
    args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let low = args.to_ascii_lowercase();
    let show_fitted = low.contains("fitted");
    let ng = fit.groups.len();
    let en = fit.endog_vars.clone();
    let ex = fit.exog_vars.clone();
    let ob = fit.obs_vars.clone();

    for gi in 0..ng {
        let gm = &fit.group_mats[gi];
        let sfx = if gi == 0 {
            String::new()
        } else {
            format!("_{}", gi + 1)
        };
        if !en.is_empty() {
            r_mat.insert(format!("Beta{sfx}"), mat2d_to_stata(&gm.beta, en.clone(), en.clone()));
            r_mat.insert(format!("Psi{sfx}"), mat2d_to_stata(&gm.psi, en.clone(), en.clone()));
            r_mat.insert(
                format!("alpha{sfx}"),
                mat2d_to_stata(std::slice::from_ref(&gm.alpha), vec!["y1".to_string()], en.clone()),
            );
        }
        if !en.is_empty() && !ex.is_empty() {
            r_mat.insert(format!("Gamma{sfx}"), mat2d_to_stata(&gm.gamma, en.clone(), ex.clone()));
        }
        if !ex.is_empty() {
            r_mat.insert(format!("Phi{sfx}"), mat2d_to_stata(&gm.phi, ex.clone(), ex.clone()));
            r_mat.insert(
                format!("kappa{sfx}"),
                mat2d_to_stata(std::slice::from_ref(&gm.kappa), vec!["y1".to_string()], ex.clone()),
            );
        }
        if show_fitted || !ob.is_empty() {
            r_mat.insert(format!("Sigma{sfx}"), mat2d_to_stata(&gm.sigma, ob.clone(), ob.clone()));
            r_mat.insert(
                format!("mu{sfx}"),
                mat2d_to_stata(std::slice::from_ref(&gm.mu), vec!["y1".to_string()], ob.clone()),
            );
        }

        if !quiet {
            println!();
            if ng > 1 {
                println!("Group {}:", fit.groups[gi].group_id);
            }
            println!("Endogenous variables on endogenous variables (Beta):");
            print_small_mat(&gm.beta, &en, &en);
            if !ex.is_empty() {
                println!("\nEndogenous variables on exogenous variables (Gamma):");
                print_small_mat(&gm.gamma, &en, &ex);
            }
            println!("\nCovariances of error variables (Psi):");
            print_small_mat(&gm.psi, &en, &en);
            if !ex.is_empty() {
                println!("\nCovariances of exogenous variables (Phi):");
                print_small_mat(&gm.phi, &ex, &ex);
            }
            if show_fitted {
                println!("\nFitted covariances of observed and latent variables (Sigma):");
                print_small_mat(&gm.sigma, &ob, &ob);
            }
        }
    }
    (r_sc, r_mat)
}

fn print_small_mat(m: &[Vec<f64>], rnames: &[String], cnames: &[String]) {
    if m.is_empty() {
        return;
    }
    let hdr: Vec<String> = cnames.iter().map(|c| format!("{:>10}", c)).collect();
    println!("{:<12} {}", "", hdr.join(" "));
    for (i, row) in m.iter().enumerate() {
        let vals: Vec<String> = row.iter().map(|v| format!("{:>10.4}", v)).collect();
        println!("{:<12} {}", rnames.get(i).map(|s| s.as_str()).unwrap_or(""), vals.join(" "));
    }
}

pub fn estat_residuals(
    fit: &SemFitResult,
    args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let low = args.to_ascii_lowercase();
    let want_norm = low.contains("norm");
    let want_std = low.contains("stand");
    let ng = fit.groups.len();
    let m = fit.params.len();
    let n_oy = fit.oy_vars.len();
    let n_ly = fit.ly_vars.len();
    let n_ox = fit.ox_vars.len();
    let n_lx = fit.lx_vars.len();

    for gi in 0..ng {
        let gd = &fit.groups[gi];
        let gm = &fit.group_mats[gi];
        let p = gd.cov_ml.len();
        let n = gd.w_sum;

        // Compute finite-difference Jacobian d Sigma_ij / d theta for standardized residuals
        let mut d_sigma: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; m]; p]; p];
        let mut tp = fit.theta.clone();
        let mut tm = fit.theta.clone();
        for k in 0..m {
            if fit.params[k].group != gi || fit.vce_mat[k][k] <= 0.0 {
                continue;
            }
            let h = 1e-6 * fit.theta[k].abs().max(1.0);
            tp[k] = fit.theta[k] + h;
            tm[k] = fit.theta[k] - h;
            if let (Some(gmp), Some(gmm)) = (
                eval_group_matrices(&fit.params, &tp, gi, n_oy, n_ly, n_ox, n_lx),
                eval_group_matrices(&fit.params, &tm, gi, n_oy, n_ly, n_ox, n_lx),
            ) {
                for i in 0..p {
                    for j in 0..p {
                        d_sigma[i][j][k] = (gmp.sigma[i][j] - gmm.sigma[i][j]) / (2.0 * h);
                    }
                }
            }
            tp[k] = fit.theta[k];
            tm[k] = fit.theta[k];
        }

        let mut res_cov = vec![vec![0.0; p]; p];
        let mut nres_cov = vec![vec![0.0; p]; p];
        let mut sres_cov = vec![vec![f64::NAN; p]; p];
        let mut res_mean = vec![0.0; p];
        for i in 0..p {
            res_mean[i] = gd.means[i] - gm.mu[i];
            for j in 0..p {
                let r = gd.cov_ml[i][j] - gm.sigma[i][j];
                res_cov[i][j] = r;
                let var_sij = (gm.sigma[i][i] * gm.sigma[j][j] + gm.sigma[i][j] * gm.sigma[i][j]) / n.max(1.0);
                nres_cov[i][j] = if var_sij > 1e-18 { r / var_sij.sqrt() } else { 0.0 };
                let dij = &d_sigma[i][j];
                let mut var_sig_ij = 0.0;
                for a in 0..m {
                    if dij[a] == 0.0 {
                        continue;
                    }
                    for b in 0..m {
                        if dij[b] == 0.0 {
                            continue;
                        }
                        var_sig_ij += dij[a] * fit.vce_mat[a][b] * dij[b];
                    }
                }
                let denom = var_sij - var_sig_ij;
                if denom > 1e-14 * var_sij.max(1e-18) {
                    sres_cov[i][j] = r / denom.sqrt();
                } else {
                    sres_cov[i][j] = f64::NAN;
                }
            }
        }

        let sfx = if gi == 0 {
            String::new()
        } else {
            format!("_{}", gi + 1)
        };
        r_mat.insert(
            format!("res_cov{sfx}"),
            mat2d_to_stata(&res_cov, fit.obs_vars.clone(), fit.obs_vars.clone()),
        );
        r_mat.insert(
            format!("res_mean{sfx}"),
            mat2d_to_stata(&[res_mean.clone()], vec!["y1".to_string()], fit.obs_vars.clone()),
        );
        r_mat.insert(
            format!("nres_cov{sfx}"),
            mat2d_to_stata(&nres_cov, fit.obs_vars.clone(), fit.obs_vars.clone()),
        );
        r_mat.insert(
            format!("sres_cov{sfx}"),
            mat2d_to_stata(&sres_cov, fit.obs_vars.clone(), fit.obs_vars.clone()),
        );

        if !quiet {
            println!();
            if ng > 1 {
                println!("Group {}:", gd.group_id);
            }
            if want_std {
                println!("Standardized mean residuals:");
                for i in 0..p {
                    let s = gm.sigma[i][i].max(1e-12).sqrt();
                    println!("{:<12} {:>10.3}", fit.obs_vars[i], res_mean[i] * n.sqrt() / s);
                }
                println!("\nStandardized covariance residuals:");
                print_small_mat(&sres_cov, &fit.obs_vars, &fit.obs_vars);
            } else if want_norm {
                println!("Normalized mean residuals:");
                for i in 0..p {
                    let s = gm.sigma[i][i].max(1e-12).sqrt();
                    println!("{:<12} {:>10.3}", fit.obs_vars[i], res_mean[i] * n.sqrt() / s);
                }
                println!("\nNormalized covariance residuals:");
                print_small_mat(&nres_cov, &fit.obs_vars, &fit.obs_vars);
            } else {
                println!("Covariance residuals (raw):");
                print_small_mat(&res_cov, &fit.obs_vars, &fit.obs_vars);
            }
        }
    }
    (r_sc, r_mat)
}

pub fn estat_stable(
    fit: &SemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let mut r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let ng = fit.groups.len();
    let mut overall_mod = 0.0f64;

    for gi in 0..ng {
        let beta = &fit.group_mats[gi].beta;
        let n = beta.len();
        let (re, im, max_mod) = compute_eigenvalues_mod(beta);
        overall_mod = overall_mod.max(max_mod);
        if !quiet {
            println!();
            if ng > 1 {
                println!("Group {}:", fit.groups[gi].group_id);
            }
            println!("Eigenvalue stability condition");
            println!("-----------------------------------------");
            println!("  Eigenvalue            |   Modulus");
            println!("------------------------+----------------");
            for i in 0..n {
                let m = (re[i] * re[i] + im[i] * im[i]).sqrt();
                if im[i].abs() < 1e-10 {
                    println!("  {:>10.7}            |  {:>10.7}", re[i], m);
                } else {
                    println!("  {:>8.5} {:>+8.5}i   |  {:>10.7}", re[i], im[i], m);
                }
            }
            println!("-----------------------------------------");
            println!("  stability index = {:.7}", max_mod);
            if max_mod < 1.0 {
                println!("  All the eigenvalues lie inside the unit circle.");
                println!("  SEM satisfies stability condition.");
            } else {
                println!("  At least one eigenvalue lies outside the unit circle.");
            }
        }
        let sfx = if gi == 0 {
            String::new()
        } else {
            format!("_{}", gi + 1)
        };
        r_mat.insert(
            format!("Re{sfx}"),
            mat2d_to_stata(&[re], vec!["y1".to_string()], (1..=n).map(|i| format!("c{i}")).collect()),
        );
        r_mat.insert(
            format!("Im{sfx}"),
            mat2d_to_stata(&[im], vec!["y1".to_string()], (1..=n).map(|i| format!("c{i}")).collect()),
        );
    }
    r_sc.insert("modulus".to_string(), Cell::Number(overall_mod));
    (r_sc, r_mat)
}

/// Compute eigenvalues of a small real matrix (exact for 1x1 and 2x2, QR iteration for n >= 3).
fn compute_eigenvalues_mod(a: &[Vec<f64>]) -> (Vec<f64>, Vec<f64>, f64) {
    let n = a.len();
    if n == 0 {
        return (Vec::new(), Vec::new(), 0.0);
    }
    if n == 1 {
        let r = a[0][0];
        return (vec![r], vec![0.0], r.abs());
    }
    if n == 2 {
        let tr = a[0][0] + a[1][1];
        let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
        let disc = tr * tr - 4.0 * det;
        if disc >= 0.0 {
            let sd = disc.sqrt();
            let l1 = 0.5 * (tr + sd);
            let l2 = 0.5 * (tr - sd);
            let mx = l1.abs().max(l2.abs());
            return (vec![l1, l2], vec![0.0, 0.0], mx);
        } else {
            let re = 0.5 * tr;
            let im = 0.5 * (-disc).sqrt();
            let mx = (re * re + im * im).sqrt();
            return (vec![re, re], vec![im, -im], mx);
        }
    }
    // Simple QR iteration for general n
    let mut h = a.to_vec();
    for _ in 0..100 {
        // Gram-Schmidt QR
        let mut q = vec![vec![0.0; n]; n];
        let mut r = vec![vec![0.0; n]; n];
        for j in 0..n {
            let mut v: Vec<f64> = (0..n).map(|i| h[i][j]).collect();
            for k in 0..j {
                let dot: f64 = (0..n).map(|i| q[i][k] * v[i]).sum();
                r[k][j] = dot;
                for i in 0..n {
                    v[i] -= dot * q[i][k];
                }
            }
            let nrm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            r[j][j] = nrm;
            if nrm > 1e-14 {
                for i in 0..n {
                    q[i][j] = v[i] / nrm;
                }
            }
        }
        h = mat_mul(&r, &q);
    }
    let mut re = Vec::with_capacity(n);
    let mut im = Vec::with_capacity(n);
    let mut mx = 0.0f64;
    let mut i = 0;
    while i < n {
        if i + 1 < n && h[i + 1][i].abs() > 1e-7 {
            let tr = h[i][i] + h[i + 1][i + 1];
            let det = h[i][i] * h[i + 1][i + 1] - h[i][i + 1] * h[i + 1][i];
            let disc = tr * tr - 4.0 * det;
            if disc < 0.0 {
                let rr = 0.5 * tr;
                let ii = 0.5 * (-disc).sqrt();
                let m = (rr * rr + ii * ii).sqrt();
                re.push(rr);
                im.push(ii);
                re.push(rr);
                im.push(-ii);
                mx = mx.max(m);
            } else {
                let sd = disc.sqrt();
                let l1 = 0.5 * (tr + sd);
                let l2 = 0.5 * (tr - sd);
                re.push(l1);
                im.push(0.0);
                re.push(l2);
                im.push(0.0);
                mx = mx.max(l1.abs()).max(l2.abs());
            }
            i += 2;
        } else {
            let v = h[i][i];
            re.push(v);
            im.push(0.0);
            mx = mx.max(v.abs());
            i += 1;
        }
    }
    (re, im, mx)
}

/// Compute Direct, Indirect, and Total effects for group `gi` (in flattened order).
fn compute_teffects_vecs(
    params: &[SemParamMeta],
    theta: &[f64],
    gi: usize,
    n_oy: usize,
    n_ly: usize,
    n_ox: usize,
    n_lx: usize,
    standardized: bool,
) -> Option<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<(String, String)>)> {
    let ne = n_oy + n_ly;
    let nx = n_ox + n_lx;
    let gm = eval_group_matrices(params, theta, gi, n_oy, n_ly, n_ox, n_lx)?;
    let mut i_minus_b = vec![vec![0.0; ne]; ne];
    for i in 0..ne {
        for j in 0..ne {
            i_minus_b[i][j] = if i == j { 1.0 } else { 0.0 } - gm.beta[i][j];
        }
    }
    let h = invert_matrix(&i_minus_b).ok()?;
    let total_ee: Vec<Vec<f64>> = (0..ne)
        .map(|i| (0..ne).map(|j| h[i][j] - if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    let total_ex = mat_mul(&h, &gm.gamma);

    // Implied SDs for standardization if requested
    let (sd_e, sd_x) = if standardized {
        let gp = mat_mul(&gm.gamma, &gm.phi);
        let mut mid = mat_mul(&gp, &mat_t(&gm.gamma));
        for i in 0..ne {
            for j in 0..ne {
                mid[i][j] += gm.psi[i][j];
            }
        }
        let cov_ee = mat_mul(&mat_mul(&h, &mid), &mat_t(&h));
        let se: Vec<f64> = (0..ne).map(|i| cov_ee[i][i].max(1e-12).sqrt()).collect();
        let sx: Vec<f64> = (0..nx).map(|i| gm.phi[i][i].max(1e-12).sqrt()).collect();
        (se, sx)
    } else {
        (vec![1.0; ne], vec![1.0; nx])
    };

    let mut direct = Vec::new();
    let mut indirect = Vec::new();
    let mut total = Vec::new();
    let mut pairs = Vec::new();

    for i in 0..ne {
        for j in 0..ne {
            if i == j && gm.beta[i][j].abs() < 1e-12 && total_ee[i][j].abs() < 1e-12 {
                continue;
            }
            let d = gm.beta[i][j];
            let t = total_ee[i][j];
            if d.abs() > 1e-12 || t.abs() > 1e-12 {
                let sc = if standardized { sd_e[j] / sd_e[i] } else { 1.0 };
                direct.push(d * sc);
                total.push(t * sc);
                indirect.push((t - d) * sc);
                pairs.push((format!("e{i}"), format!("e{j}")));
            }
        }
        for j in 0..nx {
            let d = gm.gamma[i][j];
            let t = total_ex[i][j];
            if d.abs() > 1e-12 || t.abs() > 1e-12 {
                let sc = if standardized { sd_x[j] / sd_e[i] } else { 1.0 };
                direct.push(d * sc);
                total.push(t * sc);
                indirect.push((t - d) * sc);
                pairs.push((format!("e{i}"), format!("x{j}")));
            }
        }
    }
    Some((direct, indirect, total, pairs))
}

pub fn estat_teffects(
    fit: &SemFitResult,
    args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let low = args.to_ascii_lowercase();
    let standardized = low.contains("stand");
    let compact = low.contains("comp");
    let nodirect = low.contains("nodir");
    let noindirect = low.contains("noind");
    let nototal = low.contains("notot");
    let n_oy = fit.oy_vars.len();
    let n_ly = fit.ly_vars.len();
    let n_ox = fit.ox_vars.len();
    let n_lx = fit.lx_vars.len();
    let ng = fit.groups.len();
    let m = fit.params.len();

    let resolve_name = |tag: &str| -> String {
        if let Some(rest) = tag.strip_prefix('e') {
            let idx: usize = rest.parse().unwrap_or(0);
            fit.endog_vars.get(idx).cloned().unwrap_or_else(|| tag.to_string())
        } else if let Some(rest) = tag.strip_prefix('x') {
            let idx: usize = rest.parse().unwrap_or(0);
            fit.exog_vars.get(idx).cloned().unwrap_or_else(|| tag.to_string())
        } else {
            tag.to_string()
        }
    };

    for gi in 0..ng {
        let Some((d0, ind0, t0, raw_pairs)) =
            compute_teffects_vecs(&fit.params, &fit.theta, gi, n_oy, n_ly, n_ox, n_lx, standardized)
        else {
            continue;
        };
        let k = d0.len();

        // Delta method Jacobians for direct, indirect, total
        let mut jd = vec![vec![0.0; m]; k];
        let mut ji = vec![vec![0.0; m]; k];
        let mut jt = vec![vec![0.0; m]; k];
        let mut tp = fit.theta.clone();
        let mut tm = fit.theta.clone();
        for c in 0..m {
            if fit.vce_mat[c][c] <= 0.0 {
                continue;
            }
            let h = 1e-6 * fit.theta[c].abs().max(1.0);
            tp[c] = fit.theta[c] + h;
            tm[c] = fit.theta[c] - h;
            if let (Some((dp, ip, tpv, _)), Some((dm, im, tmv, _))) = (
                compute_teffects_vecs(&fit.params, &tp, gi, n_oy, n_ly, n_ox, n_lx, standardized),
                compute_teffects_vecs(&fit.params, &tm, gi, n_oy, n_ly, n_ox, n_lx, standardized),
            ) {
                for r in 0..k.min(dp.len()).min(dm.len()) {
                    jd[r][c] = (dp[r] - dm[r]) / (2.0 * h);
                    ji[r][c] = (ip[r] - im[r]) / (2.0 * h);
                    jt[r][c] = (tpv[r] - tmv[r]) / (2.0 * h);
                }
            }
            tp[c] = fit.theta[c];
            tm[c] = fit.theta[c];
        }
        let vd = mat_mul(&mat_mul(&jd, &fit.vce_mat), &mat_t(&jd));
        let vi = mat_mul(&mat_mul(&ji, &fit.vce_mat), &mat_t(&ji));
        let vt = mat_mul(&mat_mul(&jt, &fit.vce_mat), &mat_t(&jt));

        let cnames: Vec<String> = raw_pairs
            .iter()
            .map(|(l, r)| format!("{}:{}", resolve_name(l), resolve_name(r)))
            .collect();

        if !quiet {
            if ng > 1 {
                println!("\nGroup {}:", fit.groups[gi].group_id);
            }
            let zcrit = normal_inv_cdf(0.5 + fit.spec.level / 200.0);
            let sections: [(&str, bool, &Vec<f64>, &Vec<Vec<f64>>); 3] = [
                ("Direct effects", !nodirect, &d0, &vd),
                ("Indirect effects", !noindirect, &ind0, &vi),
                ("Total effects", !nototal, &t0, &vt),
            ];
            for (title, show, vals, vmat) in sections {
                if !show {
                    continue;
                }
                println!();
                if standardized {
                    println!("{title} (standardized)");
                } else {
                    println!("{title}");
                }
                println!("------------------------------------------------------------------------------");
                if compact {
                    println!("{:<16} | {:>11} {:>10}", "", "Coefficient", "std. err.");
                    println!("-----------------+-------------------------");
                } else {
                    println!("{:<16} | {:>11} {:>10} {:>7} {:>6} {:>11} {:>11}", "", "Coefficient", "std. err.", "z", "P>|z|", "[95% conf.", "interval]");
                    println!("-----------------+------------------------------------------------------------");
                }
                let mut cur_eq = String::new();
                for r in 0..k {
                    let lhs = resolve_name(&raw_pairs[r].0);
                    let rhs = resolve_name(&raw_pairs[r].1);
                    if lhs != cur_eq {
                        cur_eq = lhs.clone();
                        println!("  {:<14} |", cur_eq);
                    }
                    let b = vals[r];
                    let se = vmat[r][r].max(0.0).sqrt();
                    if se > 1e-12 {
                        if compact {
                            println!("{:>16} | {:>11.7} {:>10.7}", rhs, b, se);
                        } else {
                            let z = b / se;
                            let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                            println!("{:>16} | {:>11.7} {:>10.7} {:>7.2} {:>6.3} {:>11.7} {:>11.7}", rhs, b, se, z, pv, b - zcrit * se, b + zcrit * se);
                        }
                    } else {
                        println!("{:>16} | {:>11.7} {:>10}", rhs, b, "(no path)");
                    }
                }
                println!("------------------------------------------------------------------------------");
            }
        }

        let sfx = if gi == 0 {
            String::new()
        } else {
            format!("_{}", gi + 1)
        };
        if !nodirect {
            r_mat.insert(format!("direct{sfx}"), mat2d_to_stata(&[d0], vec!["y1".to_string()], cnames.clone()));
            r_mat.insert(format!("V_direct{sfx}"), mat2d_to_stata(&vd, cnames.clone(), cnames.clone()));
        }
        if !noindirect {
            r_mat.insert(format!("indirect{sfx}"), mat2d_to_stata(&[ind0], vec!["y1".to_string()], cnames.clone()));
            r_mat.insert(format!("V_indirect{sfx}"), mat2d_to_stata(&vi, cnames.clone(), cnames.clone()));
        }
        if !nototal {
            r_mat.insert(format!("total{sfx}"), mat2d_to_stata(&[t0], vec!["y1".to_string()], cnames.clone()));
            r_mat.insert(format!("V_total{sfx}"), mat2d_to_stata(&vt, cnames.clone(), cnames));
        }
    }
    (r_sc, r_mat)
}

pub fn estat_mindices(
    fit: &SemFitResult,
    args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let mut min_chi2 = 3.8414588;
    let low = args.to_ascii_lowercase();
    if let Some(pos) = low.find("minchi2(") {
        if let Some(end) = low[pos..].find(')') {
            if let Ok(v) = low[pos + 8..pos + end].trim().parse::<f64>() {
                min_chi2 = v;
            }
        }
    }

    let ng = fit.groups.len();
    let m = fit.params.len();
    let n_free = fit.free_theta.len();
    let n_oy = fit.oy_vars.len();
    let n_ly = fit.ly_vars.len();
    let n_ox = fit.ox_vars.len();
    let n_lx = fit.lx_vars.len();
    let mut entries: Vec<(String, String, f64, f64, f64, f64)> = Vec::new();

    for gi in 0..ng {
        let gd = &fit.groups[gi];
        let gm0 = &fit.group_mats[gi];
        let p = gd.cov_ml.len();
        let Some((sinv0, _)) = spd_inv_logdet(&gm0.sigma) else {
            continue;
        };
        let n_g = gd.w_sum;
        let grp_pfx = if ng > 1 {
            format!("g{}:", gd.group_id)
        } else {
            String::new()
        };

        // Precompute S - Sigma and Sigma^{-1} (S - Sigma) Sigma^{-1}
        let mut diff_s = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                diff_s[i][j] = gd.cov_ml[i][j] - gm0.sigma[i][j];
            }
        }
        let g_mat = mat_mul(&mat_mul(&sinv0, &diff_s), &sinv0);

        // Build free parameter Jacobian wrt Sigma (in full vec)
        let mut free_sinv_ds = Vec::with_capacity(n_free);
        let mut tp = fit.theta.clone();
        let mut tm = fit.theta.clone();
        for fi in 0..n_free {
            let h = 1e-6;
            for i in 0..m {
                tp[i] = fit.theta[i] + h * fit.t_mat[i][fi];
                tm[i] = fit.theta[i] - h * fit.t_mat[i][fi];
            }
            if let (Some(gmp), Some(gmm)) = (
                eval_group_matrices(&fit.params, &tp, gi, n_oy, n_ly, n_ox, n_lx),
                eval_group_matrices(&fit.params, &tm, gi, n_oy, n_ly, n_ox, n_lx),
            ) {
                let mut ds = vec![vec![0.0; p]; p];
                for i in 0..p {
                    for j in 0..p {
                        ds[i][j] = (gmp.sigma[i][j] - gmm.sigma[i][j]) / (2.0 * h);
                    }
                }
                free_sinv_ds.push(mat_mul(&sinv0, &ds));
            } else {
                free_sinv_ds.push(vec![vec![0.0; p]; p]);
            }
        }
        // Expected info matrix of free params — restrict to covariance-affecting params
        let cov_active: Vec<usize> = (0..n_free)
            .filter(|&a| {
                let mut tr = 0.0;
                for i in 0..p {
                    for j in 0..p {
                        tr += free_sinv_ds[a][i][j] * free_sinv_ds[a][j][i];
                    }
                }
                tr > 1e-14
            })
            .collect();
        let na = cov_active.len();
        let mut i_aa = vec![vec![0.0; na]; na];
        for (ra, &a) in cov_active.iter().enumerate() {
            for (rb, &b) in cov_active.iter().enumerate().skip(ra) {
                let mut tr = 0.0;
                for i in 0..p {
                    for j in 0..p {
                        tr += free_sinv_ds[a][i][j] * free_sinv_ds[b][j][i];
                    }
                }
                let val = 0.5 * n_g * tr;
                i_aa[ra][rb] = val;
                i_aa[rb][ra] = val;
            }
        }
        let i_aa_inv = invert_matrix(&i_aa).unwrap_or_else(|_| {
            let mut h = i_aa.clone();
            for i in 0..na {
                h[i][i] += 1e-8 * h[i][i].abs().max(1.0);
            }
            invert_matrix(&h).unwrap_or_else(|_| vec![vec![0.0; na]; na])
        });

        let compute_mi = |ds: &[Vec<f64>]| -> (f64, f64) {
            let mut score = 0.0;
            for i in 0..p {
                for j in 0..p {
                    score += g_mat[i][j] * ds[j][i];
                }
            }
            score *= 0.5 * n_g;
            let sinv_ds = mat_mul(&sinv0, ds);
            let mut i_jj = 0.0;
            for i in 0..p {
                for j in 0..p {
                    i_jj += sinv_ds[i][j] * sinv_ds[j][i];
                }
            }
            i_jj *= 0.5 * n_g;
            let mut i_ja = vec![0.0; na];
            for (ra, &a) in cov_active.iter().enumerate() {
                let mut tr = 0.0;
                for i in 0..p {
                    for j in 0..p {
                        tr += sinv_ds[i][j] * free_sinv_ds[a][j][i];
                    }
                }
                i_ja[ra] = 0.5 * n_g * tr;
            }
            let mut quad = 0.0;
            for ra in 0..na {
                for rb in 0..na {
                    quad += i_ja[ra] * i_aa_inv[ra][rb] * i_ja[rb];
                }
            }
            let denom = i_jj - quad;
            if denom > 1e-10 {
                let mi = (score * score) / denom;
                let epc = score / denom;
                (mi, epc)
            } else {
                (0.0, 0.0)
            }
        };

        // 1. Fixed-to-0 parameters in this group
        for (k, pm) in fit.params.iter().enumerate() {
            if pm.group != gi || !pm.is_fixed || pm.fixed_val.unwrap_or(1.0).abs() > 1e-10 {
                continue;
            }
            let h = 1e-5;
            let mut tp = fit.theta.clone();
            let mut tm = fit.theta.clone();
            tp[k] = h;
            tm[k] = -h;
            if let (Some(gmp), Some(gmm)) = (
                eval_group_matrices(&fit.params, &tp, gi, n_oy, n_ly, n_ox, n_lx),
                eval_group_matrices(&fit.params, &tm, gi, n_oy, n_ly, n_ox, n_lx),
            ) {
                let mut ds = vec![vec![0.0; p]; p];
                for i in 0..p {
                    for j in 0..p {
                        ds[i][j] = (gmp.sigma[i][j] - gmm.sigma[i][j]) / (2.0 * h);
                    }
                }
                let (mi, epc) = compute_mi(&ds);
                if mi >= min_chi2 {
                    let pv = chi2_sf(mi, 1.0);
                    let std_epc = if matches!(pm.kind, SemParamKind::ExogCov) {
                        let s1 = gm0.phi[pm.row_idx][pm.row_idx].max(1e-12).sqrt();
                        let s2 = gm0.phi[pm.col_idx][pm.col_idx].max(1e-12).sqrt();
                        epc / (s1 * s2)
                    } else {
                        epc
                    };
                    let (sec, lbl) = if matches!(pm.kind, SemParamKind::ExogCov | SemParamKind::MeasErrCov | SemParamKind::StructErrCov) {
                        (String::new(), format!("{grp_pfx}cov({},{})", pm.lhs_var, pm.rhs_var))
                    } else {
                        (format!("{grp_pfx}{}", pm.lhs_var), pm.rhs_var.clone())
                    };
                    entries.push((sec, lbl, mi, pv, epc, std_epc));
                }
            }
        }

        // 2. Omitted cross-loadings (oy <- lx)
        for (yi, yname) in fit.oy_vars.iter().enumerate() {
            for (xi, xname) in fit.lx_vars.iter().enumerate() {
                let already = fit.params.iter().any(|pm| {
                    pm.group == gi && matches!(pm.kind, SemParamKind::MeasurementCoef) && pm.lhs_var == *yname && pm.rhs_var == *xname
                });
                if already {
                    continue;
                }
                let mut tmp_p = fit.params.clone();
                tmp_p.push(SemParamMeta {
                    name: format!("{yname}:{xname}"),
                    eq: yname.clone(),
                    col: xname.clone(),
                    kind: SemParamKind::MeasurementCoef,
                    group: gi,
                    row_idx: yi,
                    col_idx: n_oy + n_ly + n_ox + xi,
                    is_fixed: false,
                    fixed_val: None,
                    cns_label: None,
                    lhs_var: yname.clone(),
                    rhs_var: xname.clone(),
                });
                let mut tp = fit.theta.clone();
                let mut tm = fit.theta.clone();
                tp.push(1e-5);
                tm.push(-1e-5);
                if let (Some(gmp), Some(gmm)) = (
                    eval_group_matrices(&tmp_p, &tp, gi, n_oy, n_ly, n_ox, n_lx),
                    eval_group_matrices(&tmp_p, &tm, gi, n_oy, n_ly, n_ox, n_lx),
                ) {
                    let mut ds = vec![vec![0.0; p]; p];
                    for i in 0..p {
                        for j in 0..p {
                            ds[i][j] = (gmp.sigma[i][j] - gmm.sigma[i][j]) / 2e-5;
                        }
                    }
                    let (mi, epc) = compute_mi(&ds);
                    if mi >= min_chi2 {
                        let sd_y = gm0.sigma[yi][yi].max(1e-12).sqrt();
                        let sd_x = gm0.phi[n_ox + xi][n_ox + xi].max(1e-12).sqrt();
                        let std_epc = epc * sd_x / sd_y;
                        entries.push((format!("{grp_pfx}{yname}"), xname.clone(), mi, chi2_sf(mi, 1.0), epc, std_epc));
                    }
                }
            }
        }

        // 3. Omitted observed error covariances cov(e.y1, e.y2)
        for i in 0..n_oy {
            for j in (i + 1)..n_oy {
                let y1 = &fit.oy_vars[i];
                let y2 = &fit.oy_vars[j];
                let already = fit.params.iter().any(|pm| {
                    pm.group == gi && matches!(pm.kind, SemParamKind::MeasErrCov) && ((pm.row_idx == i && pm.col_idx == j) || (pm.row_idx == j && pm.col_idx == i))
                });
                if already {
                    continue;
                }
                let mut ds = vec![vec![0.0; p]; p];
                ds[i][j] = 1.0;
                ds[j][i] = 1.0;
                let (mi, epc) = compute_mi(&ds);
                if mi >= min_chi2 {
                    let s1 = gm0.psi[i][i].max(1e-12).sqrt();
                    let s2 = gm0.psi[j][j].max(1e-12).sqrt();
                    let std_epc = epc / (s1 * s2);
                    entries.push((String::new(), format!("{grp_pfx}cov(e.{y1},e.{y2})"), mi, chi2_sf(mi, 1.0), epc, std_epc));
                }
            }
        }
    }

    if !quiet {
        println!();
        println!("Modification indices");
        println!("------------------------------------------------------------------------------");
        println!("{:<18} | {:>10} {:>4} {:>7} {:>12} {:>12}", "", "MI", "df", "P>MI", "EPC", "Standard EPC");
        println!("-------------------+----------------------------------------------------------");
        let mut last_eq = String::new();
        for (sec, lbl, mi, pv, epc, sepc) in &entries {
            if !sec.is_empty() && *sec != last_eq {
                last_eq = sec.clone();
                println!("  {:<16} |", sec);
            }
            let indent = if sec.is_empty() {
                format!("{:<18}", lbl)
            } else {
                format!("{:>18}", lbl)
            };
            println!("{indent} | {:>10.3} {:>4} {:>7.2} {:>12.7} {:>12.7}", mi, 1, pv, epc, sepc);
        }
        println!("------------------------------------------------------------------------------");
    }

    let rows: Vec<Vec<f64>> = entries.iter().map(|e| vec![e.2, 1.0, e.3, e.4, e.5]).collect();
    let rnames: Vec<String> = entries
        .iter()
        .map(|e| if e.0.is_empty() { e.1.clone() } else { format!("{}:{}", e.0, e.1) })
        .collect();
    r_mat.insert(
        "mindices".to_string(),
        mat2d_to_stata(
            &rows,
            rnames,
            vec!["MI", "df", "P>MI", "EPC", "Standard_EPC"]
                .into_iter()
                .map(|s| s.to_string())
                .collect(),
        ),
    );
    (r_sc, r_mat)
}

pub fn predict_sem(
    fit: &SemFitResult,
    ds: &Dataset,
    newvars: &[String],
    mode: &str,
    targets: &[String],
    storage_type: VariableType,
    pred_mask: &[bool],
) -> Result<Dataset, String> {
    let mut out = ds.clone();
    let n_rows = out.rows.len();
    let obs_cols: Vec<usize> = fit
        .obs_vars
        .iter()
        .map(|v| out.column_index(v))
        .collect::<Result<Vec<_>, _>>()?;
    let ox_cols: Vec<usize> = fit
        .ox_vars
        .iter()
        .map(|v| out.column_index(v))
        .collect::<Result<Vec<_>, _>>()?;
    let g_col = if fit.groups.len() > 1 {
        if let Some(ref gv) = fit.spec.group_var {
            Some(out.column_index(gv)?)
        } else {
            None
        }
    } else {
        None
    };

    let n_oy = fit.oy_vars.len();
    let n_ly = fit.ly_vars.len();
    let n_ox = fit.ox_vars.len();
    let n_lx = fit.lx_vars.len();
    let ne = n_oy + n_ly;
    let nx = n_ox + n_lx;
    let p_obs = fit.obs_vars.len();
    let n_lat = n_ly + n_lx;

    let mut lat_names = fit.ly_vars.clone();
    lat_names.extend(fit.lx_vars.iter().cloned());

    // Precompute per-group prediction helpers
    struct GroupPredCtx<'a> {
        gm: &'a crate::sem::SemGroupMatrices,
        mu_l: Vec<f64>,
        lat_weights: Option<Vec<Vec<f64>>>,
        s_xx_inv: Option<Vec<Vec<f64>>>,
    }
    let mut g_ctxs = Vec::with_capacity(fit.group_mats.len());
    for gm in &fit.group_mats {
        let (sinv_obs, _) = spd_inv_logdet(&gm.sigma)
            .ok_or_else(|| rc_err(459, "implied covariance matrix not positive definite"))?;
        let mut i_minus_b = vec![vec![0.0; ne]; ne];
        for i in 0..ne {
            for j in 0..ne {
                i_minus_b[i][j] = if i == j { 1.0 } else { 0.0 } - gm.beta[i][j];
            }
        }
        let h = if ne > 0 {
            invert_matrix(&i_minus_b).map_err(|_| rc_err(459, "singular I-B matrix"))?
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
        let sigma_yx = mat_mul(&h, &gp);
        let mut rhs_mu = gm.alpha.clone();
        for i in 0..ne {
            for j in 0..nx {
                rhs_mu[i] += gm.gamma[i][j] * gm.kappa[j];
            }
        }
        let mut mu_y = vec![0.0; ne];
        for i in 0..ne {
            for j in 0..ne {
                mu_y[i] += h[i][j] * rhs_mu[j];
            }
        }
        let mut mu_l = vec![0.0; n_lat];
        let lat_weights = if n_lat > 0 {
            let mut sig_lo = vec![vec![0.0; p_obs]; n_lat];
            for li in 0..n_ly {
                mu_l[li] = mu_y[n_oy + li];
                for j in 0..n_oy {
                    sig_lo[li][j] = sigma_yy[n_oy + li][j];
                }
                for j in 0..n_ox {
                    sig_lo[li][n_oy + j] = sigma_yx[n_oy + li][j];
                }
            }
            for li in 0..n_lx {
                let r = n_ly + li;
                mu_l[r] = gm.kappa[n_ox + li];
                for j in 0..n_oy {
                    sig_lo[r][j] = sigma_yx[j][n_ox + li];
                }
                for j in 0..n_ox {
                    sig_lo[r][n_oy + j] = gm.phi[n_ox + li][j];
                }
            }
            Some(mat_mul(&sig_lo, &sinv_obs))
        } else {
            None
        };
        let s_xx_inv = if n_ox > 0 {
            let mut s_xx = vec![vec![0.0; n_ox]; n_ox];
            for i in 0..n_ox {
                for j in 0..n_ox {
                    s_xx[i][j] = gm.sigma[n_oy + i][n_oy + j];
                }
            }
            spd_inv_logdet(&s_xx).map(|x| x.0)
        } else {
            None
        };
        g_ctxs.push(GroupPredCtx {
            gm,
            mu_l,
            lat_weights,
            s_xx_inv,
        });
    }

    let row_group_idx = |ri: usize| -> Option<usize> {
        if let Some(gc) = g_col {
            match ds.rows[ri][gc] {
                Cell::Number(v) if v.is_finite() => {
                    let gid = v.round() as i64;
                    fit.groups.iter().position(|g| g.group_id == gid)
                }
                _ => None,
            }
        } else {
            Some(0)
        }
    };

    if mode == "latent" {
        let target_idxs: Vec<usize> = if targets.is_empty() {
            (0..n_lat).collect()
        } else {
            let mut v = Vec::with_capacity(targets.len());
            for t in targets {
                let idx = lat_names
                    .iter()
                    .position(|nm| nm == t)
                    .ok_or_else(|| rc_err(111, format!("latent variable {t} not found in model")))?;
                v.push(idx);
            }
            v
        };
        for (k, nv) in newvars.iter().enumerate() {
            let Some(&ti) = target_idxs.get(k) else { break };
            out.variables.push(VariableMeta {
                name: nv.clone(),
                storage_type,
                format: default_format(storage_type).to_string(),
                label: format!("Factor score for {}", lat_names[ti]),
                value_label: String::new(),
            });
            for ri in 0..n_rows {
                if !pred_mask.get(ri).copied().unwrap_or(true) {
                    out.rows[ri].push(Cell::Missing);
                    continue;
                }
                let Some(gi) = row_group_idx(ri) else {
                    out.rows[ri].push(Cell::Missing);
                    continue;
                };
                let ctx = &g_ctxs[gi];
                let Some(ref lw) = ctx.lat_weights else {
                    out.rows[ri].push(Cell::Missing);
                    continue;
                };
                let mut z = Vec::with_capacity(p_obs);
                let mut all_ok = true;
                for &oc in &obs_cols {
                    match out.rows[ri][oc] {
                        Cell::Number(v) if v.is_finite() => z.push(v),
                        _ => {
                            all_ok = false;
                            break;
                        }
                    }
                }
                let cell = if all_ok {
                    let mut val = ctx.mu_l[ti];
                    for j in 0..p_obs {
                        val += lw[ti][j] * (z[j] - ctx.gm.mu[j]);
                    }
                    Cell::Number(val)
                } else {
                    Cell::Missing
                };
                out.rows[ri].push(cell);
            }
        }
    } else {
        let target_idxs: Vec<usize> = if targets.is_empty() {
            (0..n_oy).collect()
        } else {
            let mut v = Vec::with_capacity(targets.len());
            for t in targets {
                let idx = fit
                    .oy_vars
                    .iter()
                    .position(|nm| nm == t)
                    .ok_or_else(|| rc_err(111, format!("endogenous variable {t} not found in model")))?;
                v.push(idx);
            }
            v
        };
        for (k, nv) in newvars.iter().enumerate() {
            let Some(&ti) = target_idxs.get(k) else { break };
            out.variables.push(VariableMeta {
                name: nv.clone(),
                storage_type,
                format: default_format(storage_type).to_string(),
                label: format!("Linear prediction of {}", fit.oy_vars[ti]),
                value_label: String::new(),
            });
            for ri in 0..n_rows {
                if !pred_mask.get(ri).copied().unwrap_or(true) {
                    out.rows[ri].push(Cell::Missing);
                    continue;
                }
                let Some(gi) = row_group_idx(ri) else {
                    out.rows[ri].push(Cell::Missing);
                    continue;
                };
                let ctx = &g_ctxs[gi];
                let gm = ctx.gm;
                let mut val = gm.mu[ti];
                let mut ok = true;
                if let Some(ref lw) = ctx.lat_weights {
                    let mut z = Vec::with_capacity(p_obs);
                    for &oc in &obs_cols {
                        match out.rows[ri][oc] {
                            Cell::Number(v) if v.is_finite() => z.push(v),
                            _ => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if ok {
                        let mut f_hat = vec![0.0; n_lat];
                        for li in 0..n_lat {
                            for j in 0..p_obs {
                                f_hat[li] += lw[li][j] * (z[j] - gm.mu[j]);
                            }
                        }
                        for li in 0..n_ly {
                            val += gm.beta[ti][n_oy + li] * f_hat[li];
                        }
                        for li in 0..n_lx {
                            val += gm.gamma[ti][n_ox + li] * f_hat[n_ly + li];
                        }
                        for j in 0..n_ox {
                            val += gm.gamma[ti][j] * (z[n_oy + j] - gm.mu[n_oy + j]);
                        }
                    }
                } else if let Some(ref sxxi) = ctx.s_xx_inv {
                    let mut dx = vec![0.0; n_ox];
                    for j in 0..n_ox {
                        match out.rows[ri][ox_cols[j]] {
                            Cell::Number(v) if v.is_finite() => dx[j] = v - gm.mu[n_oy + j],
                            _ => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if ok {
                        for j in 0..n_ox {
                            let mut s = 0.0;
                            for c in 0..n_ox {
                                s += gm.sigma[ti][n_oy + c] * sxxi[c][j];
                            }
                            val += s * dx[j];
                        }
                    }
                }
                out.rows[ri].push(if ok { Cell::Number(val) } else { Cell::Missing });
            }
        }
    }
    Ok(out)
}

/// Full-parameter ML gradient g = d ll / d theta at optimum.
fn compute_full_ml_gradient(fit: &SemFitResult) -> Vec<f64> {
    let m = fit.params.len();
    let mut grad = vec![0.0; m];
    let n_oy = fit.oy_vars.len();
    let n_ly = fit.ly_vars.len();
    let n_ox = fit.ox_vars.len();
    let n_lx = fit.lx_vars.len();
    for (g, gd) in fit.groups.iter().enumerate() {
        let Some(gm0) = eval_group_matrices(&fit.params, &fit.theta, g, n_oy, n_ly, n_ox, n_lx) else {
            continue;
        };
        let Some((sinv0, _)) = spd_inv_logdet(&gm0.sigma) else {
            continue;
        };
        let p = gm0.sigma.len();
        let mut diff_s = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                diff_s[i][j] = gd.cov_ml[i][j] - gm0.sigma[i][j];
            }
        }
        let g_mat = mat_mul(&mat_mul(&sinv0, &diff_s), &sinv0);
        let mut tp = fit.theta.clone();
        let mut tm = fit.theta.clone();
        for k in 0..m {
            if fit.params[k].group != g {
                continue;
            }
            let h = 1e-6 * fit.theta[k].abs().max(1.0);
            tp[k] = fit.theta[k] + h;
            tm[k] = fit.theta[k] - h;
            if let (Some(gmp), Some(gmm)) = (
                eval_group_matrices(&fit.params, &tp, g, n_oy, n_ly, n_ox, n_lx),
                eval_group_matrices(&fit.params, &tm, g, n_oy, n_ly, n_ox, n_lx),
            ) {
                let mut tr = 0.0;
                for i in 0..p {
                    for j in 0..p {
                        tr += g_mat[i][j] * ((gmp.sigma[j][i] - gmm.sigma[j][i]) / (2.0 * h));
                    }
                }
                let mut mu_g = 0.0;
                if fit.mean_structure && gd.has_means {
                    for i in 0..p {
                        let di = gd.means[i] - gm0.mu[i];
                        for j in 0..p {
                            mu_g += di * sinv0[i][j] * ((gmp.mu[j] - gmm.mu[j]) / (2.0 * h));
                        }
                    }
                }
                grad[k] += gd.w_sum * (0.5 * tr + mu_g);
            }
            tp[k] = fit.theta[k];
            tm[k] = fit.theta[k];
        }
    }
    grad
}

/// Real Lagrange multiplier score tests for active linear constraints in `fit.cns_mat`.
/// Solve the bordered KKT system for constrained LM score tests without inverting
/// a possibly singular unconstrained information matrix (e.g. multi-group CFA
/// where group g >= 2 latent means are identified only by intercept invariance):
///   [ I_active  R' ] [ d_theta ] = [ g ]
///   [ R         0  ] [ lambda  ]   [ 0 ]
/// Returns `(M^{-1}, lambda)` where `M^{-1} = -(K^{-1})_{22}` is exact `Var(lambda)`.
fn solve_kkt_score_tests(
    fit: &SemFitResult,
    grad: &[f64],
    cns_rows: &[Vec<f64>],
) -> Option<(Vec<Vec<f64>>, Vec<f64>)> {
    let m = fit.params.len();
    let active: Vec<usize> = (0..m).filter(|&i| !fit.params[i].is_fixed).collect();
    let na = active.len();
    let q = cns_rows.len();
    if na == 0 || q == 0 {
        return None;
    }
    let dim = na + q;
    let mut kmat = vec![vec![0.0; dim]; dim];
    for a in 0..na {
        for b in 0..na {
            kmat[a][b] = fit.eim_full[active[a]][active[b]];
        }
    }
    for (r, crow) in cns_rows.iter().enumerate() {
        for (a, &ai) in active.iter().enumerate() {
            let v = crow[ai];
            kmat[a][na + r] = v;
            kmat[na + r][a] = v;
        }
    }
    let k_inv = invert_matrix(&kmat).unwrap_or_else(|_| {
        let mut kd = kmat.clone();
        for a in 0..na {
            kd[a][a] += 1e-10 * kd[a][a].abs().max(1.0);
        }
        invert_matrix(&kd).unwrap_or_else(|_| vec![vec![0.0; dim]; dim])
    });
    let mut m_inv = vec![vec![0.0; q]; q];
    for r1 in 0..q {
        for r2 in 0..q {
            m_inv[r1][r2] = -k_inv[na + r1][na + r2];
        }
    }
    let lambda: Vec<f64> = (0..q)
        .map(|r| (0..na).map(|a| k_inv[na + r][a] * grad[active[a]]).sum())
        .collect();
    Some((m_inv, lambda))
}

pub fn estat_scoretests(
    fit: &SemFitResult,
    args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let mut r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let mut min_chi2 = 3.8414588;
    let low = args.to_ascii_lowercase();
    for key in ["minchi2(", "min("] {
        if let Some(pos) = low.find(key) {
            if let Some(end) = low[pos..].find(')') {
                if let Ok(v) = low[pos + key.len()..pos + end].trim().parse::<f64>() {
                    min_chi2 = v;
                }
            }
        }
    }

    let m = fit.params.len();

    // Full-parameter gradient g = d ll / d theta at optimum
    let grad = compute_full_ml_gradient(fit);

    // Collect all non-trivial equality constraint rows R (q x m) and compute
    // 1-df conditional LM score tests via the bordered KKT system:
    //   M^{-1} = -(K^{-1})_{22},  lambda = (K^{-1})_{21} g,  chi2_k = lambda_k^2 / (M^{-1})_{kk}.
    let active_rows: Vec<(usize, Vec<usize>, &Vec<f64>)> = fit
        .cns_mat
        .iter()
        .filter_map(|row| {
            if row.len() != m + 1 {
                return None;
            }
            let nz: Vec<usize> = (0..m).filter(|&j| row[j].abs() > 1e-10).collect();
            if nz.len() >= 2 {
                Some((0, nz, row))
            } else {
                None
            }
        })
        .enumerate()
        .map(|(idx, (_, nz, row))| (idx + 1, nz, row))
        .collect();

    let mut results: Vec<(usize, String, f64, f64)> = Vec::new();
    if !active_rows.is_empty() {
        let cns_rows: Vec<Vec<f64>> = active_rows.iter().map(|(_, _, row)| row[..m].to_vec()).collect();
        if let Some((m_inv, lambda)) = solve_kkt_score_tests(fit, &grad, &cns_rows) {
            for (a, (c_num, nz, _row)) in active_rows.iter().enumerate() {
                let chi2 = if m_inv[a][a] > 1e-14 {
                    (lambda[a] * lambda[a] / m_inv[a][a]).max(0.0)
                } else {
                    0.0
                };
                let pv = chi2_sf(chi2, 1.0);
                let desc = format!(
                    "[{}]{} = [{}]{}",
                    fit.params[nz[0]].eq,
                    fit.params[nz[0]].col,
                    fit.params[nz[1]].eq,
                    fit.params[nz[1]].col
                );
                if chi2 >= min_chi2 {
                    results.push((*c_num, desc, chi2, pv));
                }
            }
        }
    }

    if !quiet {
        println!();
        println!("Score tests for linear constraints");
        if results.is_empty() {
            println!("  (no score tests to report)");
        } else {
            println!("----------------------------------------------------------");
            println!("{:<6} | {:>10} {:>4} {:>8}", "", "chi2", "df", "p > chi2");
            println!("-------+--------------------------------------------------");
            for (cn, _desc, chi2, pv) in &results {
                println!(" ({:>2})  | {:>10.3} {:>4} {:>8.2}", cn, chi2, 1, pv);
            }
            println!("----------------------------------------------------------");
        }
    }

    let rows: Vec<Vec<f64>> = results.iter().map(|x| vec![x.2, 1.0, x.3]).collect();
    let rnames: Vec<String> = results.iter().map(|x| format!("c{}", x.0)).collect();
    r_mat.insert(
        "scoretests".to_string(),
        mat2d_to_stata(
            &rows,
            rnames,
            vec!["chi2", "df", "p"].into_iter().map(|s| s.to_string()).collect(),
        ),
    );
    r_sc.insert("chi2".to_string(), Cell::Number(results.iter().map(|x| x.2).sum()));
    (r_sc, r_mat)
}

/// Real cross-group Wald & score tests for parameter invariance (`estat ginvariant`).
pub fn estat_ginvariant(
    fit: &SemFitResult,
    _args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let ng = fit.groups.len();
    if ng < 2 {
        return (r_sc, r_mat);
    }

    // Group parameters by (kind_label, lhs_var, rhs_var) across groups
    let mut order: Vec<(String, String, String, Vec<usize>)> = Vec::new();
    let mut idx_map: HashMap<(String, String, String), usize> = HashMap::new();
    for (k, pm) in fit.params.iter().enumerate() {
        let key = (format!("{:?}", pm.kind), pm.lhs_var.clone(), pm.rhs_var.clone());
        if let Some(&pos) = idx_map.get(&key) {
            order[pos].3.push(k);
        } else {
            idx_map.insert(key.clone(), order.len());
            order.push((key.0, key.1, key.2, vec![k]));
        }
    }

    let mut wald_rows = Vec::new();
    let mut wald_names = Vec::new();
    let mut score_rows = Vec::new();
    let mut score_names = Vec::new();

    if !quiet {
        println!();
        println!("Tests for group invariance of parameters");
        println!("--------------------------------------------------------------------");
        println!("{:<22} | {:>10} {:>4} {:>8}  {:>10} {:>4} {:>8}", "", "chi2", "df", "p>chi2", "chi2", "df", "p>chi2");
        println!("-----------------------+--------------------------------------------");
    }

    let m = fit.params.len();
    let grad = compute_full_ml_gradient(fit);

    // Collect all constrained equality rows for simultaneous conditional LM score tests
    let mut r_all: Vec<(usize, usize)> = Vec::new(); // (row_idx_b, row_idx_a) for theta[b] - theta[a] = 0
    let mut param_cns_range: HashMap<usize, (usize, usize)> = HashMap::new();
    for (oi, (_kind_s, _lhs, _rhs, idxs)) in order.iter().enumerate() {
        if idxs.len() < 2 || idxs.iter().all(|&i| fit.params[i].is_fixed) {
            continue;
        }
        let k0 = idxs[0];
        let pm0 = &fit.params[k0];
        let constrained_eq = idxs.iter().skip(1).all(|&k| {
            pm0.cns_label.is_some() && fit.params[k].cns_label == pm0.cns_label
        });
        if constrained_eq {
            let start = r_all.len();
            for &ki in idxs.iter().skip(1) {
                r_all.push((ki, k0));
            }
            param_cns_range.insert(oi, (start, r_all.len()));
        }
    }
    let (m_inv_opt, lambda_all) = if !r_all.is_empty() {
        let cns_rows: Vec<Vec<f64>> = r_all
            .iter()
            .map(|&(ib, ia)| {
                let mut rv = vec![0.0; m];
                rv[ib] = 1.0;
                rv[ia] = -1.0;
                rv
            })
            .collect();
        match solve_kkt_score_tests(fit, &grad, &cns_rows) {
            Some((m_inv, lam)) => (Some(m_inv), lam),
            None => (None, Vec::new()),
        }
    } else {
        (None, Vec::new())
    };

    for (oi, (_kind_s, lhs, rhs, idxs)) in order.iter().enumerate() {
        if idxs.len() < 2 {
            continue;
        }
        let all_fixed = idxs.iter().all(|&i| fit.params[i].is_fixed);
        if all_fixed {
            continue;
        }
        let k0 = idxs[0];
        let pm0 = &fit.params[k0];
        let constrained_eq = idxs.iter().skip(1).all(|&k| {
            pm0.cns_label.is_some() && fit.params[k].cns_label == pm0.cns_label
        });
        let label = match pm0.kind {
            SemParamKind::ExogMean => format!("mean({lhs})"),
            SemParamKind::MeasErrVar | SemParamKind::StructErrVar | SemParamKind::ExogVar => {
                format!("var({lhs})")
            }
            SemParamKind::MeasErrCov | SemParamKind::StructErrCov | SemParamKind::ExogCov => {
                format!("cov({lhs},{rhs})")
            }
            _ => format!("{lhs}:{rhs}"),
        };

        if !constrained_eq {
            // Wald test: R b = 0 where R compares group g >= 2 to group 1
            let df = idxs.len() - 1;
            let mut diff = vec![0.0; df];
            let mut vd = vec![vec![0.0; df]; df];
            for r in 0..df {
                diff[r] = fit.theta[idxs[r + 1]] - fit.theta[k0];
            }
            for a in 0..df {
                for b in 0..df {
                    let ia = idxs[a + 1];
                    let ib = idxs[b + 1];
                    vd[a][b] = fit.vce_mat[ia][ib] - fit.vce_mat[ia][k0] - fit.vce_mat[k0][ib]
                        + fit.vce_mat[k0][k0];
                }
            }
            let chi2 = if let Ok(vdi) = invert_matrix(&vd) {
                let mut q = 0.0;
                for a in 0..df {
                    for b in 0..df {
                        q += diff[a] * vdi[a][b] * diff[b];
                    }
                }
                q.max(0.0)
            } else {
                0.0
            };
            let pv = chi2_sf(chi2, df as f64);
            if !quiet && chi2 > 1e-10 {
                println!("{:<22} | {:>10.3} {:>4} {:>8.4}", label, chi2, df, pv);
            }
            wald_rows.push(vec![chi2, df as f64, pv]);
            wald_names.push(label);
        } else {
            let df = idxs.len() - 1;
            let chi2 = if let (Some(ref m_inv), Some(&(s0, s1))) =
                (&m_inv_opt, param_cns_range.get(&oi))
            {
                let sub_n = s1 - s0;
                let mut sub = vec![vec![0.0; sub_n]; sub_n];
                for a in 0..sub_n {
                    for b in 0..sub_n {
                        sub[a][b] = m_inv[s0 + a][s0 + b];
                    }
                }
                if let Ok(sub_inv) = invert_matrix(&sub) {
                    let mut q = 0.0;
                    for a in 0..sub_n {
                        for b in 0..sub_n {
                            q += lambda_all[s0 + a] * sub_inv[a][b] * lambda_all[s0 + b];
                        }
                    }
                    q.max(0.0)
                } else {
                    0.0
                }
            } else {
                0.0
            };
            let pv = chi2_sf(chi2, df as f64);
            if !quiet {
                println!(
                    "{:<22} | {:>10} {:>4} {:>8}  {:>10.3} {:>4} {:>8.4}",
                    label, "", "", "", chi2, df, pv
                );
            }
            score_rows.push(vec![chi2, df as f64, pv]);
            score_names.push(label);
        }
    }

    r_mat.insert(
        "wald_pclass".to_string(),
        mat2d_to_stata(
            &wald_rows,
            wald_names,
            vec!["chi2", "df", "p"].into_iter().map(|s| s.to_string()).collect(),
        ),
    );
    r_mat.insert(
        "score_pclass".to_string(),
        mat2d_to_stata(
            &score_rows,
            score_names,
            vec!["chi2", "df", "p"].into_iter().map(|s| s.to_string()).collect(),
        ),
    );
    (r_sc, r_mat)
}
