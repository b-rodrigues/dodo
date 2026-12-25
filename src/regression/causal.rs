use super::*;


#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsMethod {
    Ra,
    Ipw,
    Aipw,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsStat {
    Ate,
    Atet,
    Pomeans,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsOutcomeModel {
    Linear,
    Logit,
    Probit,
    Poisson,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TeffectsTreatModel {
    Logit,
    Probit,
}

#[allow(dead_code)]
pub struct TeffectsResult {
    pub method: TeffectsMethod,
    pub stat: TeffectsStat,
    pub depvar: String,
    pub tvar: String,
    pub n_obs: usize,
    pub coef_names: Vec<String>,
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
}

pub(super) fn fit_glm_subset(
    x: &[Vec<f64>],
    y: &[f64],
    subset: &[usize],
    model: TeffectsOutcomeModel,
) -> Result<Vec<f64>, String> {
    let p = x[0].len();
    let n_sub = subset.len();
    if n_sub <= p {
        return Err("insufficient observations in treatment group".to_string());
    }
    if model == TeffectsOutcomeModel::Linear {
        let xs: Vec<Vec<f64>> = subset.iter().map(|&i| x[i].clone()).collect();
        let ys: Vec<f64> = subset.iter().map(|&i| y[i]).collect();
        let (b, _, _) = solve_ols_qr(xs, ys);
        return Ok(b);
    }
    let mut beta = vec![0.0; p];
    let ybar: f64 = subset.iter().map(|&i| y[i]).sum::<f64>() / (n_sub as f64);
    beta[p - 1] = match model {
        TeffectsOutcomeModel::Logit => {
            let c = ybar.clamp(1e-6, 1.0 - 1e-6);
            (c / (1.0 - c)).ln()
        }
        TeffectsOutcomeModel::Probit => 0.0,
        TeffectsOutcomeModel::Poisson => ybar.max(1e-6).ln(),
        TeffectsOutcomeModel::Linear => 0.0,
    };
    let eval_ll = |b: &[f64]| -> f64 {
        let mut ll = 0.0;
        for &i in subset {
            let eta: f64 = (0..p).map(|j| x[i][j] * b[j]).sum();
            let yi = y[i];
            match model {
                TeffectsOutcomeModel::Logit => {
                    let pr = (1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp())).clamp(1e-15, 1.0 - 1e-15);
                    ll += yi * pr.ln() + (1.0 - yi) * (1.0 - pr).ln();
                }
                TeffectsOutcomeModel::Probit => {
                    let pr = normal_cdf(eta.clamp(-8.0, 8.0)).clamp(1e-15, 1.0 - 1e-15);
                    ll += yi * pr.ln() + (1.0 - yi) * (1.0 - pr).ln();
                }
                TeffectsOutcomeModel::Poisson => {
                    let ec = eta.clamp(-30.0, 30.0);
                    ll += yi * ec - ec.exp();
                }
                TeffectsOutcomeModel::Linear => {}
            }
        }
        ll
    };
    let mut cur_ll = eval_ll(&beta);
    for _ in 0..50 {
        let mut grad = vec![0.0; p];
        let mut hess = vec![vec![0.0; p]; p];
        for &i in subset {
            let eta: f64 = (0..p).map(|j| x[i][j] * beta[j]).sum();
            let yi = y[i];
            let (u, hw) = match model {
                TeffectsOutcomeModel::Logit => {
                    let pr = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
                    (yi - pr, (pr * (1.0 - pr)).max(1e-12))
                }
                TeffectsOutcomeModel::Probit => {
                    let ec = eta.clamp(-8.0, 8.0);
                    let pr = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
                    let phi = normal_pdf(ec);
                    if yi > 0.5 {
                        let r = phi / pr;
                        (r, (r * (ec + r)).max(1e-12))
                    } else {
                        let r = phi / (1.0 - pr);
                        (-r, (r * (-ec + r)).max(1e-12))
                    }
                }
                TeffectsOutcomeModel::Poisson => {
                    let mu = eta.clamp(-30.0, 30.0).exp();
                    (yi - mu, mu.max(1e-12))
                }
                TeffectsOutcomeModel::Linear => (0.0, 1.0),
            };
            for a in 0..p {
                grad[a] += u * x[i][a];
                let hxa = hw * x[i][a];
                for b in 0..p {
                    hess[a][b] += hxa * x[i][b];
                }
            }
        }
        let Ok(step) = solve_linear_system(&hess, &grad) else {
            break;
        };
        let max_step = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..20 {
            let cand: Vec<f64> = (0..p).map(|j| beta[j] + alpha * step[j]).collect();
            let cand_ll = eval_ll(&cand);
            if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-10 {
                beta = cand;
                cur_ll = cand_ll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || max_step * alpha < 1e-11 {
            break;
        }
    }
    Ok(beta)
}

pub(super) fn eval_om_mean_and_score(y: f64, eta: f64, model: TeffectsOutcomeModel) -> (f64, f64) {
    match model {
        TeffectsOutcomeModel::Linear => (eta, y - eta),
        TeffectsOutcomeModel::Logit => {
            let pr = 1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp());
            (pr, y - pr)
        }
        TeffectsOutcomeModel::Probit => {
            let ec = eta.clamp(-8.0, 8.0);
            let pr = normal_cdf(ec).clamp(1e-15, 1.0 - 1e-15);
            let phi = normal_pdf(ec);
            let sc = if y > 0.5 { phi / pr } else { -phi / (1.0 - pr) };
            (pr, sc)
        }
        TeffectsOutcomeModel::Poisson => {
            let mu = eta.clamp(-30.0, 30.0).exp();
            (mu, y - mu)
        }
    }
}

pub(super) fn eval_tm_prob_and_score(t: f64, eta: f64, model: TeffectsTreatModel) -> (f64, f64) {
    match model {
        TeffectsTreatModel::Logit => {
            let pr = (1.0 / (1.0 + (-eta.clamp(-35.0, 35.0)).exp())).clamp(1e-12, 1.0 - 1e-12);
            (pr, t - pr)
        }
        TeffectsTreatModel::Probit => {
            let ec = eta.clamp(-8.0, 8.0);
            let pr = normal_cdf(ec).clamp(1e-12, 1.0 - 1e-12);
            let phi = normal_pdf(ec);
            let sc = if t > 0.5 { phi / pr } else { -phi / (1.0 - pr) };
            (pr, sc)
        }
    }
}

/// Stacked estimating-equation (GMM / M-estimation) sandwich variance:
///   V = (1/N) * G^{-1} * S * (G^{-1})^T
/// where S = (1/N) sum s_i s_i^T and G = d/dtheta^T [(1/N) sum s_i(theta)].
pub(super) fn m_estimation_vcov<F>(theta: &[f64], n: usize, eval_moments: F) -> Result<Vec<Vec<f64>>, String>
where
    F: Fn(&[f64]) -> Vec<Vec<f64>>,
{
    let m = theta.len();
    let s_mat = eval_moments(theta);
    let nf = n as f64;
    let mut s_cov = vec![vec![0.0; m]; m];
    for row in &s_mat {
        for a in 0..m {
            let ra = row[a];
            for b in 0..m {
                s_cov[a][b] += ra * row[b];
            }
        }
    }
    for row in &mut s_cov {
        for v in row {
            *v /= nf;
        }
    }

    // Central finite-difference Jacobian G of mean moment vector
    let mut g_mat = vec![vec![0.0; m]; m];
    for col in 0..m {
        let h = 1e-6 * theta[col].abs().max(1.0);
        let mut tp = theta.to_vec();
        let mut tm = theta.to_vec();
        tp[col] += h;
        tm[col] -= h;
        let sp = eval_moments(&tp);
        let sm = eval_moments(&tm);
        for row in 0..m {
            let mut sum_diff = 0.0;
            for i in 0..n {
                sum_diff += sp[i][row] - sm[i][row];
            }
            g_mat[row][col] = sum_diff / (2.0 * h * nf);
        }
    }

    let g_inv = invert_matrix(&g_mat)?;
    // V = (1/N) * G^{-1} * S * (G^{-1})^T
    let mut tmp = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let mut s = 0.0;
            for k in 0..m {
                s += g_inv[i][k] * s_cov[k][j];
            }
            tmp[i][j] = s;
        }
    }
    let mut vcov = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let mut s = 0.0;
            for k in 0..m {
                s += tmp[i][k] * g_inv[j][k];
            }
            vcov[i][j] = s / nf;
        }
    }
    Ok(vcov)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_teffects(
    dataset: &Dataset,
    method: TeffectsMethod,
    stat: TeffectsStat,
    ovar: &str,
    om_rhs: &[String],
    omodel: TeffectsOutcomeModel,
    tvar: &str,
    tm_rhs: &[String],
    tmodel: TeffectsTreatModel,
    mask: &[bool],
) -> Result<TeffectsResult, String> {
    let ovar_col = dataset.column_index(ovar)?;
    let ovar_name = dataset.variables[ovar_col].name.clone();
    let tvar_col = dataset.column_index(tvar)?;
    let tvar_name = dataset.variables[tvar_col].name.clone();

    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();
    let (_, om_terms) = if !om_rhs.is_empty() && method != TeffectsMethod::Ipw {
        expand_rhs_design(dataset, om_rhs, &sel_rows)?
    } else {
        (Vec::new(), Vec::new())
    };
    let (_, tm_terms) = if !tm_rhs.is_empty() && method != TeffectsMethod::Ra {
        expand_rhs_design(dataset, tm_rhs, &sel_rows)?
    } else {
        (Vec::new(), Vec::new())
    };
    let px = om_terms.len() + 1;
    let pz = tm_terms.len() + 1;

    let mut y_vec = Vec::new();
    let mut t_vec = Vec::new();
    let mut x_mat = Vec::new();
    let mut z_mat = Vec::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells[ovar_col].as_number() else {
            continue;
        };
        let Some(tv_raw) = cells[tvar_col].as_number() else {
            continue;
        };
        let tv = if tv_raw != 0.0 { 1.0 } else { 0.0 };
        let mut xrow = Vec::with_capacity(px);
        let mut ok = true;
        for term in &om_terms {
            if let Some(v) = term.eval(cells) {
                xrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        xrow.push(1.0);
        let mut zrow = Vec::with_capacity(pz);
        for term in &tm_terms {
            if let Some(v) = term.eval(cells) {
                zrow.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        zrow.push(1.0);
        y_vec.push(yv);
        t_vec.push(tv);
        x_mat.push(xrow);
        z_mat.push(zrow);
    }
    let n = y_vec.len();
    if n < 4 {
        return Err("insufficient observations for teffects".to_string());
    }
    let idx0: Vec<usize> = (0..n).filter(|&i| t_vec[i] < 0.5).collect();
    let idx1: Vec<usize> = (0..n).filter(|&i| t_vec[i] > 0.5).collect();
    let all_idx: Vec<usize> = (0..n).collect();
    if idx0.is_empty() || idx1.is_empty() {
        return Err("treatment variable must have both 0 and 1 observations".to_string());
    }

    let tm_as_om = match tmodel {
        TeffectsTreatModel::Logit => TeffectsOutcomeModel::Logit,
        TeffectsTreatModel::Probit => TeffectsOutcomeModel::Probit,
    };

    let (theta_full, param_indices, coef_names, vcov_full) = match method {
        TeffectsMethod::Ra => {
            let b0 = fit_glm_subset(&x_mat, &y_vec, &idx0, omodel)?;
            let b1 = fit_glm_subset(&x_mat, &y_vec, &idx1, omodel)?;
            let m0: Vec<f64> = (0..n)
                .map(|i| {
                    let eta: f64 = (0..px).map(|j| x_mat[i][j] * b0[j]).sum();
                    eval_om_mean_and_score(y_vec[i], eta, omodel).0
                })
                .collect();
            let m1: Vec<f64> = (0..n)
                .map(|i| {
                    let eta: f64 = (0..px).map(|j| x_mat[i][j] * b1[j]).sum();
                    eval_om_mean_and_score(y_vec[i], eta, omodel).0
                })
                .collect();
            let (est_a, est_b) = match stat {
                TeffectsStat::Ate => {
                    let po0 = m0.iter().sum::<f64>() / (n as f64);
                    let po1 = m1.iter().sum::<f64>() / (n as f64);
                    (po1 - po0, po0)
                }
                TeffectsStat::Atet => {
                    let nt = idx1.len() as f64;
                    let po0 = idx1.iter().map(|&i| m0[i]).sum::<f64>() / nt;
                    let po1 = idx1.iter().map(|&i| m1[i]).sum::<f64>() / nt;
                    (po1 - po0, po0)
                }
                TeffectsStat::Pomeans => {
                    let po0 = m0.iter().sum::<f64>() / (n as f64);
                    let po1 = m1.iter().sum::<f64>() / (n as f64);
                    (po0, po1)
                }
            };
            let mut theta = Vec::with_capacity(2 * px + 2);
            theta.extend_from_slice(&b0);
            theta.extend_from_slice(&b1);
            theta.push(est_a);
            theta.push(est_b);
            let ia = 2 * px;
            let ib = 2 * px + 1;
            let vcov = m_estimation_vcov(&theta, n, |th| {
                let tb0 = &th[0..px];
                let tb1 = &th[px..2 * px];
                let pa = th[ia];
                let pb = th[ib];
                (0..n)
                    .map(|i| {
                        let mut s = vec![0.0; 2 * px + 2];
                        let eta0: f64 = (0..px).map(|j| x_mat[i][j] * tb0[j]).sum();
                        let eta1: f64 = (0..px).map(|j| x_mat[i][j] * tb1[j]).sum();
                        let (mu0, sc0) = eval_om_mean_and_score(y_vec[i], eta0, omodel);
                        let (mu1, sc1) = eval_om_mean_and_score(y_vec[i], eta1, omodel);
                        if t_vec[i] < 0.5 {
                            for j in 0..px {
                                s[j] = sc0 * x_mat[i][j];
                            }
                        } else {
                            for j in 0..px {
                                s[px + j] = sc1 * x_mat[i][j];
                            }
                        }
                        match stat {
                            TeffectsStat::Ate => {
                                s[ia] = (mu1 - mu0) - pa;
                                s[ib] = mu0 - pb;
                            }
                            TeffectsStat::Atet => {
                                s[ia] = t_vec[i] * ((mu1 - mu0) - pa);
                                s[ib] = t_vec[i] * (mu0 - pb);
                            }
                            TeffectsStat::Pomeans => {
                                s[ia] = mu0 - pa;
                                s[ib] = mu1 - pb;
                            }
                        }
                        s
                    })
                    .collect()
            })?;
            let names = match stat {
                TeffectsStat::Ate => vec![
                    format!("ATE:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Atet => vec![
                    format!("ATET:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Pomeans => vec![
                    format!("POmeans:0.{tvar_name}"),
                    format!("POmeans:1.{tvar_name}"),
                ],
            };
            (theta, vec![ia, ib], names, vcov)
        }
        TeffectsMethod::Ipw => {
            let gamma = fit_glm_subset(&z_mat, &t_vec, &all_idx, tm_as_om)?;
            let ps: Vec<f64> = (0..n)
                .map(|i| {
                    let eta: f64 = (0..pz).map(|j| z_mat[i][j] * gamma[j]).sum();
                    eval_tm_prob_and_score(t_vec[i], eta, tmodel).0
                })
                .collect();
            let (est_a, est_b) = match stat {
                TeffectsStat::Ate => {
                    let (mut n0, mut d0, mut n1, mut d1) = (0.0, 0.0, 0.0, 0.0);
                    for i in 0..n {
                        if t_vec[i] < 0.5 {
                            let w = 1.0 / (1.0 - ps[i]);
                            n0 += w * y_vec[i];
                            d0 += w;
                        } else {
                            let w = 1.0 / ps[i];
                            n1 += w * y_vec[i];
                            d1 += w;
                        }
                    }
                    let po0 = n0 / d0;
                    let po1 = n1 / d1;
                    (po1 - po0, po0)
                }
                TeffectsStat::Atet => {
                    let (mut n0, mut d0, mut n1, mut d1) = (0.0, 0.0, 0.0, 0.0);
                    for i in 0..n {
                        if t_vec[i] < 0.5 {
                            let w = ps[i] / (1.0 - ps[i]);
                            n0 += w * y_vec[i];
                            d0 += w;
                        } else {
                            n1 += y_vec[i];
                            d1 += 1.0;
                        }
                    }
                    let po0 = n0 / d0;
                    let po1 = n1 / d1;
                    (po1 - po0, po0)
                }
                TeffectsStat::Pomeans => {
                    let (mut n0, mut d0, mut n1, mut d1) = (0.0, 0.0, 0.0, 0.0);
                    for i in 0..n {
                        if t_vec[i] < 0.5 {
                            let w = 1.0 / (1.0 - ps[i]);
                            n0 += w * y_vec[i];
                            d0 += w;
                        } else {
                            let w = 1.0 / ps[i];
                            n1 += w * y_vec[i];
                            d1 += w;
                        }
                    }
                    (n0 / d0, n1 / d1)
                }
            };
            let mut theta = Vec::with_capacity(pz + 2);
            theta.extend_from_slice(&gamma);
            theta.push(est_a);
            theta.push(est_b);
            let ia = pz;
            let ib = pz + 1;
            let vcov = m_estimation_vcov(&theta, n, |th| {
                let tg = &th[0..pz];
                let pa = th[ia];
                let pb = th[ib];
                (0..n)
                    .map(|i| {
                        let mut s = vec![0.0; pz + 2];
                        let eta: f64 = (0..pz).map(|j| z_mat[i][j] * tg[j]).sum();
                        let (pr, sc) = eval_tm_prob_and_score(t_vec[i], eta, tmodel);
                        for j in 0..pz {
                            s[j] = sc * z_mat[i][j];
                        }
                        match stat {
                            TeffectsStat::Ate => {
                                s[ib] = ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - pb);
                                s[ia] = (t_vec[i] / pr) * (y_vec[i] - (pb + pa));
                            }
                            TeffectsStat::Atet => {
                                s[ib] = ((1.0 - t_vec[i]) * pr / (1.0 - pr)) * (y_vec[i] - pb);
                                s[ia] = t_vec[i] * (y_vec[i] - (pb + pa));
                            }
                            TeffectsStat::Pomeans => {
                                s[ia] = ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - pa);
                                s[ib] = (t_vec[i] / pr) * (y_vec[i] - pb);
                            }
                        }
                        s
                    })
                    .collect()
            })?;
            let names = match stat {
                TeffectsStat::Ate => vec![
                    format!("ATE:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Atet => vec![
                    format!("ATET:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
                TeffectsStat::Pomeans => vec![
                    format!("POmeans:0.{tvar_name}"),
                    format!("POmeans:1.{tvar_name}"),
                ],
            };
            (theta, vec![ia, ib], names, vcov)
        }
        TeffectsMethod::Aipw => {
            let gamma = fit_glm_subset(&z_mat, &t_vec, &all_idx, tm_as_om)?;
            let b0 = fit_glm_subset(&x_mat, &y_vec, &idx0, omodel)?;
            let b1 = fit_glm_subset(&x_mat, &y_vec, &idx1, omodel)?;
            let mut sum0 = 0.0;
            let mut sum1 = 0.0;
            for i in 0..n {
                let etaz: f64 = (0..pz).map(|j| z_mat[i][j] * gamma[j]).sum();
                let pr = eval_tm_prob_and_score(t_vec[i], etaz, tmodel).0;
                let eta0: f64 = (0..px).map(|j| x_mat[i][j] * b0[j]).sum();
                let eta1: f64 = (0..px).map(|j| x_mat[i][j] * b1[j]).sum();
                let m0 = eval_om_mean_and_score(y_vec[i], eta0, omodel).0;
                let m1 = eval_om_mean_and_score(y_vec[i], eta1, omodel).0;
                sum0 += ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - m0) + m0;
                sum1 += (t_vec[i] / pr) * (y_vec[i] - m1) + m1;
            }
            let po0 = sum0 / (n as f64);
            let po1 = sum1 / (n as f64);
            let (est_a, est_b) = match stat {
                TeffectsStat::Pomeans => (po0, po1),
                _ => (po1 - po0, po0),
            };
            let m_tot = pz + 2 * px + 2;
            let mut theta = Vec::with_capacity(m_tot);
            theta.extend_from_slice(&gamma);
            theta.extend_from_slice(&b0);
            theta.extend_from_slice(&b1);
            theta.push(est_a);
            theta.push(est_b);
            let ia = pz + 2 * px;
            let ib = pz + 2 * px + 1;
            let vcov = m_estimation_vcov(&theta, n, |th| {
                let tg = &th[0..pz];
                let tb0 = &th[pz..pz + px];
                let tb1 = &th[pz + px..pz + 2 * px];
                let pa = th[ia];
                let pb = th[ib];
                (0..n)
                    .map(|i| {
                        let mut s = vec![0.0; m_tot];
                        let etaz: f64 = (0..pz).map(|j| z_mat[i][j] * tg[j]).sum();
                        let (pr, scz) = eval_tm_prob_and_score(t_vec[i], etaz, tmodel);
                        for j in 0..pz {
                            s[j] = scz * z_mat[i][j];
                        }
                        let eta0: f64 = (0..px).map(|j| x_mat[i][j] * tb0[j]).sum();
                        let eta1: f64 = (0..px).map(|j| x_mat[i][j] * tb1[j]).sum();
                        let (mu0, sc0) = eval_om_mean_and_score(y_vec[i], eta0, omodel);
                        let (mu1, sc1) = eval_om_mean_and_score(y_vec[i], eta1, omodel);
                        if t_vec[i] < 0.5 {
                            for j in 0..px {
                                s[pz + j] = sc0 * x_mat[i][j];
                            }
                        } else {
                            for j in 0..px {
                                s[pz + px + j] = sc1 * x_mat[i][j];
                            }
                        }
                        let aipw0 = ((1.0 - t_vec[i]) / (1.0 - pr)) * (y_vec[i] - mu0) + mu0;
                        let aipw1 = (t_vec[i] / pr) * (y_vec[i] - mu1) + mu1;
                        match stat {
                            TeffectsStat::Pomeans => {
                                s[ia] = aipw0 - pa;
                                s[ib] = aipw1 - pb;
                            }
                            _ => {
                                s[ia] = (aipw1 - aipw0) - pa;
                                s[ib] = aipw0 - pb;
                            }
                        }
                        s
                    })
                    .collect()
            })?;
            let names = match stat {
                TeffectsStat::Pomeans => vec![
                    format!("POmeans:0.{tvar_name}"),
                    format!("POmeans:1.{tvar_name}"),
                ],
                _ => vec![
                    format!("ATE:r1vs0.{tvar_name}"),
                    format!("POmean:0.{tvar_name}"),
                ],
            };
            (theta, vec![ia, ib], names, vcov)
        }
    };

    let k_out = param_indices.len();
    let coefs: Vec<f64> = param_indices.iter().map(|&idx| theta_full[idx]).collect();
    let mut vcov_sub = vec![vec![0.0; k_out]; k_out];
    for a in 0..k_out {
        for b in 0..k_out {
            vcov_sub[a][b] = vcov_full[param_indices[a]][param_indices[b]];
        }
    }
    let ses = diag_sqrt(&vcov_sub);

    Ok(TeffectsResult {
        method,
        stat,
        depvar: ovar_name,
        tvar: tvar_name,
        n_obs: n,
        coef_names,
        coefs,
        ses,
        vcov: vcov_sub,
    })
}

pub fn fit_didregress(
    dataset: &Dataset,
    ovar: &str,
    covars: &[String],
    tvar: &str,
    group_var: &str,
    time_var: &str,
    mask: &[bool],
) -> Result<(FittedRegression, usize, usize), String> {
    // Two-way FE regression: ovar on tvar + covars + i.time_var, absorbing group_var,
    // clustered at group_var (Stata didregress / xtdidregress default).
    let mut rhs = Vec::with_capacity(covars.len() + 2);
    rhs.push(tvar.to_string());
    rhs.extend_from_slice(covars);
    rhs.push(format!("i.{time_var}"));

    let g_col = dataset.column_index(group_var)?;
    let t_col = dataset.column_index(tvar)?;
    let mut ctrl_groups = std::collections::HashSet::new();
    let mut trt_groups = std::collections::HashSet::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let gkey = cell_key_string(&dataset.rows[r][g_col]);
        if let Some(tv) = dataset.rows[r][t_col].as_number() {
            if tv != 0.0 {
                trt_groups.insert(gkey);
            } else {
                ctrl_groups.insert(gkey);
            }
        }
    }
    for tg in &trt_groups {
        ctrl_groups.remove(tg);
    }

    let fitted = fit_areg_inner(
        dataset,
        ovar,
        &rhs,
        group_var,
        mask,
        VceMode::Cluster(group_var.to_string()),
        false,
        None,
    )?;
    Ok((fitted, ctrl_groups.len(), trt_groups.len()))
}
