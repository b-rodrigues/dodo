use std::collections::{BTreeMap, HashMap};

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{default_format, Cell, Dataset, VariableMeta};
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::regression::{chi2_sf, normal_cdf, normal_inv_cdf};
use crate::sem::gsem_engine::eval_design_term_obs;
use crate::sem::sem_postest::mat2d_to_stata;
use crate::sem::{GsemFamily, GsemFitResult, GsemLink};

fn inv_logit(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

pub fn estat_eform(
    fit: &GsemFitResult,
    args: &str,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let filter_eqs: Vec<String> = args
        .split_whitespace()
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    let zcrit = normal_inv_cdf(0.5 + fit.spec.level / 200.0);

    let mut idxs = Vec::new();
    for (i, pm) in fit.params.iter().enumerate() {
        if pm.is_aux || pm.is_cons {
            continue;
        }
        if !filter_eqs.is_empty() && !filter_eqs.iter().any(|e| e == &pm.eq || e == &pm.target_var) {
            continue;
        }
        idxs.push(i);
    }

    let k = idxs.len();
    let mut flat = vec![f64::NAN; 9 * k];
    let mut cnames = Vec::with_capacity(k);
    let mut ceqs = Vec::with_capacity(k);

    if !quiet {
        println!();
        println!("------------------------------------------------------------------------------");
        println!(
            "{:<18} | {:>11} {:>10} {:>7} {:>6} {:>11} {:>11}",
            "", "exp(b)", "std. err.", "z", "P>|z|", "[95% conf.", "interval]"
        );
        println!("-------------------+----------------------------------------------------------");
    }
    let mut cur_eq = String::new();
    for (c, &i) in idxs.iter().enumerate() {
        let pm = &fit.params[i];
        let b = fit.theta[i];
        let se = fit.vce_mat[i][i].max(0.0).sqrt();
        let eb = b.exp();
        let ese = eb * se;
        let lo = (b - zcrit * se).exp();
        let hi = (b + zcrit * se).exp();
        let z = if se > 0.0 { b / se } else { f64::NAN };
        let pv = if se > 0.0 { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };

        flat[c] = eb;
        flat[k + c] = ese;
        flat[2 * k + c] = z;
        flat[3 * k + c] = pv;
        flat[4 * k + c] = lo;
        flat[5 * k + c] = hi;
        flat[8 * k + c] = 1.0;
        cnames.push(pm.col.clone());
        ceqs.push(pm.eq.clone());

        if !quiet {
            if pm.eq != cur_eq {
                cur_eq = pm.eq.clone();
                println!("{:<18} |", cur_eq);
            }
            println!(
                "{:>18} | {:>11.7} {:>10.7} {:>7.2} {:>6.3} {:>11.7} {:>11.7}",
                pm.col, eb, ese, z, pv, lo, hi
            );
        }
    }
    if !quiet {
        println!("------------------------------------------------------------------------------");
    }
    r_mat.insert(
        "table".to_string(),
        StataMatrix {
            rows: 9,
            cols: k,
            data: flat,
            row_names: vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
                .into_iter()
                .map(|s| s.to_string())
                .collect(),
            row_eqs: vec![String::new(); 9],
            col_names: cnames,
            col_eqs: ceqs,
        },
    );
    (r_sc, r_mat)
}

pub fn estat_sd(
    fit: &GsemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let zcrit = normal_inv_cdf(0.5 + fit.spec.level / 200.0);
    let mut vals = Vec::new();
    let mut ses = Vec::new();
    let mut names = Vec::new();
    if !quiet {
        println!();
        println!("------------------------------------------------------------------------------");
        println!(
            "{:<22} | {:>11} {:>10} {:>11} {:>11}",
            "", "Estimate", "std. err.", "[95% conf.", "interval]"
        );
        println!("-----------------------+------------------------------------------------------");
    }
    for (i, pm) in fit.params.iter().enumerate() {
        if !pm.is_var {
            continue;
        }
        let v = fit.theta[i].max(0.0);
        let sd = v.sqrt();
        let se_v = fit.vce_mat[i][i].max(0.0).sqrt();
        let se_sd = if sd > 1e-12 { 0.5 * se_v / sd } else { 0.0 };
        let label = pm.col.replace("var(", "sd(");
        if !quiet {
            println!(
                "{:<22} | {:>11.7} {:>10.7} {:>11.7} {:>11.7}",
                label,
                sd,
                se_sd,
                (sd - zcrit * se_sd).max(0.0),
                sd + zcrit * se_sd
            );
        }
        vals.push(sd);
        ses.push(se_sd);
        names.push(label);
    }
    for (i, pm) in fit.params.iter().enumerate() {
        if !pm.is_cov {
            continue;
        }
        let Some((raw1, raw2)) = pm.target_var.split_once(',') else {
            continue;
        };
        let b1 = raw1.trim().strip_prefix("e.").unwrap_or(raw1.trim());
        let b2 = raw2.trim().strip_prefix("e.").unwrap_or(raw2.trim());
        let i1 = fit.params.iter().position(|p| {
            p.is_var
                && p.class_idx == pm.class_idx
                && p.group_idx == pm.group_idx
                && p.target_var.strip_prefix("e.").unwrap_or(&p.target_var) == b1
        });
        let i2 = fit.params.iter().position(|p| {
            p.is_var
                && p.class_idx == pm.class_idx
                && p.group_idx == pm.group_idx
                && p.target_var.strip_prefix("e.").unwrap_or(&p.target_var) == b2
        });
        let (Some(i1), Some(i2)) = (i1, i2) else {
            continue;
        };
        let v1 = fit.theta[i1].max(1e-12);
        let v2 = fit.theta[i2].max(1e-12);
        let c = fit.theta[i];
        let s1 = v1.sqrt();
        let s2 = v2.sqrt();
        let corr = (c / (s1 * s2)).clamp(-1.0, 1.0);
        let idx = [i1, i2, i];
        let grad = [-corr / (2.0 * v1), -corr / (2.0 * v2), 1.0 / (s1 * s2)];
        let mut var_corr = 0.0;
        for a in 0..3 {
            for b in 0..3 {
                var_corr += grad[a] * fit.vce_mat[idx[a]][idx[b]] * grad[b];
            }
        }
        let se_corr = var_corr.max(0.0).sqrt();
        let (lo, hi) = if corr.abs() < 0.999999 && se_corr > 0.0 {
            let z0 = corr.atanh();
            let sz = se_corr / (1.0 - corr * corr);
            ((z0 - zcrit * sz).tanh(), (z0 + zcrit * sz).tanh())
        } else {
            (
                (corr - zcrit * se_corr).max(-1.0),
                (corr + zcrit * se_corr).min(1.0),
            )
        };
        let label = pm.col.replace("cov(", "corr(");
        if !quiet {
            println!(
                "{:<22} | {:>11.7} {:>10.7} {:>11.7} {:>11.7}",
                label, corr, se_corr, lo, hi
            );
        }
        vals.push(corr);
        ses.push(se_corr);
        names.push(label);
    }
    let k = vals.len();
    let mut v_mat = vec![vec![0.0; k]; k];
    for i in 0..k {
        v_mat[i][i] = ses[i] * ses[i];
    }
    r_mat.insert(
        "b".to_string(),
        mat2d_to_stata(&vec![vals], vec!["y1".to_string()], names.clone()),
    );
    r_mat.insert("V".to_string(), mat2d_to_stata(&v_mat, names.clone(), names));
    (r_sc, r_mat)
}

pub fn estat_lcprob(
    fit: &GsemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let nc = fit.n_classes;
    let n = fit.n_obs.max(1) as f64;
    let zcrit = normal_inv_cdf(0.5 + fit.spec.level / 200.0);

    if !quiet {
        println!();
        println!("Latent class marginal probabilities                Number of obs = {:>10}", fit.n_obs);
        println!("------------------------------------------------------------------------------");
        println!(
            "{:<18} | {:>11} {:>10} {:>11} {:>11}",
            "", "Margin", "Delta-meth. SE", "[95% conf.", "interval]"
        );
        println!("-------------------+----------------------------------------------------------");
    }
    let mut vals = Vec::with_capacity(nc);
    let mut vmat = vec![vec![0.0; nc]; nc];
    let mut cnames = Vec::with_capacity(nc);
    for c in 0..nc {
        let p = fit.class_probs[c].clamp(1e-12, 1.0 - 1e-12);
        // Delta-method SE from multinomial logit class intercept(s)
        let se = if nc == 2 {
            // In 2-class model, class 2's intercept SE gives both classes' marginal prob SE identically!
            fit.params
                .iter()
                .enumerate()
                .find(|(_, pm)| {
                    pm.class_idx == Some(1)
                        && pm.is_cons
                        && !fit.endog.iter().any(|e| e.var == pm.target_var)
                })
                .map(|(pi, _)| fit.vce_mat[pi][pi].max(0.0).sqrt() * p * (1.0 - p))
                .unwrap_or_else(|| (p * (1.0 - p) / n).sqrt())
        } else {
            fit.params
                .iter()
                .enumerate()
                .find(|(_, pm)| {
                    pm.class_idx == Some(c)
                        && pm.is_cons
                        && !fit.endog.iter().any(|e| e.var == pm.target_var)
                })
                .map(|(pi, _)| fit.vce_mat[pi][pi].max(0.0).sqrt() * p * (1.0 - p))
                .unwrap_or_else(|| (p * (1.0 - p) / n).sqrt())
        };
        let logit_p = (p / (1.0 - p)).ln();
        let se_l = if p * (1.0 - p) > 1e-12 { se / (p * (1.0 - p)) } else { 0.0 };
        let lo = inv_logit(logit_p - zcrit * se_l);
        let hi = inv_logit(logit_p + zcrit * se_l);
        if !quiet {
            println!("{:>18} | {:>11.7} {:>10.7} {:>11.7} {:>11.7}", c + 1, p, se, lo, hi);
        }
        vals.push(p);
        vmat[c][c] = se * se;
        cnames.push(format!("{}.{}", c + 1, fit.lclass_name.as_deref().unwrap_or("C")));
    }
    if !quiet {
        println!("------------------------------------------------------------------------------");
    }
    r_mat.insert("b".to_string(), mat2d_to_stata(&vec![vals], vec!["y1".to_string()], cnames.clone()));
    r_mat.insert("V".to_string(), mat2d_to_stata(&vmat, cnames.clone(), cnames));
    (r_sc, r_mat)
}

pub fn estat_lcmean(
    fit: &GsemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let nc = fit.n_classes;
    let zcrit = normal_inv_cdf(0.5 + fit.spec.level / 200.0);

    let mut vals = Vec::new();
    let mut ses = Vec::new();
    let mut cnames = Vec::new();

    if !quiet {
        println!();
        println!("Latent class marginal means                        Number of obs = {:>10}", fit.n_obs);
        println!("------------------------------------------------------------------------------");
        println!(
            "{:<18} | {:>11} {:>10} {:>11} {:>11}",
            "", "Margin", "Delta-meth. SE", "[95% conf.", "interval]"
        );
        println!("-------------------+----------------------------------------------------------");
    }
    for c in 0..nc {
        if !quiet {
            println!("{:<18} |", c + 1);
        }
        for es in &fit.endog {
            // Compute marginal predicted mean in class c across estimation sample
            let mut sum_m = 0.0;
            let mut cnt = 0.0;
            for i in 0..fit.n_obs {
                let mut eta = 0.0;
                for (pi, pm) in fit.params.iter().enumerate() {
                    if pm.is_aux || pm.target_var != es.var || pm.class_idx != Some(c) {
                        continue;
                    }
                    if pm.is_cons {
                        eta += fit.theta[pi];
                    } else if let Some(t) = es.rhs_terms.iter().find(|t| pm.col.ends_with(&t.label)) {
                        eta += fit.theta[pi] * eval_design_term_obs(t, &fit.var_data, i).unwrap_or(0.0);
                    }
                }
                let mu = match (&es.family, &es.link) {
                    (GsemFamily::Bernoulli, GsemLink::Logit) => inv_logit(eta),
                    (GsemFamily::Bernoulli, GsemLink::Probit) => normal_cdf(eta),
                    (GsemFamily::Poisson | GsemFamily::Nbinomial { .. } | GsemFamily::Gamma, _) => eta.exp(),
                    _ => eta,
                };
                sum_m += mu;
                cnt += 1.0;
            }
            let mean_v = if cnt > 0.0 { sum_m / cnt } else { 0.0 };
            let se_eta = fit
                .params
                .iter()
                .enumerate()
                .find(|(_, pm)| pm.target_var == es.var && pm.class_idx == Some(c) && pm.is_cons)
                .map(|(pi, _)| fit.vce_mat[pi][pi].max(0.0).sqrt())
                .unwrap_or(0.0);
            let se = match (&es.family, &es.link) {
                (GsemFamily::Bernoulli, GsemLink::Logit) => se_eta * mean_v * (1.0 - mean_v),
                (GsemFamily::Poisson | GsemFamily::Nbinomial { .. } | GsemFamily::Gamma, _) => se_eta * mean_v,
                _ => se_eta,
            };
            if !quiet {
                println!(
                    "{:>18} | {:>11.7} {:>10.7} {:>11.7} {:>11.7}",
                    es.var,
                    mean_v,
                    se,
                    mean_v - zcrit * se,
                    mean_v + zcrit * se
                );
            }
            vals.push(mean_v);
            ses.push(se);
            cnames.push(format!("{}:c{}", es.var, c + 1));
        }
    }
    if !quiet {
        println!("------------------------------------------------------------------------------");
    }
    let k = vals.len();
    let mut vmat = vec![vec![0.0; k]; k];
    for i in 0..k {
        vmat[i][i] = ses[i] * ses[i];
    }
    r_mat.insert("b".to_string(), mat2d_to_stata(&vec![vals], vec!["y1".to_string()], cnames.clone()));
    r_mat.insert("V".to_string(), mat2d_to_stata(&vmat, cnames.clone(), cnames));
    (r_sc, r_mat)
}

pub fn estat_lcgof(
    fit: &GsemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let mut r_sc = HashMap::new();
    let r_mat = HashMap::new();
    let mut pat_counts: BTreeMap<Vec<i64>, usize> = BTreeMap::new();
    for i in 0..fit.n_obs {
        let key: Vec<i64> = fit
            .endog
            .iter()
            .map(|e| {
                fit.var_data
                    .get(&e.var)
                    .and_then(|v| v[i])
                    .map(|x| x.round() as i64)
                    .unwrap_or(-999)
            })
            .collect();
        *pat_counts.entry(key).or_default() += 1;
    }
    let n = fit.n_obs as f64;
    let mut g2 = 0.0;
    let mut pearson = 0.0;
    for (pat, &obs_c) in &pat_counts {
        let obs = obs_c as f64;
        // Expected probability under fitted LCA model
        let mut p_pat = 0.0;
        for c in 0..fit.n_classes {
            let mut pc = fit.class_probs[c];
            for (ei, es) in fit.endog.iter().enumerate() {
                let yi = pat[ei];
                if yi == -999 {
                    continue;
                }
                let cons = fit
                    .params
                    .iter()
                    .enumerate()
                    .find(|(_, pm)| pm.target_var == es.var && pm.class_idx == Some(c) && pm.is_cons)
                    .map(|(pi, _)| fit.theta[pi])
                    .unwrap_or(0.0);
                let pr1 = inv_logit(cons);
                pc *= if yi > 0 { pr1 } else { 1.0 - pr1 };
            }
            p_pat += pc;
        }
        let exp_c = (n * p_pat).max(1e-12);
        g2 += 2.0 * obs * (obs / exp_c).ln();
        pearson += (obs - exp_c) * (obs - exp_c) / exp_c;
    }
    let n_cells = (1usize << fit.endog.len().min(20)) as f64;
    let df = (n_cells - 1.0 - fit.free_theta.len() as f64).max(1.0);
    let aic = -2.0 * fit.ll + 2.0 * fit.free_theta.len() as f64;
    let bic = -2.0 * fit.ll + fit.free_theta.len() as f64 * n.ln();
    if !quiet {
        let df_i = df.round() as i64;
        let chi2_lbl = format!("chi2_ms({df_i})");
        println!();
        println!("------------------------------------------------------------------------");
        println!(" Fit statistic          Value   Description");
        println!("------------------------------------------------------------------------");
        println!(" Likelihood ratio");
        println!("         {chi2_lbl:>12}  {g2:>10.3}   model vs. saturated");
        println!("            p > chi2   {:>10.4}", chi2_sf(g2, df));
        println!("------------------------------------------------------------------------");
        println!(" Information criteria");
        println!("                  AIC  {aic:>10.3}   Akaike's information criterion");
        println!("                  BIC  {bic:>10.3}   Bayesian information criterion");
        println!("------------------------------------------------------------------------");
    }
    r_sc.insert("chi2_ms".to_string(), Cell::Number(g2));
    r_sc.insert("df_ms".to_string(), Cell::Number(df));
    r_sc.insert("p_ms".to_string(), Cell::Number(chi2_sf(g2, df)));
    r_sc.insert("chi2_p".to_string(), Cell::Number(pearson));
    r_sc.insert("df_p".to_string(), Cell::Number(df));
    r_sc.insert("p_p".to_string(), Cell::Number(chi2_sf(pearson, df)));
    r_sc.insert("aic".to_string(), Cell::Number(aic));
    r_sc.insert("bic".to_string(), Cell::Number(bic));
    (r_sc, r_mat)
}

pub fn predict_gsem(
    fit: &GsemFitResult,
    ds: &Dataset,
    newvars: &[String],
    mode: &str,
) -> Result<Dataset, String> {
    let mut out = ds.clone();
    let n_rows = out.rows.len();
    // Map sample row index -> local index in fit
    let mut row_to_local: HashMap<usize, usize> = HashMap::new();
    for (loc, &orig) in fit.sample_indices.iter().enumerate() {
        row_to_local.insert(orig, loc);
    }

    match mode {
        "classposteriorpr" | "classpost" => {
            for (c, nv) in newvars.iter().enumerate() {
                if c >= fit.n_classes {
                    break;
                }
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: format!("Posterior probability for class {}", c + 1),
                    value_label: String::new(),
                });
                for ri in 0..n_rows {
                    let cell = row_to_local
                        .get(&ri)
                        .map(|&loc| Cell::Number(fit.class_posteriors[loc][c]))
                        .unwrap_or(Cell::Missing);
                    out.rows[ri].push(cell);
                }
            }
        }
        "classpr" => {
            for (c, nv) in newvars.iter().enumerate() {
                if c >= fit.n_classes {
                    break;
                }
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: format!("Prior probability for class {}", c + 1),
                    value_label: String::new(),
                });
                for ri in 0..n_rows {
                    let cell = row_to_local
                        .get(&ri)
                        .map(|&loc| Cell::Number(fit.class_priors[loc][c]))
                        .unwrap_or(Cell::Missing);
                    out.rows[ri].push(cell);
                }
            }
        }
        "latent" | "ebmeans" | "ebmodes" => {
            let use_mode = mode == "ebmodes";
            let src = if use_mode { &fit.eb_modes } else { &fit.eb_means };
            for (k, nv) in newvars.iter().enumerate() {
                let Some(ls) = fit.latents.get(k) else { break };
                let cluster_var = ls.level_parts.first().cloned();
                let cv_col = cluster_var.as_ref().and_then(|v| out.variable_index(v));
                let scores = src.get(&ls.full_name);
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: format!("EB prediction for {}", ls.full_name),
                    value_label: String::new(),
                });
                for ri in 0..n_rows {
                    let cell = if let Some(&loc) = row_to_local.get(&ri) {
                        let key = if let Some(col) = cv_col {
                            match out.rows[ri][col] {
                                Cell::Number(v) if v.is_finite() => v.round().to_string(),
                                _ => "0".to_string(),
                            }
                        } else {
                            loc.to_string()
                        };
                        scores
                            .and_then(|m| m.get(&key).copied())
                            .map(Cell::Number)
                            .unwrap_or(Cell::Missing)
                    } else {
                        Cell::Missing
                    };
                    out.rows[ri].push(cell);
                }
            }
        }
        _ => {
            // pr / mu / eta
            let want_eta = mode == "eta" || mode == "xb";
            for (k, nv) in newvars.iter().enumerate() {
                let Some(es) = fit.endog.get(k) else { break };
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: format!("Predicted {} for {}", mode, es.var),
                    value_label: String::new(),
                });
                for ri in 0..n_rows {
                    let cell = if let Some(&loc) = row_to_local.get(&ri) {
                        let mut eta = 0.0;
                        for (pi, pm) in fit.params.iter().enumerate() {
                            if pm.is_aux || pm.target_var != es.var || pm.class_idx.unwrap_or(0) != 0 {
                                continue;
                            }
                            if pm.is_cons {
                                eta += fit.theta[pi];
                            } else if let Some(t) = es.rhs_terms.iter().find(|t| pm.col.ends_with(&t.label)) {
                                if !t.is_latent {
                                    eta += fit.theta[pi] * eval_design_term_obs(t, &fit.var_data, loc).unwrap_or(0.0);
                                }
                            }
                        }
                        // Add EB latent mean if present
                        if let Some(ls) = fit.latents.first() {
                            if let Some(map) = fit.eb_means.get(&ls.full_name) {
                                let key = loc.to_string();
                                if let Some(&u) = map.get(&key) {
                                    let load = fit
                                        .params
                                        .iter()
                                        .enumerate()
                                        .find(|(_, pm)| !pm.is_aux && pm.target_var == es.var && es.rhs_terms.iter().any(|t| t.is_latent && pm.col.ends_with(&t.label)))
                                        .map(|(pi, _)| fit.theta[pi])
                                        .unwrap_or(0.0);
                                    eta += load * u;
                                }
                            }
                        }
                        let val = if want_eta {
                            eta
                        } else {
                            match (&es.family, &es.link) {
                                (GsemFamily::Bernoulli, GsemLink::Logit) => inv_logit(eta),
                                (GsemFamily::Bernoulli, GsemLink::Probit) => normal_cdf(eta),
                                (GsemFamily::Poisson | GsemFamily::Nbinomial { .. } | GsemFamily::Gamma, _) => eta.exp(),
                                _ => eta,
                            }
                        };
                        Cell::Number(val)
                    } else {
                        Cell::Missing
                    };
                    out.rows[ri].push(cell);
                }
            }
        }
    }
    Ok(out)
}
