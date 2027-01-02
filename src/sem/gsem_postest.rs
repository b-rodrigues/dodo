use std::collections::{BTreeMap, HashMap};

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
    let (main_part, opts_part) = crate::interpreter::split_comma(args);
    let filter_eqs: Vec<String> = main_part
        .split_whitespace()
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    let mut level = fit.spec.level;
    for opt in crate::interpreter::split_option_tokens(opts_part) {
        if let Some(lv_s) = crate::interpreter::parse_paren_option(&opt, &["level", "l"]) {
            if let Ok(lv) = lv_s.trim().parse::<f64>() {
                if (10.0..100.0).contains(&lv) {
                    level = lv;
                }
            }
        }
    }
    let zcrit = normal_inv_cdf(0.5 + level / 200.0);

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
            "", "exp(b)", "std. err.", "z", "P>|z|", format!("[{level:.0}% conf."), "interval]"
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
        mat2d_to_stata(&[vals], vec!["y1".to_string()], names.clone()),
    );
    r_mat.insert("V".to_string(), mat2d_to_stata(&v_mat, names.clone(), names));
    (r_sc, r_mat)
}

/// Canonical equation name for a `gsem` endogenous equation (`2.insure` for multinomial `out:2`).
pub fn endog_eq_name(es: &crate::sem::GsemEndogSpec) -> String {
    match &es.selector {
        Some(s) if s.starts_with("out:") => format!("{}.{}", &s[4..], es.var),
        _ => es.var.clone(),
    }
}

/// Multinomial outcome level parsed from `es.selector` (`out:<k>`).
pub fn endog_mlogit_level(es: &crate::sem::GsemEndogSpec) -> Option<i64> {
    es.selector
        .as_ref()
        .and_then(|s| s.strip_prefix("out:"))
        .and_then(|s| s.parse::<i64>().ok())
}

/// Check whether non-aux parameter `pm` belongs to endogenous equation `es`
/// (distinguishing sibling multinomial equations by `pm.eq`).
pub fn param_matches_endog(pm: &crate::sem::GsemParamMeta, es: &crate::sem::GsemEndogSpec) -> bool {
    if pm.is_aux || pm.target_var != es.var {
        return false;
    }
    if matches!(es.selector.as_deref(), Some(s) if s.starts_with("out:")) {
        pm.eq == endog_eq_name(es)
    } else {
        true
    }
}

/// Find the RHS design term matching `col` with `#` boundary and longest label.
pub fn match_rhs_term<'a>(
    terms: &'a [crate::sem::GsemRhsDesignTerm],
    col: &str,
    want_latent: bool,
) -> Option<&'a crate::sem::GsemRhsDesignTerm> {
    terms
        .iter()
        .filter(|t| {
            t.is_latent == want_latent
                && (col == t.label || col.ends_with(&format!("#{}", t.label)))
        })
        .max_by_key(|t| t.label.len())
}

fn eval_class_mean_priors(fit: &GsemFitResult, theta: &[f64]) -> Vec<f64> {
    let nc = fit.n_classes;
    let mut mean_p = vec![0.0; nc];
    let mut logits = vec![0.0; nc];
    let mut wsum = 0.0;
    // Pre-resolve class membership parameters for c = 1..nc
    let mut class_cons: Vec<Option<usize>> = vec![None; nc.saturating_sub(1)];
    let mut class_terms: Vec<Vec<(usize, &crate::sem::GsemRhsDesignTerm)>> =
        vec![Vec::new(); nc.saturating_sub(1)];
    for (pi, pm) in fit.params.iter().enumerate() {
        if pm.is_aux || fit.endog.iter().any(|e| e.var == pm.target_var) {
            continue;
        }
        if let Some(ci) = pm.class_idx {
            if ci >= 1 && ci < nc {
                if pm.is_cons {
                    class_cons[ci - 1] = Some(pi);
                } else if let Some(t) = match_rhs_term(&fit.class_rhs, &pm.col, false) {
                    class_terms[ci - 1].push((pi, t));
                }
            }
        }
    }
    for i in 0..fit.n_obs {
        let w = fit.obs_weights.get(i).copied().unwrap_or(1.0);
        logits[0] = 0.0;
        let mut mx = 0.0f64;
        for c in 1..nc {
            let mut l = class_cons[c - 1].map(|pi| theta[pi]).unwrap_or(0.0);
            for &(pi, t) in &class_terms[c - 1] {
                l += theta[pi] * eval_design_term_obs(t, &fit.var_data, i).unwrap_or(0.0);
            }
            logits[c] = l;
            if l > mx {
                mx = l;
            }
        }
        let denom: f64 = logits.iter().map(|&l| (l - mx).exp()).sum();
        for c in 0..nc {
            mean_p[c] += w * (logits[c] - mx).exp() / denom;
        }
        wsum += w;
    }
    if wsum > 0.0 {
        for v in &mut mean_p {
            *v /= wsum;
        }
    }
    mean_p
}

pub fn estat_lcprob(
    fit: &GsemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let nc = fit.n_classes;
    let m = fit.params.len();
    let zcrit = normal_inv_cdf(0.5 + fit.spec.level / 200.0);

    let vals = eval_class_mean_priors(fit, &fit.theta);
    // Full delta-method Jacobian J (nc x m) w.r.t. all class membership parameters
    let mut jac = vec![vec![0.0; m]; nc];
    let mut tp = fit.theta.clone();
    let mut tm = fit.theta.clone();
    for (pi, pm) in fit.params.iter().enumerate() {
        if pm.is_aux || pm.is_fixed || fit.endog.iter().any(|e| e.var == pm.target_var) {
            continue;
        }
        let h = 1e-6 * fit.theta[pi].abs().max(1.0);
        tp[pi] = fit.theta[pi] + h;
        tm[pi] = fit.theta[pi] - h;
        let pp = eval_class_mean_priors(fit, &tp);
        let pm_v = eval_class_mean_priors(fit, &tm);
        for c in 0..nc {
            jac[c][pi] = (pp[c] - pm_v[c]) / (2.0 * h);
        }
        tp[pi] = fit.theta[pi];
        tm[pi] = fit.theta[pi];
    }
    let mut jv = vec![vec![0.0; m]; nc];
    for c in 0..nc {
        for j in 0..m {
            let mut s = 0.0;
            for k in 0..m {
                if jac[c][k] != 0.0 {
                    s += jac[c][k] * fit.vce_mat[k][j];
                }
            }
            jv[c][j] = s;
        }
    }
    let mut vmat = vec![vec![0.0; nc]; nc];
    for a in 0..nc {
        for b in 0..nc {
            let mut s = 0.0;
            for k in 0..m {
                if jac[b][k] != 0.0 {
                    s += jv[a][k] * jac[b][k];
                }
            }
            vmat[a][b] = s;
        }
    }

    if !quiet {
        println!();
        println!(
            "Latent class marginal probabilities                Number of obs = {:>10}",
            fit.effective_n_obs().round() as usize
        );
        println!("------------------------------------------------------------------------------");
        println!(
            "{:<18} | {:>11} {:>10} {:>11} {:>11}",
            "", "Margin", "Delta-meth. SE", "[95% conf.", "interval]"
        );
        println!("-------------------+----------------------------------------------------------");
    }
    let mut cnames = Vec::with_capacity(nc);
    for c in 0..nc {
        let p = vals[c].clamp(1e-12, 1.0 - 1e-12);
        let se = vmat[c][c].max(0.0).sqrt();
        let logit_p = (p / (1.0 - p)).ln();
        let se_l = if p * (1.0 - p) > 1e-12 { se / (p * (1.0 - p)) } else { 0.0 };
        let lo = inv_logit(logit_p - zcrit * se_l);
        let hi = inv_logit(logit_p + zcrit * se_l);
        if !quiet {
            println!("{:>18} | {:>11.7} {:>10.7} {:>11.7} {:>11.7}", c + 1, vals[c], se, lo, hi);
        }
        cnames.push(format!("{}.{}", c + 1, fit.lclass_name.as_deref().unwrap_or("C")));
    }
    if !quiet {
        println!("------------------------------------------------------------------------------");
    }
    r_mat.insert("b".to_string(), mat2d_to_stata(&[vals], vec!["y1".to_string()], cnames.clone()));
    r_mat.insert("V".to_string(), mat2d_to_stata(&vmat, cnames.clone(), cnames));
    (r_sc, r_mat)
}

fn eval_class_endog_mean(
    fit: &GsemFitResult,
    theta: &[f64],
    c: usize,
    es: &crate::sem::GsemEndogSpec,
) -> f64 {
    let mut sum_m = 0.0;
    let mut wsum = 0.0;
    let is_mlogit = matches!(es.family, GsemFamily::Multinomial);
    let sib_mlogit: Vec<(i64, usize)> = if is_mlogit {
        fit.endog
            .iter()
            .enumerate()
            .filter(|(_, e2)| matches!(e2.family, GsemFamily::Multinomial) && e2.var == es.var)
            .map(|(j, e2)| (endog_mlogit_level(e2).unwrap_or(e2.base_outcome + 1), j))
            .collect()
    } else {
        Vec::new()
    };
    fn collect_eq_params<'a>(
        fit: &'a GsemFitResult,
        eq_s: &'a crate::sem::GsemEndogSpec,
        c: usize,
    ) -> Vec<(usize, bool, Option<&'a crate::sem::GsemRhsDesignTerm>)> {
        fit.params
            .iter()
            .enumerate()
            .filter(|(_, pm)| param_matches_endog(pm, eq_s) && pm.class_idx == Some(c))
            .map(|(pi, pm)| {
                if pm.is_cons {
                    (pi, true, None)
                } else {
                    (pi, false, match_rhs_term(&eq_s.rhs_terms, &pm.col, false))
                }
            })
            .collect()
    }
    let eq_params = collect_eq_params(fit, es, c);
    let sib_params: Vec<(i64, usize, Vec<(usize, bool, Option<&crate::sem::GsemRhsDesignTerm>)>)> =
        sib_mlogit
            .iter()
            .map(|&(lv, j)| (lv, j, collect_eq_params(fit, &fit.endog[j], c)))
            .collect();
    let (aux1, cuts) = eval_eq_aux_cuts(fit, theta, es, c, 0);
    let out_lv = if is_mlogit { endog_mlogit_level(es) } else { None };
    for i in 0..fit.n_obs {
        let w = fit.obs_weights.get(i).copied().unwrap_or(1.0);
        let mut eta = eval_eq_offset_exposure(es, &fit.var_data, i);
        for &(pi, is_cons, t_opt) in &eq_params {
            if is_cons {
                eta += theta[pi];
            } else if let Some(t) = t_opt {
                eta += theta[pi] * eval_design_term_obs(t, &fit.var_data, i).unwrap_or(0.0);
            }
        }
        let trials = eval_eq_trials(es, &fit.var_data, i);
        let mlogit_etas = if is_mlogit {
            let mut v = Vec::with_capacity(sib_params.len());
            for (lv, j, sp) in &sib_params {
                let mut e_j = eval_eq_offset_exposure(&fit.endog[*j], &fit.var_data, i);
                for &(pi, is_cons, t_opt) in sp {
                    if is_cons {
                        e_j += theta[pi];
                    } else if let Some(t) = t_opt {
                        e_j += theta[pi] * eval_design_term_obs(t, &fit.var_data, i).unwrap_or(0.0);
                    }
                }
                v.push((*lv, e_j));
            }
            Some(v)
        } else {
            None
        };
        let mu = eval_gsem_pred_value(
            es,
            eta,
            aux1,
            &cuts,
            trials,
            false,
            false,
            out_lv,
            mlogit_etas.as_deref(),
        );
        if mu.is_finite() {
            sum_m += w * mu;
            wsum += w;
        }
    }
    if wsum > 0.0 { sum_m / wsum } else { 0.0 }
}

pub fn estat_lcmean(
    fit: &GsemFitResult,
    quiet: bool,
) -> (HashMap<String, Cell>, HashMap<String, StataMatrix>) {
    let r_sc = HashMap::new();
    let mut r_mat = HashMap::new();
    let nc = fit.n_classes;
    let m = fit.params.len();
    let zcrit = normal_inv_cdf(0.5 + fit.spec.level / 200.0);

    let mut vals = Vec::new();
    let mut cnames = Vec::new();
    let mut meta: Vec<(usize, &crate::sem::GsemEndogSpec)> = Vec::new();
    for c in 0..nc {
        for es in &fit.endog {
            vals.push(eval_class_endog_mean(fit, &fit.theta, c, es));
            cnames.push(format!("{}:c{}", endog_eq_name(es), c + 1));
            meta.push((c, es));
        }
    }
    let k = vals.len();
    // Full delta-method Jacobian J (k x m) -> V = J * VCE * J'
    let mut jac = vec![vec![0.0; m]; k];
    let mut tp = fit.theta.clone();
    let mut tm = fit.theta.clone();
    for (pi, pm) in fit.params.iter().enumerate() {
        if pm.is_fixed {
            continue;
        }
        let h = 1e-6 * fit.theta[pi].abs().max(1.0);
        tp[pi] = fit.theta[pi] + h;
        tm[pi] = fit.theta[pi] - h;
        for (ri, &(c, es)) in meta.iter().enumerate() {
            if pm.target_var != es.var || (pm.class_idx.is_some() && pm.class_idx != Some(c)) {
                continue;
            }
            let vp = eval_class_endog_mean(fit, &tp, c, es);
            let vm = eval_class_endog_mean(fit, &tm, c, es);
            jac[ri][pi] = (vp - vm) / (2.0 * h);
        }
        tp[pi] = fit.theta[pi];
        tm[pi] = fit.theta[pi];
    }
    let mut jv = vec![vec![0.0; m]; k];
    for r in 0..k {
        for j in 0..m {
            let mut s = 0.0;
            for p in 0..m {
                if jac[r][p] != 0.0 {
                    s += jac[r][p] * fit.vce_mat[p][j];
                }
            }
            jv[r][j] = s;
        }
    }
    let mut vmat = vec![vec![0.0; k]; k];
    for a in 0..k {
        for b in 0..k {
            let mut s = 0.0;
            for p in 0..m {
                if jac[b][p] != 0.0 {
                    s += jv[a][p] * jac[b][p];
                }
            }
            vmat[a][b] = s;
        }
    }

    if !quiet {
        println!();
        println!(
            "Latent class marginal means                        Number of obs = {:>10}",
            fit.effective_n_obs().round() as usize
        );
        println!("------------------------------------------------------------------------------");
        println!(
            "{:<18} | {:>11} {:>10} {:>11} {:>11}",
            "", "Margin", "Delta-meth. SE", "[95% conf.", "interval]"
        );
        println!("-------------------+----------------------------------------------------------");
        let mut idx = 0usize;
        for c in 0..nc {
            println!("{:<18} |", c + 1);
            for es in &fit.endog {
                let mean_v = vals[idx];
                let se = vmat[idx][idx].max(0.0).sqrt();
                println!(
                    "{:>18} | {:>11.7} {:>10.7} {:>11.7} {:>11.7}",
                    endog_eq_name(es),
                    mean_v,
                    se,
                    mean_v - zcrit * se,
                    mean_v + zcrit * se
                );
                idx += 1;
            }
        }
        println!("------------------------------------------------------------------------------");
    }
    r_mat.insert("b".to_string(), mat2d_to_stata(&[vals], vec!["y1".to_string()], cnames.clone()));
    r_mat.insert("V".to_string(), mat2d_to_stata(&vmat, cnames.clone(), cnames));
    (r_sc, r_mat)
}

pub fn estat_lcgof(
    fit: &GsemFitResult,
    quiet: bool,
) -> Result<(HashMap<String, Cell>, HashMap<String, StataMatrix>), String> {
    // Reject models with non-discrete outcomes, RHS covariates, or class predictors
    if !fit.class_rhs.is_empty() {
        return Err(crate::errors::rc_err(
            321,
            "estat lcgof not supported for models with latent class predictors",
        ));
    }
    for es in &fit.endog {
        if !matches!(
            es.family,
            GsemFamily::Bernoulli | GsemFamily::Ordinal | GsemFamily::Multinomial
        ) {
            return Err(crate::errors::rc_err(
                321,
                format!("estat lcgof not supported for family {:?}", es.family),
            ));
        }
        if !es.rhs_terms.is_empty() {
            return Err(crate::errors::rc_err(
                321,
                "estat lcgof not supported for models with covariates",
            ));
        }
    }
    // Group sibling multinomial equations into one entry per unique outcome variable.
    let mut unique_outcomes: Vec<(String, GsemFamily, GsemLink, Vec<i64>, i64, Vec<(i64, usize)>)> =
        Vec::new();
    let mut seen_idx: HashMap<String, usize> = HashMap::new();
    for (ei, es) in fit.endog.iter().enumerate() {
        if matches!(es.family, GsemFamily::Multinomial) {
            let lv = endog_mlogit_level(es).unwrap_or(es.base_outcome + 1);
            if let Some(&pos) = seen_idx.get(&es.var) {
                unique_outcomes[pos].5.push((lv, ei));
            } else {
                seen_idx.insert(es.var.clone(), unique_outcomes.len());
                unique_outcomes.push((
                    es.var.clone(),
                    es.family.clone(),
                    es.link.clone(),
                    es.outcome_levels.clone(),
                    es.base_outcome,
                    vec![(lv, ei)],
                ));
            }
        } else {
            seen_idx.insert(es.var.clone(), unique_outcomes.len());
            unique_outcomes.push((
                es.var.clone(),
                es.family.clone(),
                es.link.clone(),
                es.outcome_levels.clone(),
                es.base_outcome,
                vec![(0, ei)],
            ));
        }
    }
    let mut r_sc = HashMap::new();
    let r_mat = HashMap::new();
    let is_fw = fit.is_fweight();
    let mut pat_counts: BTreeMap<Vec<i64>, f64> = BTreeMap::new();
    let mut n_complete = 0.0f64;
    for i in 0..fit.n_obs {
        let w = if is_fw {
            fit.obs_weights.get(i).copied().unwrap_or(1.0)
        } else {
            1.0
        };
        let key: Vec<i64> = unique_outcomes
            .iter()
            .map(|(vname, _, _, _, _, _)| {
                fit.var_data
                    .get(vname)
                    .and_then(|v| v[i])
                    .map(|x| x.round() as i64)
                    .unwrap_or(-999)
            })
            .collect();
        if key.iter().all(|&v| v != -999) {
            n_complete += w;
        }
        *pat_counts.entry(key).or_default() += w;
    }
    let n = fit.effective_n_obs();
    let link_cdf = |link: &GsemLink, x: f64| -> f64 {
        match link {
            GsemLink::Probit => normal_cdf(x),
            GsemLink::Cloglog => 1.0 - (-x.exp()).exp(),
            _ => inv_logit(x),
        }
    };
    let mut g2 = 0.0;
    let mut pearson = 0.0;
    let mut sum_obs_exp = 0.0;
    for (pat, &obs) in &pat_counts {
        let mut p_pat = 0.0;
        for c in 0..fit.n_classes {
            let mut pc = fit.class_probs[c];
            for (ui, (vname, fam, link, levels, base_out, sibs)) in unique_outcomes.iter().enumerate() {
                let yi = pat[ui];
                if yi == -999 {
                    continue;
                }
                let py = match fam {
                    GsemFamily::Bernoulli => {
                        let cons = fit
                            .params
                            .iter()
                            .enumerate()
                            .find(|(_, pm)| {
                                pm.target_var == *vname && pm.class_idx == Some(c) && pm.is_cons
                            })
                            .map(|(pi, _)| fit.theta[pi])
                            .unwrap_or(0.0);
                        let pr1 = link_cdf(link, cons);
                        if yi > 0 { pr1 } else { 1.0 - pr1 }
                    }
                    GsemFamily::Ordinal => {
                        let cuts: Vec<f64> = fit
                            .params
                            .iter()
                            .enumerate()
                            .filter(|(_, pm)| {
                                pm.target_var == *vname && pm.class_idx == Some(c) && pm.is_cut
                            })
                            .map(|(pi, _)| fit.theta[pi])
                            .collect();
                        let pos = levels.iter().position(|&lv| lv == yi).unwrap_or(0);
                        let lo = if pos == 0 {
                            0.0
                        } else {
                            link_cdf(link, cuts[pos - 1])
                        };
                        let hi = if pos >= cuts.len() {
                            1.0
                        } else {
                            link_cdf(link, cuts[pos])
                        };
                        (hi - lo).clamp(1e-12, 1.0)
                    }
                    GsemFamily::Multinomial => {
                        let alphas: Vec<(i64, f64)> = sibs
                            .iter()
                            .map(|&(lv, ei)| {
                                let a = fit
                                    .params
                                    .iter()
                                    .enumerate()
                                    .find(|(_, pm)| {
                                        param_matches_endog(pm, &fit.endog[ei])
                                            && pm.class_idx == Some(c)
                                            && pm.is_cons
                                    })
                                    .map(|(pi, _)| fit.theta[pi])
                                    .unwrap_or(0.0);
                                (lv, a)
                            })
                            .collect();
                        let mx = alphas.iter().map(|&(_, a)| a).fold(0.0_f64, f64::max);
                        let mut denom = (-mx).exp();
                        let mut num = if yi == *base_out { (-mx).exp() } else { 0.0 };
                        for &(lv, a) in &alphas {
                            let e = (a - mx).exp();
                            denom += e;
                            if lv == yi {
                                num = e;
                            }
                        }
                        if denom > 0.0 { (num / denom).clamp(1e-12, 1.0) } else { 1e-12 }
                    }
                    _ => 1.0,
                };
                pc *= py;
            }
            p_pat += pc;
        }
        let exp_c = (n * p_pat).max(1e-12);
        sum_obs_exp += n * p_pat;
        g2 += 2.0 * obs * (obs / exp_c).ln();
        pearson += (obs - exp_c) * (obs - exp_c) / exp_c;
    }
    // Include empty-cell contribution (+E_r for O_r = 0) in Pearson chi2
    let n_eff = if n_complete > 0.0 { n_complete } else { n };
    pearson += (n_eff - sum_obs_exp).max(0.0);

    let n_cells: f64 = unique_outcomes
        .iter()
        .map(|(_, fam, _, levels, _, _)| match fam {
            GsemFamily::Bernoulli => 2.0,
            GsemFamily::Ordinal | GsemFamily::Multinomial => levels.len().max(2) as f64,
            _ => 2.0,
        })
        .product::<f64>()
        .min(1e9);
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
    Ok((r_sc, r_mat))
}

/// Approximate log(Gamma(z)) via Lanczos series (used for Weibull mean time).
fn ln_gamma_approx(z: f64) -> f64 {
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
        std::f64::consts::PI.ln()
            - (std::f64::consts::PI * z).sin().ln()
            - ln_gamma_approx(1.0 - z)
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

/// Evaluate Stata 19 `gsem` predicted value (`eta`, `pr`, or `mu`) for an equation.
#[allow(clippy::too_many_arguments)]
pub fn eval_gsem_pred_value(
    es: &crate::sem::GsemEndogSpec,
    eta: f64,
    aux1: f64,
    cuts: &[f64],
    trials: f64,
    want_eta: bool,
    want_pr: bool,
    outcome_val: Option<i64>,
    mlogit_etas: Option<&[(i64, f64)]>,
) -> f64 {
    if want_eta {
        return eta;
    }
    let link_cdf = |x: f64| -> f64 {
        match es.link {
            GsemLink::Probit => normal_cdf(x),
            GsemLink::Cloglog => 1.0 - (-x.clamp(-30.0, 20.0).exp()).exp(),
            _ => inv_logit(x),
        }
    };
    match (&es.family, &es.link) {
        (GsemFamily::Bernoulli | GsemFamily::Beta, _) => link_cdf(eta),
        (GsemFamily::Binomial { .. }, _) => {
            let p = link_cdf(eta);
            if want_pr { p } else { trials * p }
        }
        (GsemFamily::Poisson | GsemFamily::Nbinomial { .. } | GsemFamily::Gamma, _) => eta.exp(),
        (GsemFamily::Exponential, _) => {
            if es.aft {
                eta.exp()
            } else {
                (-eta).exp()
            }
        }
        (GsemFamily::Weibull, _) => {
            let p = aux1.exp().max(1e-6);
            let gam = ln_gamma_approx(1.0 + 1.0 / p).exp();
            if es.aft {
                eta.exp() * gam
            } else {
                (-eta / p).exp() * gam
            }
        }
        (GsemFamily::Lognormal, _) => {
            let sig = aux1.exp();
            (eta + 0.5 * sig * sig).exp()
        }
        (GsemFamily::Loglogistic, _) => {
            let gam = aux1.exp();
            if gam > 0.0 && gam < 1.0 {
                let pg = std::f64::consts::PI * gam;
                eta.exp() * pg / pg.sin()
            } else {
                f64::NAN
            }
        }
        (GsemFamily::Ordinal, _) => {
            if cuts.is_empty() || es.outcome_levels.is_empty() {
                return eta;
            }
            if let Some(lv) = outcome_val {
                let Some(pos) = es.outcome_levels.iter().position(|&v| v == lv) else {
                    return f64::NAN;
                };
                let lo = if pos == 0 { 0.0 } else { link_cdf(cuts[pos - 1] - eta) };
                let hi = if pos >= cuts.len() { 1.0 } else { link_cdf(cuts[pos] - eta) };
                (hi - lo).clamp(0.0, 1.0)
            } else {
                let mut ex = 0.0;
                let mut prev = 0.0;
                for (k, &cut) in cuts.iter().enumerate() {
                    let cdf = link_cdf(cut - eta);
                    let pk = (cdf - prev).max(0.0);
                    ex += es.outcome_levels.get(k).copied().unwrap_or(k as i64) as f64 * pk;
                    prev = cdf;
                }
                let last_lv = es
                    .outcome_levels
                    .last()
                    .copied()
                    .unwrap_or(cuts.len() as i64) as f64;
                ex + last_lv * (1.0 - prev).max(0.0)
            }
        }
        (GsemFamily::Multinomial, _) => {
            if let Some(me) = mlogit_etas {
                let lv = outcome_val
                    .or_else(|| endog_mlogit_level(es))
                    .unwrap_or(es.base_outcome);
                let mx = me
                    .iter()
                    .map(|&(_, v)| v)
                    .fold(0.0_f64, f64::max);
                let mut denom = (-mx).exp();
                let mut num = if lv == es.base_outcome { (-mx).exp() } else { 0.0 };
                for &(cat, ev) in me {
                    let e = (ev - mx).exp();
                    denom += e;
                    if cat == lv {
                        num = e;
                    }
                }
                if denom > 0.0 { num / denom } else { f64::NAN }
            } else {
                eta
            }
        }
        (GsemFamily::Gaussian, GsemLink::Log) => eta.exp(),
        _ => eta,
    }
}

pub fn eval_eq_aux_cuts(
    fit: &GsemFitResult,
    theta: &[f64],
    es: &crate::sem::GsemEndogSpec,
    target_cls: usize,
    g: usize,
) -> (f64, Vec<f64>) {
    let mut aux1 = if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 };
    let mut cuts = Vec::new();
    for (pi, pm) in fit.params.iter().enumerate() {
        if !pm.is_aux
            || pm.target_var != es.var
            || pm.class_idx.unwrap_or(0) != target_cls
            || pm.group_idx.unwrap_or(0) != g
        {
            continue;
        }
        if pm.is_cut {
            cuts.push(theta[pi]);
        } else if !pm.is_cov {
            aux1 = theta[pi];
        }
    }
    (aux1, cuts)
}

pub fn eval_eq_trials(
    es: &crate::sem::GsemEndogSpec,
    var_data: &HashMap<String, Vec<Option<f64>>>,
    loc: usize,
) -> f64 {
    match &es.family {
        GsemFamily::Binomial { trials: Some(tv), count } => var_data
            .get(tv)
            .and_then(|v| v.get(loc))
            .and_then(|&x| x)
            .unwrap_or_else(|| count.unwrap_or(1.0)),
        GsemFamily::Binomial { count: Some(n), .. } => *n,
        _ => 1.0,
    }
}

pub fn eval_eq_offset_exposure(
    es: &crate::sem::GsemEndogSpec,
    var_data: &HashMap<String, Vec<Option<f64>>>,
    loc: usize,
) -> f64 {
    let mut add = 0.0;
    if let Some(ref off) = es.offset {
        if let Some(v) = var_data.get(off).and_then(|c| c.get(loc)).and_then(|&x| x) {
            add += v;
        }
    }
    if let Some(ref exp_v) = es.exposure {
        if let Some(v) = var_data.get(exp_v).and_then(|c| c.get(loc)).and_then(|&x| x) {
            if v > 0.0 {
                add += v.ln();
            }
        }
    }
    add
}

pub fn predict_gsem(
    fit: &GsemFitResult,
    ds: &Dataset,
    newvars: &[String],
    opts: &crate::sem::GsemPredictOpts,
) -> Result<Dataset, String> {
    let mut out = ds.clone();
    let n_rows = out.rows.len();
    let mode = opts.mode.as_str();
    let storage_type = opts.storage_type;
    // Map sample row index -> local index in fit
    let mut row_to_local: HashMap<usize, usize> = HashMap::new();
    for (loc, &orig) in fit.sample_indices.iter().enumerate() {
        row_to_local.insert(orig, loc);
    }

    let g_col = if fit.n_groups > 1 {
        fit.group_var.as_ref().and_then(|gv| out.variable_index(gv))
    } else {
        None
    };
    let row_group_idx = |ri: usize| -> Option<usize> {
        if let Some(gc) = g_col {
            match ds.rows[ri][gc] {
                Cell::Number(v) if v.is_finite() => {
                    let gid = v.round() as i64;
                    fit.group_levels.iter().position(|&gl| gl == gid)
                }
                _ => None,
            }
        } else {
            Some(0)
        }
    };
    let latent_cluster_key = |ls: &crate::sem::GsemLatentSpec, ri: usize, loc: usize| -> String {
        if ls.level_parts.is_empty() {
            return loc.to_string();
        }
        let parts: Vec<String> = ls
            .level_parts
            .iter()
            .map(|lv| {
                ds.variable_index(lv)
                    .map(|col| match ds.rows[ri][col] {
                        Cell::Number(v) if v.is_finite() => v.round().to_string(),
                        Cell::String(ref s) => s.clone(),
                        _ => "0".to_string(),
                    })
                    .unwrap_or_else(|| "0".to_string())
            })
            .collect();
        parts.join(">")
    };

    match mode {
        "classposteriorpr" | "classpost" => {
            let class_idxs: Vec<usize> = if let Some(ci) = opts.class_idx {
                if ci >= fit.n_classes {
                    return Err(crate::errors::rc_err(198, format!("class {} out of range", ci + 1)));
                }
                vec![ci]
            } else {
                (0..fit.n_classes).collect()
            };
            for (k, nv) in newvars.iter().enumerate() {
                let Some(&c) = class_idxs.get(k) else { break };
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type,
                    format: default_format(storage_type).to_string(),
                    label: format!("Posterior probability for class {}", c + 1),
                    value_label: String::new(),
                });
                for ri in 0..n_rows {
                    let cell = if !opts.pred_mask.get(ri).copied().unwrap_or(true) {
                        Cell::Missing
                    } else {
                        row_to_local
                            .get(&ri)
                            .map(|&loc| Cell::Number(fit.class_posteriors[loc][c]))
                            .unwrap_or(Cell::Missing)
                    };
                    out.rows[ri].push(cell);
                }
            }
        }
        "classpr" => {
            let class_idxs: Vec<usize> = if let Some(ci) = opts.class_idx {
                if ci >= fit.n_classes {
                    return Err(crate::errors::rc_err(198, format!("class {} out of range", ci + 1)));
                }
                vec![ci]
            } else {
                (0..fit.n_classes).collect()
            };
            for (k, nv) in newvars.iter().enumerate() {
                let Some(&c) = class_idxs.get(k) else { break };
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type,
                    format: default_format(storage_type).to_string(),
                    label: format!("Prior probability for class {}", c + 1),
                    value_label: String::new(),
                });
                for ri in 0..n_rows {
                    let cell = if !opts.pred_mask.get(ri).copied().unwrap_or(true) {
                        Cell::Missing
                    } else {
                        row_to_local
                            .get(&ri)
                            .map(|&loc| Cell::Number(fit.class_priors[loc][c]))
                            .unwrap_or(Cell::Missing)
                    };
                    out.rows[ri].push(cell);
                }
            }
        }
        "latent" | "ebmeans" | "ebmodes" => {
            let use_mode = mode == "ebmodes";
            let src = if use_mode { &fit.eb_modes } else { &fit.eb_means };
            let target_idxs: Vec<usize> = if opts.targets.is_empty() {
                (0..fit.latents.len()).collect()
            } else {
                let mut v = Vec::with_capacity(opts.targets.len());
                for t in &opts.targets {
                    let idx = fit
                        .latents
                        .iter()
                        .position(|ls| ls.full_name == *t || ls.name == *t)
                        .ok_or_else(|| crate::errors::rc_err(111, format!("latent variable {t} not found in model")))?;
                    v.push(idx);
                }
                v
            };
            for (k, nv) in newvars.iter().enumerate() {
                let Some(&li) = target_idxs.get(k) else { break };
                let ls = &fit.latents[li];
                let scores = src.get(&ls.full_name);
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type,
                    format: default_format(storage_type).to_string(),
                    label: format!("EB prediction for {}", ls.full_name),
                    value_label: String::new(),
                });
                for ri in 0..n_rows {
                    let cell = if !opts.pred_mask.get(ri).copied().unwrap_or(true) {
                        Cell::Missing
                    } else if let Some(&loc) = row_to_local.get(&ri) {
                        let key = latent_cluster_key(ls, ri, loc);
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
            let want_pr = mode == "pr";
            let explicit_cls = opts.class_idx;
            if let Some(tc) = explicit_cls {
                if tc >= fit.n_classes {
                    return Err(crate::errors::rc_err(198, format!("class {} out of range", tc + 1)));
                }
            }
            let single_var_disc = !fit.endog.is_empty()
                && fit.endog.iter().all(|es| {
                    es.var == fit.endog[0].var
                        && matches!(es.family, GsemFamily::Ordinal | GsemFamily::Multinomial)
                });
            let expand_disc = want_pr
                || (mode == "mu"
                    && !fit.endog.is_empty()
                    && matches!(fit.endog[0].family, GsemFamily::Multinomial));
            let expand_disc_multi = want_pr
                || (mode == "mu"
                    && fit
                        .endog
                        .iter()
                        .any(|es| matches!(es.family, GsemFamily::Multinomial)));
            // Build list of (endog_idx, optional outcome_val) targets
            let req_targets: Vec<(usize, Option<i64>)> = if let Some(ref oc) = opts.outcome {
                if let Some(idx) = fit.endog.iter().position(|es| es.var == *oc) {
                    vec![(idx, None)]
                } else if let Ok(lv) = oc.parse::<i64>() {
                    let idx = fit
                        .endog
                        .iter()
                        .position(|es| matches!(es.family, GsemFamily::Ordinal | GsemFamily::Multinomial))
                        .ok_or_else(|| crate::errors::rc_err(111, format!("outcome {oc} not found in model")))?;
                    vec![(idx, Some(lv))]
                } else if let Some((lv_s, var_s)) = oc.split_once('.') {
                    if let Ok(lv) = lv_s.trim().parse::<i64>() {
                        let vn = var_s.trim();
                        let idx = fit
                            .endog
                            .iter()
                            .position(|es| es.var == vn)
                            .ok_or_else(|| crate::errors::rc_err(111, format!("outcome {oc} not found in model")))?;
                        vec![(idx, Some(lv))]
                    } else {
                        return Err(crate::errors::rc_err(111, format!("outcome {oc} not found in model")));
                    }
                } else {
                    return Err(crate::errors::rc_err(111, format!("outcome {oc} not found in model")));
                }
            } else if !opts.targets.is_empty() {
                let mut v = Vec::with_capacity(opts.targets.len());
                for t in &opts.targets {
                    let idx = fit
                        .endog
                        .iter()
                        .position(|es| es.var == *t)
                        .ok_or_else(|| crate::errors::rc_err(111, format!("outcome {t} not found in model")))?;
                    v.push((idx, None));
                }
                v
            } else if expand_disc && single_var_disc {
                fit.endog[0]
                    .outcome_levels
                    .iter()
                    .map(|&lv| (0, Some(lv)))
                    .collect()
            } else if expand_disc_multi && newvars.len() > 1 && fit.endog.iter().any(|es| matches!(es.family, GsemFamily::Ordinal | GsemFamily::Multinomial)) {
                let idx = fit
                    .endog
                    .iter()
                    .position(|es| matches!(es.family, GsemFamily::Ordinal | GsemFamily::Multinomial))
                    .unwrap();
                fit.endog[idx]
                    .outcome_levels
                    .iter()
                    .map(|&lv| (idx, Some(lv)))
                    .collect()
            } else {
                (0..fit.endog.len())
                    .map(|i| {
                        let lv = if matches!(fit.endog[i].family, GsemFamily::Multinomial) {
                            endog_mlogit_level(&fit.endog[i])
                        } else {
                            None
                        };
                        (i, lv)
                    })
                    .collect()
            };
            let eval_eq_eta_full = |es: &crate::sem::GsemEndogSpec, ri: usize, loc: usize, cls_i: usize, g: usize| -> f64 {
                let mut eta = eval_eq_offset_exposure(es, &fit.var_data, loc);
                for (pi, pm) in fit.params.iter().enumerate() {
                    if !param_matches_endog(pm, es)
                        || pm.class_idx.unwrap_or(0) != cls_i
                        || pm.group_idx.unwrap_or(0) != g
                    {
                        continue;
                    }
                    if pm.is_cons {
                        eta += fit.theta[pi];
                    } else if let Some(t) = match_rhs_term(&es.rhs_terms, &pm.col, false) {
                        eta += fit.theta[pi]
                            * eval_design_term_obs(t, &fit.var_data, loc).unwrap_or(0.0);
                    }
                }
                if !opts.fixedonly {
                    for t in &es.rhs_terms {
                        if !t.is_latent {
                            continue;
                        }
                        let full = if let Some(ref ll) = t.latent_level {
                            format!("{}[{ll}]", t.latent_name.as_deref().unwrap_or(""))
                        } else {
                            t.latent_name.clone().unwrap_or_default()
                        };
                        let Some(ls) = fit.latents.iter().find(|l| l.full_name == full) else {
                            continue;
                        };
                        let Some(map) = fit.eb_means.get(&ls.full_name) else {
                            continue;
                        };
                        let key = latent_cluster_key(ls, ri, loc);
                        if let Some(&u) = map.get(&key) {
                            let load = fit
                                .params
                                .iter()
                                .enumerate()
                                .find(|(_, pm)| {
                                    param_matches_endog(pm, es)
                                        && pm.class_idx.unwrap_or(0) == cls_i
                                        && pm.group_idx.unwrap_or(0) == g
                                        && (pm.col == t.label || pm.col.ends_with(&format!("#{}", t.label)))
                                })
                                .map(|(pi, _)| fit.theta[pi])
                                .unwrap_or(0.0);
                            let mult = if !t.factor_conditions.is_empty() || !t.cont_vars.is_empty() {
                                eval_design_term_obs(t, &fit.var_data, loc).unwrap_or(0.0)
                            } else {
                                1.0
                            };
                            eta += load * mult * u;
                        }
                    }
                }
                eta
            };
            for (k, nv) in newvars.iter().enumerate() {
                let Some(&(ei, outcome_val)) = req_targets.get(k) else { break };
                let es = &fit.endog[ei];
                out.variables.push(VariableMeta {
                    name: nv.clone(),
                    storage_type,
                    format: default_format(storage_type).to_string(),
                    label: format!("Predicted {} for {}", mode, es.var),
                    value_label: String::new(),
                });
                let is_mlogit = matches!(es.family, GsemFamily::Multinomial);
                let sib_mlogit: Vec<(i64, usize)> = if is_mlogit {
                    fit.endog
                        .iter()
                        .enumerate()
                        .filter(|(_, e2)| matches!(e2.family, GsemFamily::Multinomial) && e2.var == es.var)
                        .map(|(j, e2)| (endog_mlogit_level(e2).unwrap_or(e2.base_outcome + 1), j))
                        .collect()
                } else {
                    Vec::new()
                };
                for ri in 0..n_rows {
                    let cell = if !opts.pred_mask.get(ri).copied().unwrap_or(true) {
                        Cell::Missing
                    } else if let (Some(&loc), Some(g)) = (row_to_local.get(&ri), row_group_idx(ri)) {
                        let trials = eval_eq_trials(es, &fit.var_data, loc);
                        let eval_for_class = |cls_i: usize| -> f64 {
                            let eta = eval_eq_eta_full(es, ri, loc, cls_i, g);
                            let (aux1, cuts) = eval_eq_aux_cuts(fit, &fit.theta, es, cls_i, g);
                            let mlogit_etas = if is_mlogit {
                                let mut v = Vec::with_capacity(sib_mlogit.len());
                                for &(lv, j) in &sib_mlogit {
                                    v.push((lv, eval_eq_eta_full(&fit.endog[j], ri, loc, cls_i, g)));
                                }
                                Some(v)
                            } else {
                                None
                            };
                            eval_gsem_pred_value(
                                es,
                                eta,
                                aux1,
                                &cuts,
                                trials,
                                want_eta,
                                want_pr,
                                outcome_val,
                                mlogit_etas.as_deref(),
                            )
                        };
                        let val = if let Some(tc) = explicit_cls {
                            eval_for_class(tc)
                        } else if fit.n_classes > 1 {
                            let mut acc = 0.0;
                            for c in 0..fit.n_classes {
                                let pc = fit
                                    .class_priors
                                    .get(loc)
                                    .and_then(|row| row.get(c))
                                    .copied()
                                    .unwrap_or_else(|| fit.class_probs.get(c).copied().unwrap_or(0.0));
                                acc += pc * eval_for_class(c);
                            }
                            acc
                        } else {
                            eval_for_class(0)
                        };
                        if val.is_finite() {
                            Cell::Number(val)
                        } else {
                            Cell::Missing
                        }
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
