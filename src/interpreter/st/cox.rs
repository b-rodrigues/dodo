#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for `stcox`, `predict` after `stcox`, `estat phtest`, and `estat concordance`.

use std::collections::{BTreeMap, BTreeSet};

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset};
use crate::interpreter::coef_table::{fmt_g, fmt_int_commas};
use crate::interpreter::parser::split_weight_clause;
use crate::interpreter::{
    parse_paren_option, rc_err, split_comma, split_names, split_option_tokens, split_qualifiers,
    Interpreter,
};
use crate::output::println;
use crate::regression::{
    chi2_sf, expand_rhs_design, normal_inv_cdf, solve_linear_system, DesignTerm,
};
use crate::st::cox::{
    compute_cox_postest, compute_gonen_heller_k, compute_harrell_c, compute_phtest, fit_stcox_full,
    two_sided_p, CoxObs, CoxTies, StcoxMeta,
};
use crate::st::{
    cell_key, extract_surv_obs, fmt_cell_labeled, require_st_cols, st_id_col, StModelState,
    StSettings,
};

fn build_term_label(ds: &Dataset, name: &str) -> String {
    // Map `2.wbc3cat` -> value label when available
    if let Some((lvl_s, var)) = name.split_once('.') {
        if let Ok(col) = ds.column_index(var) {
            if let Ok(lvl) = lvl_s.parse::<f64>() {
                let vl = fmt_cell_labeled(ds, col, &Cell::Number(lvl));
                if !vl.is_empty() && vl != lvl_s {
                    return vl;
                }
            }
        }
    }
    name.to_string()
}

pub(super) fn eval_design_term(ds: &Dataset, row: usize, term: &DesignTerm) -> f64 {
    term.eval(&ds.rows[row]).unwrap_or(f64::NAN)
}

fn expand_wild_stub(stub: &str, count: usize) -> Vec<String> {
    if let Some(base) = stub.strip_suffix('*') {
        (1..=count).map(|i| format!("{base}{i}")).collect()
    } else {
        let toks = split_names(stub);
        if toks.len() == count {
            toks
        } else {
            (1..=count).map(|i| format!("{stub}{i}")).collect()
        }
    }
}

fn store_st_bv(
    interp: &mut Interpreter,
    names: &[String],
    beta: &[f64],
    v_mat: &[Vec<f64>],
) {
    let k = beta.len();
    let mut b_mat = crate::interpreter::StataMatrix::new(1, k, beta.to_vec());
    b_mat.col_names = names.to_vec();
    let mut v_flat = Vec::with_capacity(k * k);
    for row in v_mat {
        v_flat.extend_from_slice(row);
    }
    let mut vm = crate::interpreter::StataMatrix::new(k, k, v_flat);
    vm.row_names = names.to_vec();
    vm.col_names = names.to_vec();
    interp.e_matrices.insert("b".to_string(), b_mat);
    interp.e_matrices.insert("V".to_string(), vm);
}

fn print_cox_table(
    meta: &StcoxMeta,
    level: f64,
    nohr: bool,
    shared_label: Option<&str>,
) {
    let zcrit = normal_inv_cdf(0.5 + level / 200.0);
    let ties_lbl = match meta.ties.as_str() {
        "none" => "no ties",
        "efron" => "Efron method for ties",
        "exactm" => "exact marginal likelihood method for ties",
        "exactp" => "exact partial likelihood method for ties",
        _ => "Breslow method for ties",
    };
    let title = if !meta.strata_vars.is_empty() {
        format!("Stratified Cox regression with {ties_lbl}")
    } else if meta.shared_var.is_some() {
        "Cox regression with Breslow method for ties\nGamma shared frailty".to_string()
    } else {
        format!("Cox regression with {ties_lbl}")
    };
    println!();
    println!("{title}");
    if let Some(sv) = shared_label {
        println!("Group variable: {sv}");
    }
    if !meta.strata_vars.is_empty() {
        println!("Strata variable: {}", meta.strata_vars.join(" "));
    }
    let ll_lbl = if meta.is_wald && meta.shared_var.is_none() {
        "Log pseudolikelihood"
    } else {
        "Log likelihood"
    };
    let df_m = meta.term_names.len();
    let chi_lbl = if meta.is_wald {
        format!("Wald chi2({df_m})")
    } else {
        format!("LR chi2({df_m})")
    };
    println!();
    println!(
        "{:<40} {:>16} = {:>10}",
        format!("No. of subjects = {:>12}", fmt_int_commas(meta.n_sub)),
        "Number of obs",
        fmt_int_commas(meta.n_obs)
    );
    if let Some(ng) = meta.n_groups {
        println!(
            "{:<40} {:>16} = {:>10}",
            format!("No. of failures = {:>12}", fmt_int_commas(meta.n_fail)),
            "Number of groups",
            fmt_int_commas(ng)
        );
    } else {
        println!(
            "{:<40}",
            format!("No. of failures = {:>12}", fmt_int_commas(meta.n_fail))
        );
    }
    println!(
        "{:<40} {:>16} = {:>10.2}",
        format!("Time at risk    = {:>12}", fmt_g(meta.risk, 10)),
        chi_lbl,
        meta.chi2
    );
    println!(
        "{:<40} {:>16} = {:>10.4}",
        format!("{ll_lbl} = {:>11.6}", meta.log_lik),
        "Prob > chi2",
        meta.p_chi2
    );
    println!();
    if let (Some(cv), Some(nc)) = (&meta.cluster_var, meta.n_clusters) {
        println!(
            "(Std. err. adjusted for {} clusters in {cv})",
            fmt_int_commas(nc)
        );
    }
    let col_hdr = if nohr { "Coefficient" } else { "Haz. ratio" };
    println!("{}", "-".repeat(78));
    println!(
        "{:>12} | {:>10} {:>10} {:>7} {:>7}    [{level:.0}% conf. interval]",
        "_t", col_hdr, "Std. err.", "z", "P>|z|"
    );
    println!("{}+{}", "-".repeat(13), "-".repeat(64));
    let n_main = df_m.saturating_sub(meta.tvc_names.len());
    for i in 0..df_m {
        if i == n_main && !meta.tvc_names.is_empty() {
            println!("{:>12} |", "tvc");
        }
        let b = meta.beta[i];
        let se = if i < meta.v_mat.len() {
            meta.v_mat[i][i].max(0.0).sqrt()
        } else {
            f64::NAN
        };
        let z = if se > 0.0 && se.is_finite() { b / se } else { 0.0 };
        let pv = two_sided_p(z);
        let (db, dse, lo, hi) = if nohr {
            (b, se, b - zcrit * se, b + zcrit * se)
        } else {
            let e = b.exp();
            (e, e * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
        };
        let lbl = if i < meta.term_labels.len() {
            &meta.term_labels[i]
        } else {
            &meta.term_names[i]
        };
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            lbl,
            fmt_g(db, 9),
            fmt_g(dse, 9),
            z,
            pv,
            fmt_g(lo, 9),
            fmt_g(hi, 9),
        );
    }
    if let (Some(th), Some(th_se)) = (meta.theta, meta.theta_se) {
        println!("{}+{}", "-".repeat(13), "-".repeat(64));
        println!(
            "{:>12} | {:>10} {:>10}",
            "theta",
            fmt_g(th, 9),
            fmt_g(th_se, 9)
        );
    }
    println!("{}", "-".repeat(78));
    if let (Some(ll_nf), Some(_)) = (meta.ll_nonfrailty, meta.theta) {
        let chibar = (2.0 * (meta.log_lik - ll_nf)).max(0.0);
        let pchibar = if chibar < 1e-10 {
            1.0
        } else {
            0.5 * chi2_sf(chibar, 1.0)
        };
        println!("LR test of theta=0: chibar2(01) = {chibar:.2}   Prob >= chibar2 = {pchibar:.3}");
    }
    if !meta.tvc_names.is_empty() {
        let te = meta.texp.as_deref().unwrap_or("_t");
        println!("Note: Variables in tvc equation interacted with {te}.");
    }
}

impl Interpreter {
    pub(in crate::interpreter) fn exec_stcox_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut ties = CoxTies::Breslow;
        let mut nohr = false;
        let mut hr_opt = false;
        let mut vce_kind = "oim".to_string();
        let mut cluster_var: Option<String> = None;
        let mut strata_vars: Vec<String> = Vec::new();
        let mut shared_var: Option<String> = None;
        let mut tvc_vars: Vec<String> = Vec::new();
        let mut texp: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut estimate_null = false;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "efron" {
                ties = CoxTies::Efron;
            } else if low == "breslow" {
                ties = CoxTies::Breslow;
            } else if low == "exactm" {
                ties = CoxTies::ExactM;
            } else if low == "exactp" {
                ties = CoxTies::ExactP;
            } else if low == "nohr" {
                nohr = true;
            } else if low == "hr" {
                hr_opt = true;
            } else if low == "estimate" {
                estimate_null = true;
            } else if low == "robust" || low == "r" {
                vce_kind = "robust".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce_kind = "cluster".to_string();
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let vt = toks.next().unwrap_or("").to_ascii_lowercase();
                match vt.as_str() {
                    "oim" => vce_kind = "oim".to_string(),
                    "robust" | "r" => vce_kind = "robust".to_string(),
                    "cluster" | "cl" => {
                        vce_kind = "cluster".to_string();
                        cluster_var = toks.next().map(|s| s.to_string());
                    }
                    other => return Err(rc_err(198, format!("vce({other}) not implemented"))),
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "str"]) {
                strata_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["shared"]) {
                shared_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["tvc"]) {
                tvc_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["texp"]) {
                texp = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner.trim().to_string());
            } else if matches!(low.as_str(), "nolog" | "noshow" | "log")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("stcox option is not implemented: {opt}")));
            }
        }

        let (main_nw, _wopt) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_nw)?;
        let rhs_tokens = split_names(varlist_str.trim());

        // Replay mode (`stcox` or `stcox, nohr`) when no variables and not `estimate`
        if rhs_tokens.is_empty() && !estimate_null && tvc_vars.is_empty() {
            if let Some(StModelState::Stcox(ref m)) = self.last_st_model {
                if !quiet {
                    let eff_nohr = if hr_opt { false } else if nohr { true } else { m.nohr };
                    print_cox_table(m, self.level, eff_nohr, m.shared_var.as_deref());
                }
                return Ok(());
            }
        }

        let meta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
            let id_col = st_id_col(ds);
            let settings = StSettings::read(ds);
            let w_col = settings
                .as_ref()
                .and_then(|s| s.weight_var.as_deref())
                .and_then(|w| ds.variable_index(w));
            let w_is_pw = settings
                .as_ref()
                .and_then(|s| s.weight_type.as_deref())
                == Some("pweight");
            if w_is_pw && vce_kind == "oim" {
                vce_kind = "robust".to_string();
            }

            let mask = self.selected_mask(ds, &qualifiers)?;
            let candidate_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(r, &keep)| {
                    if !keep || ds.rows[r][st_col].as_number() != Some(1.0) {
                        return None;
                    }
                    let (Some(t), Some(t0)) =
                        (ds.rows[r][t_col].as_number(), ds.rows[r][t0_col].as_number())
                    else {
                        return None;
                    };
                    if t <= t0 {
                        return None;
                    }
                    Some(r)
                })
                .collect();

            let (main_names, main_terms) = if rhs_tokens.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                expand_rhs_design(ds, &rhs_tokens, &candidate_rows)?
            };
            let (tvc_names, tvc_terms) = if tvc_vars.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                expand_rhs_design(ds, &tvc_vars, &candidate_rows)?
            };
            let st_cols: Vec<usize> = strata_vars
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<_, _>>()?;
            let cl_col = match &cluster_var {
                Some(cv) => Some(ds.column_index(cv)?),
                None => id_col,
            };
            let eff_cluster_var = if vce_kind == "robust" || vce_kind == "cluster" {
                cluster_var
                    .clone()
                    .or_else(|| settings.as_ref().and_then(|s| s.id_var.clone()))
            } else {
                None
            };
            let sh_col = match &shared_var {
                Some(sv) => Some(ds.column_index(sv)?),
                None => None,
            };
            let off_col = match &offset_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };

            let mut strata_map: BTreeMap<String, usize> = BTreeMap::new();
            let mut strata_keys = Vec::new();
            let mut shared_map: BTreeMap<String, usize> = BTreeMap::new();
            let mut cluster_set: BTreeSet<String> = BTreeSet::new();
            let mut subj_set: BTreeSet<String> = BTreeSet::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let mut row_stratum = vec![0usize; ds.row_count()];
            let mut obs = Vec::new();

            for &r in &candidate_rows {
                let mut x_main = Vec::with_capacity(main_terms.len());
                let mut ok = true;
                for tm in &main_terms {
                    let v = eval_design_term(ds, r, tm);
                    if !v.is_finite() {
                        ok = false;
                        break;
                    }
                    x_main.push(v);
                }
                if !ok {
                    continue;
                }
                let mut x_tvc = Vec::with_capacity(tvc_terms.len());
                for tm in &tvc_terms {
                    let v = eval_design_term(ds, r, tm);
                    if !v.is_finite() {
                        ok = false;
                        break;
                    }
                    x_tvc.push(v);
                }
                if !ok {
                    continue;
                }
                let offset = match off_col {
                    Some(oc) => match ds.rows[r][oc].as_number() {
                        Some(v) => v,
                        None => continue,
                    },
                    None => 0.0,
                };
                let w = match w_col {
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(v) if v > 0.0 => v,
                        _ => continue,
                    },
                    None => 1.0,
                };
                let t0 = ds.rows[r][t0_col].as_number().unwrap();
                let t = ds.rows[r][t_col].as_number().unwrap();
                let d = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
                let st_key = if st_cols.is_empty() {
                    "all".to_string()
                } else {
                    st_cols
                        .iter()
                        .map(|&c| cell_key(&ds.rows[r][c]))
                        .collect::<Vec<_>>()
                        .join("|")
                };
                let next_st = strata_map.len();
                let stratum = *strata_map.entry(st_key.clone()).or_insert_with(|| {
                    strata_keys.push(st_key);
                    next_st
                });
                let id_key = match id_col {
                    Some(ic) => cell_key(&ds.rows[r][ic]),
                    None => r.to_string(),
                };
                let cl_key = match cl_col {
                    Some(cc) => cell_key(&ds.rows[r][cc]),
                    None => r.to_string(),
                };
                let sh_idx = sh_col.map(|sc| {
                    let sk = cell_key(&ds.rows[r][sc]);
                    let next = shared_map.len();
                    *shared_map.entry(sk).or_insert(next)
                });
                cluster_set.insert(cl_key.clone());
                subj_set.insert(id_key.clone());
                sample_mask[r] = true;
                row_stratum[r] = stratum;
                obs.push(CoxObs {
                    row_idx: r,
                    id_key,
                    stratum,
                    cluster_key: cl_key,
                    shared_idx: sh_idx,
                    t0,
                    t,
                    d,
                    w,
                    x_main,
                    x_tvc_base: x_tvc,
                    offset,
                });
            }

            if obs.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }

            let p_main = main_names.len();
            let p_tvc = tvc_names.len();
            let sh_ng = sh_col.map(|_| shared_map.len());
            let fit = fit_stcox_full(
                &obs,
                p_main,
                p_tvc,
                ties,
                texp.as_deref(),
                &vce_kind,
                sh_ng,
            )?;
            let post = compute_cox_postest(
                &obs,
                ds.row_count(),
                p_main,
                &fit.beta,
                &fit.v_oim,
                ties,
                texp.as_deref(),
                &fit.log_frailty_group,
            );

            let mut all_names = main_names.clone();
            all_names.extend(tvc_names.iter().cloned());
            let term_labels: Vec<String> = all_names
                .iter()
                .map(|nm| build_term_label(ds, nm))
                .collect();
            let mut mean_x = vec![0.0_f64; p_main];
            let tot_w: f64 = obs.iter().map(|o| o.w).sum();
            for o in &obs {
                for j in 0..p_main {
                    mean_x[j] += o.w * o.x_main[j];
                }
            }
            if tot_w > 0.0 {
                for m in &mut mean_x {
                    *m /= tot_w;
                }
            }
            let n_fail: usize = obs.iter().filter(|o| o.d).count();
            let risk: f64 = obs.iter().map(|o| (o.t - o.t0) * o.w).sum();
            let eff_ties = if !fit.has_ties && ties == CoxTies::Breslow {
                "none".to_string()
            } else {
                ties.as_str().to_string()
            };
            let n_clusters = if eff_cluster_var.is_some() {
                Some(cluster_set.len())
            } else {
                None
            };

            StcoxMeta {
                term_names: all_names,
                term_labels,
                beta: fit.beta,
                v_mat: fit.v_mat,
                strata_vars,
                shared_var,
                tvc_vars,
                tvc_names,
                texp,
                offset_var,
                ties: eff_ties,
                vce_kind,
                cluster_var: eff_cluster_var,
                n_clusters,
                theta: fit.theta,
                theta_se: fit.theta_se,
                ll_nonfrailty: fit.ll_nonfrailty,
                n_obs: obs.len(),
                n_fail,
                n_sub: subj_set.len(),
                n_groups: sh_ng,
                risk,
                log_lik: fit.ll,
                ll_0: fit.ll_0,
                chi2: fit.chi2,
                p_chi2: fit.p_chi2,
                is_wald: fit.is_wald,
                nohr,
                sample_mask,
                base_surv: post.base_surv,
                base_chaz: post.base_chaz,
                base_hc: post.base_hc,
                xb: post.xb,
                stdp: post.stdp,
                mgale: post.mgale,
                csnell: post.csnell,
                deviance: post.deviance,
                log_frailty: post.log_frailty,
                scores: post.scores,
                dfbeta: post.dfbeta,
                ldisplace: post.ldisplace,
                lmax: post.lmax,
                schoenfeld: post.schoenfeld,
                scaledsch: post.scaledsch,
                mean_x,
                strata_keys,
                base_curve_t: post.base_curve_t,
                base_curve_h: post.base_curve_h,
                base_curve_s: post.base_curve_s,
                event_t: post.event_t,
                event_h: post.event_h,
                event_stratum: post.event_stratum,
                row_stratum,
            }
        };

        // Store e() results
        self.clear_xt_est_state();
        self.e_results.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("stcox".to_string()));
        self.e_results
            .insert("cmd2".to_string(), Cell::String("stcox".to_string()));
        self.e_results
            .insert("ties".to_string(), Cell::String(meta.ties.clone()));
        self.e_results
            .insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        self.e_results
            .insert("N_sub".to_string(), Cell::Number(meta.n_sub as f64));
        self.e_results
            .insert("N_fail".to_string(), Cell::Number(meta.n_fail as f64));
        self.e_results
            .insert("risk".to_string(), Cell::Number(meta.risk));
        self.e_results
            .insert("ll".to_string(), Cell::Number(meta.log_lik));
        self.e_results
            .insert("ll_0".to_string(), Cell::Number(meta.ll_0));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(meta.chi2));
        self.e_results
            .insert("p".to_string(), Cell::Number(meta.p_chi2));
        self.e_results
            .insert("df_m".to_string(), Cell::Number(meta.term_names.len() as f64));
        if let Some(th) = meta.theta {
            self.e_results.insert("theta".to_string(), Cell::Number(th));
        }
        if let Some(se) = meta.theta_se {
            self.e_results
                .insert("se_theta".to_string(), Cell::Number(se));
        }
        let mut bmap = std::collections::HashMap::new();
        let mut semap = std::collections::HashMap::new();
        for (i, nm) in meta.term_names.iter().enumerate() {
            bmap.insert(nm.clone(), meta.beta[i]);
            let se = if i < meta.v_mat.len() {
                meta.v_mat[i][i].max(0.0).sqrt()
            } else {
                f64::NAN
            };
            semap.insert(nm.clone(), se);
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(meta.sample_mask.clone());
        store_st_bv(self, &meta.term_names, &meta.beta, &meta.v_mat);
        let t_col_idx = self
            .dataset
            .as_ref()
            .and_then(|d| d.variable_index("_t"))
            .unwrap_or(0);
        let ses: Vec<f64> = (0..meta.beta.len())
            .map(|i| {
                if i < meta.v_mat.len() {
                    meta.v_mat[i][i].max(0.0).sqrt()
                } else {
                    f64::NAN
                }
            })
            .collect();
        let vce_m = match meta.vce_kind.as_str() {
            "robust" => crate::regression::VceMode::Robust,
            "cluster" => crate::regression::VceMode::Cluster(
                meta.cluster_var.clone().unwrap_or_default(),
            ),
            _ => crate::regression::VceMode::Oim,
        };
        let fitted = crate::regression::FittedRegression {
            kind: crate::regression::ModelKind::Stcox,
            depvar_col: t_col_idx,
            depvar_name: "_t".to_string(),
            term_names: meta.term_names.clone(),
            terms: Vec::new(),
            coefs: meta.beta.clone(),
            ses,
            vcov: meta.v_mat.clone(),
            noconstant: true,
            sample_mask: meta.sample_mask.clone(),
            n_obs: meta.n_obs,
            df_m: meta.term_names.len(),
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(meta.log_lik),
            ll_0: Some(meta.ll_0),
            chi2: Some(meta.chi2),
            r2_p: None,
            rank: meta.term_names.len(),
            vce: vce_m,
            n_clust: meta.n_clusters,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: self.e_results.clone(),
        };
        self.last_regression = Some(fitted);
        self.last_me = None;
        if !quiet {
            print_cox_table(&meta, self.level, meta.nohr, meta.shared_var.as_deref());
        }
        self.last_st_model = Some(StModelState::Stcox(meta));
        Ok(())
    }

    /// Predict handler for `stcox`.
    pub(in crate::interpreter) fn exec_stcox_predict(
        &mut self,
        meta: &StcoxMeta,
        rest: &str,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let toks = split_names(var_part.trim());
        let (vtype, stub_raw) = if toks.len() >= 2
            && matches!(
                toks[0].to_ascii_lowercase().as_str(),
                "double" | "float" | "long" | "int" | "byte"
            )
        {
            (
                if toks[0].eq_ignore_ascii_case("double") {
                    VariableType::Double
                } else {
                    VariableType::Float
                },
                toks[1..].join(" "),
            )
        } else {
            (VariableType::Float, toks.join(" "))
        };

        let mut stat = "hr".to_string();
        let mut partial = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "hr" | "xb" | "stdp" | "basesurv" | "basechazard" | "basehc" | "mgale"
                | "csnell" | "deviance" | "ldisplace" | "lmax" | "effects" | "dfbeta"
                | "schoenfeld" | "scaledsch" | "scores" | "esr" => stat = low,
                "partial" => partial = true,
                "nooffset" => {}
                _ => {
                    if let Some(base) = low.strip_prefix("dfbeta") {
                        let _ = base;
                        stat = "dfbeta".to_string();
                    }
                }
            }
        }

        if !meta.tvc_vars.is_empty()
            && matches!(
                stat.as_str(),
                "mgale" | "csnell" | "deviance" | "basesurv" | "basechazard" | "basehc" | "dfbeta" | "ldisplace" | "lmax"
            )
        {
            return Err(rc_err(
                198,
                format!("option {stat} not allowed after estimation with tvc()"),
            ));
        }

        let mask = {
            let ds_ref = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            if qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
                meta.sample_mask.clone()
            } else {
                let qmask = self.selected_mask(ds_ref, &qualifiers)?;
                qmask
                    .into_iter()
                    .zip(meta.sample_mask.iter())
                    .map(|(a, &b)| a && b)
                    .collect()
            }
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let n = ds.row_count();

        let is_multi = matches!(stat.as_str(), "dfbeta" | "schoenfeld" | "scaledsch" | "scores" | "esr");
        if is_multi {
            let src = match stat.as_str() {
                "dfbeta" => &meta.dfbeta,
                "schoenfeld" => &meta.schoenfeld,
                "scaledsch" => &meta.scaledsch,
                _ => &meta.scores,
            };
            let names = expand_wild_stub(&stub_raw, src.len());
            for (j, col_vals) in src.iter().enumerate() {
                let mut cells = Vec::with_capacity(n);
                let mut miss = 0usize;
                for r in 0..n {
                    let v = col_vals[r];
                    if mask[r] && v.is_finite() {
                        cells.push(Cell::Number(v));
                    } else {
                        cells.push(Cell::Missing);
                        miss += 1;
                    }
                }
                let _ = ds.drop_variable(&names[j]);
                ds.add_variable(names[j].clone(), vtype, cells)?;
                if miss > 0 {
                    println!("({miss} missing values generated)");
                }
            }
            return Ok(());
        }

        let newvar = stub_raw.split_whitespace().next().unwrap_or("").to_string();
        if newvar.is_empty() {
            return Err(rc_err(198, "predict requires a new variable name"));
        }
        let id_col = st_id_col(ds);
        let d_col = ds.variable_index("_d");
        let t_col = ds.variable_index("_t");
        // Precompute subject-level aggregates when id() is set and `partial` is NOT specified
        let mut subj_ld: Vec<f64> = vec![f64::NAN; n];
        let mut subj_lmax: Vec<f64> = vec![f64::NAN; n];
        let mut subj_dev: Vec<f64> = vec![f64::NAN; n];
        if !partial {
            if let Some(ic) = id_col {
                if matches!(stat.as_str(), "ldisplace" | "lmax" | "deviance") {
                    let p = meta.v_mat.len();
                    let mut last_row: std::collections::BTreeMap<String, (f64, usize)> =
                        std::collections::BTreeMap::new();
                    let mut sum_sc: std::collections::BTreeMap<String, Vec<f64>> =
                        std::collections::BTreeMap::new();
                    let mut sum_mg: std::collections::BTreeMap<String, f64> =
                        std::collections::BTreeMap::new();
                    let mut sum_d: std::collections::BTreeMap<String, f64> =
                        std::collections::BTreeMap::new();
                    for r in 0..n {
                        if !mask[r] {
                            continue;
                        }
                        let key = cell_key(&ds.rows[r][ic]);
                        let t_val = t_col
                            .and_then(|tc| ds.rows[r][tc].as_number())
                            .unwrap_or(r as f64);
                        last_row
                            .entry(key.clone())
                            .and_modify(|e| {
                                if t_val >= e.0 - 1e-12 {
                                    *e = (t_val, r);
                                }
                            })
                            .or_insert((t_val, r));
                        let sc = sum_sc.entry(key.clone()).or_insert_with(|| vec![0.0_f64; p]);
                        for j in 0..p {
                            if j < meta.scores.len() && meta.scores[j][r].is_finite() {
                                sc[j] += meta.scores[j][r];
                            }
                        }
                        let mg = if meta.mgale[r].is_finite() { meta.mgale[r] } else { 0.0 };
                        let dv = d_col
                            .and_then(|dc| ds.rows[r][dc].as_number())
                            .unwrap_or(0.0);
                        *sum_mg.entry(key.clone()).or_insert(0.0) += mg;
                        *sum_d.entry(key).or_insert(0.0) += dv;
                    }
                    let keys: Vec<String> = last_row.keys().cloned().collect();
                    let mut mat_scores: Vec<Vec<f64>> = Vec::with_capacity(keys.len());
                    for k in &keys {
                        let r_last = last_row[k].1;
                        let sc = &sum_sc[k];
                        let mut ld = 0.0_f64;
                        for j in 0..p {
                            for l in 0..p {
                                ld += sc[j] * meta.v_mat[j][l] * sc[l];
                            }
                        }
                        subj_ld[r_last] = ld.max(0.0);
                        mat_scores.push(sc.clone());
                        let mg_g = sum_mg[k];
                        let d_g = sum_d[k];
                        let inside = -2.0
                            * (mg_g
                                + if d_g > 0.0 {
                                    d_g * (d_g - mg_g).max(1e-300).ln()
                                } else {
                                    0.0
                                });
                        let sign = if mg_g >= 0.0 { 1.0 } else { -1.0 };
                        subj_dev[r_last] = sign * inside.max(0.0).sqrt();
                    }
                    if stat == "lmax" {
                        let lv = crate::st::cox::compute_lmax_from_scores(&mat_scores, &meta.v_mat);
                        for (i, k) in keys.iter().enumerate() {
                            subj_lmax[last_row[k].1] = lv[i];
                        }
                    }
                }
            }
        }
        let mut cells = Vec::with_capacity(n);
        let mut miss = 0usize;
        for r in 0..n {
            if !mask[r] {
                cells.push(Cell::Missing);
                miss += 1;
                continue;
            }
            let val = match stat.as_str() {
                "hr" => meta.xb[r].exp(),
                "xb" => meta.xb[r],
                "stdp" => meta.stdp[r],
                "basesurv" => meta.base_surv[r],
                "basechazard" => meta.base_chaz[r],
                "basehc" => meta.base_hc[r],
                "mgale" => meta.mgale[r],
                "csnell" => meta.csnell[r],
                "deviance" => {
                    if !partial && id_col.is_some() {
                        subj_dev[r]
                    } else {
                        meta.deviance[r]
                    }
                }
                "ldisplace" => {
                    if !partial && id_col.is_some() {
                        subj_ld[r]
                    } else {
                        meta.ldisplace[r]
                    }
                }
                "lmax" => {
                    if !partial && id_col.is_some() {
                        subj_lmax[r]
                    } else {
                        meta.lmax[r]
                    }
                }
                "effects" => meta.log_frailty[r],
                _ => meta.xb[r].exp(),
            };
            if val.is_finite() {
                cells.push(Cell::Number(val));
            } else {
                cells.push(Cell::Missing);
                miss += 1;
            }
        }
        let _ = ds.drop_variable(&newvar);
        ds.add_variable(newvar, vtype, cells)?;
        if miss > 0 {
            println!("({miss} missing values generated)");
        }
        Ok(())
    }

    /// Grambsch–Therneau `estat phtest` backed by `StcoxMeta`.
    pub(in crate::interpreter) fn exec_estat_phtest_v2(
        &mut self,
        meta: &StcoxMeta,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut detail = false;
        let mut mode = "time";
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "detail" | "d" => detail = true,
                "rank" => mode = "rank",
                "km" => mode = "km",
                "log" => mode = "log",
                _ => {}
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let t_col = ds.column_index("_t")?;
        let p = meta.term_names.len();
        let mut t_fail = Vec::new();
        let mut sch_cols = vec![Vec::new(); p];
        for r in 0..ds.row_count() {
            if meta.sample_mask[r] && p > 0 && meta.schoenfeld[0][r].is_finite() {
                if let Some(t) = ds.rows[r][t_col].as_number() {
                    t_fail.push(t);
                    for j in 0..p {
                        sch_cols[j].push(meta.schoenfeld[j][r]);
                    }
                }
            }
        }
        let (rows, g_chi2, g_df, g_p) = compute_phtest(&t_fail, &sch_cols, &meta.v_mat, mode);
        self.r_results.clear();
        self.r_results
            .insert("chi2".to_string(), Cell::Number(g_chi2));
        self.r_results
            .insert("df".to_string(), Cell::Number(g_df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(g_p));
        if !quiet {
            let tf_lbl = match mode {
                "rank" => "Rank",
                "km" => "KM",
                "log" => "Log(analysis time)",
                _ => "Analysis time",
            };
            println!("Test of proportional-hazards assumption");
            println!();
            println!("Time function: {tf_lbl}");
            println!("{}", "-".repeat(52));
            println!(
                "{:>14} | {:>10} {:>8} {:>4} {:>10}",
                "", "rho", "chi2", "df", "Prob>chi2"
            );
            println!("{}+{}", "-".repeat(15), "-".repeat(36));
            if detail {
                for (j, (rho, chi2, df, pv)) in rows.iter().enumerate() {
                    println!(
                        "{:>14} | {:>10.5} {:>8.2} {:>4} {:>10.4}",
                        meta.term_names[j], rho, chi2, df, pv
                    );
                }
                println!("{}+{}", "-".repeat(15), "-".repeat(36));
            }
            println!(
                "{:>14} | {:>10} {:>8.2} {:>4} {:>10.4}",
                "Global test", "", g_chi2, g_df, g_p
            );
            println!("{}", "-".repeat(52));
        }
        Ok(())
    }

    /// `estat concordance` (`gheller` for Gonen & Heller's K; default Harrell's C).
    pub(in crate::interpreter) fn exec_estat_concordance(
        &mut self,
        meta: &StcoxMeta,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut gheller = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("gheller") {
                gheller = true;
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let t_col = ds.column_index("_t")?;
        let d_col = ds.column_index("_d")?;
        let mut ts = Vec::new();
        let mut ds_b = Vec::new();
        let mut xbs = Vec::new();
        for r in 0..ds.row_count() {
            if !meta.sample_mask[r] {
                continue;
            }
            if let Some(t) = ds.rows[r][t_col].as_number() {
                ts.push(t);
                ds_b.push(ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0);
                xbs.push(meta.xb[r]);
            }
        }
        self.r_results.clear();
        if gheller {
            let (n, k, sd) = compute_gonen_heller_k(&xbs);
            self.r_results.insert("N".to_string(), Cell::Number(n as f64));
            self.r_results.insert("K".to_string(), Cell::Number(k));
            self.r_results.insert("D".to_string(), Cell::Number(sd));
            if !quiet {
                println!("Gonen and Heller's K concordance statistic");
                println!("  Number of subjects (N) = {n}");
                println!("  Gonen and Heller's K   = {k:.4}");
                println!("  Somers' D              = {sd:.4}");
            }
        } else {
            let (n, np, nc, _nd, nt, c, sd) = compute_harrell_c(&ts, &ds_b, &xbs);
            self.r_results.insert("N".to_string(), Cell::Number(n as f64));
            self.r_results.insert("n_P".to_string(), Cell::Number(np as f64));
            self.r_results.insert("n_C".to_string(), Cell::Number(nc as f64));
            self.r_results.insert("n_T".to_string(), Cell::Number(nt as f64));
            self.r_results.insert("C".to_string(), Cell::Number(c));
            self.r_results.insert("D".to_string(), Cell::Number(sd));
            if !quiet {
                println!("Harrell's C concordance statistic");
                println!("  Number of subjects (N)                = {n}");
                println!("  Number of comparison pairs (P)        = {np}");
                println!("  Number of orderings as expected (E)   = {nc}");
                println!("  Number of tied predictions (T)        = {nt}");
                println!("  Harrell's C = (E + T/2) / P           = {c:.4}");
                println!("  Somers' D                             = {sd:.4}");
            }
        }
        Ok(())
    }

    /// Helper used by `sts test ..., cox` to print the full Stata Cox test table.
    pub(in crate::interpreter) fn exec_sts_test_cox_table(
        &self,
        group_var: &str,
        strata_vars: &[String],
        mask: &[bool],
        quiet: bool,
    ) -> Result<(f64, usize, f64), String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let obs_s = extract_surv_obs(ds, mask)?;
        let g_col = ds.column_index(group_var)?;
        let st_cols: Vec<usize> = strata_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;
        let settings = StSettings::read(ds);
        let is_pw = settings
            .as_ref()
            .and_then(|s| s.weight_type.as_deref())
            == Some("pweight");
        let id_col = st_id_col(ds);

        let mut g_keys: Vec<String> = obs_s
            .iter()
            .map(|o| fmt_cell_labeled(ds, g_col, &ds.rows[o.row_idx][g_col]))
            .collect();
        let mut uniq = g_keys.clone();
        uniq.sort();
        uniq.dedup();
        if uniq.len() < 2 {
            return Err(rc_err(459, "sts test requires at least 2 groups"));
        }
        let k = uniq.len();
        let p = k - 1;
        let g_idx_map: BTreeMap<&str, usize> = uniq
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();
        let mut st_map: BTreeMap<String, usize> = BTreeMap::new();
        let mut cobs = Vec::with_capacity(obs_s.len());
        let mut obs_cnt = vec![0.0_f64; k];
        for (idx, o) in obs_s.iter().enumerate() {
            let g = *g_idx_map.get(g_keys[idx].as_str()).unwrap();
            if o.d {
                obs_cnt[g] += o.w;
            }
            let mut x = vec![0.0_f64; p];
            if g > 0 {
                x[g - 1] = 1.0;
            }
            let stk = if st_cols.is_empty() {
                "all".to_string()
            } else {
                st_cols
                    .iter()
                    .map(|&c| cell_key(&ds.rows[o.row_idx][c]))
                    .collect::<Vec<_>>()
                    .join("|")
            };
            let nst = st_map.len();
            let st_i = *st_map.entry(stk).or_insert(nst);
            let cl_k = match id_col {
                Some(ic) => cell_key(&ds.rows[o.row_idx][ic]),
                None => o.row_idx.to_string(),
            };
            cobs.push(CoxObs {
                row_idx: o.row_idx,
                id_key: o.id_key.clone(),
                stratum: st_i,
                cluster_key: cl_k,
                shared_idx: None,
                t0: o.t0,
                t: o.t,
                d: o.d,
                w: o.w,
                x_main: x,
                x_tvc_base: Vec::new(),
                offset: 0.0,
            });
        }
        let vce = if is_pw { "robust" } else { "oim" };
        let fit = fit_stcox_full(&cobs, p, 0, CoxTies::Breslow, None, vce, None)?;
        let chi2 = if is_pw {
            solve_linear_system(&fit.v_mat, &fit.beta)
                .map(|vb| fit.beta.iter().zip(vb.iter()).map(|(a, b)| a * b).sum::<f64>().max(0.0))
                .unwrap_or(fit.chi2)
        } else {
            (2.0 * (fit.ll - fit.ll_0)).max(0.0)
        };
        let p_val = chi2_sf(chi2, p as f64);

        // Expected events per group (Mantel-Haenszel under null)
        let st_keys: Vec<String> = (0..obs_s.len())
            .map(|i| cobs[i].stratum.to_string())
            .collect();
        let lr = crate::st::nonparam::compute_sts_test(
            &obs_s,
            &g_keys,
            &st_keys,
            &crate::st::nonparam::StsTestWeight::Logrank,
            false,
            false,
        )?;
        let total_d: f64 = lr.exp_events.iter().sum();
        let mut b_full = vec![0.0_f64; k];
        b_full[1..k].copy_from_slice(&fit.beta[..(k - 1)]);
        let k_shift: f64 = if total_d > 0.0 {
            (0..k).map(|j| lr.exp_events[j] * b_full[j]).sum::<f64>() / total_d
        } else {
            0.0
        };
        if !quiet {
            println!("Equality of survivor functions");
            println!("Cox regression-based test");
            println!(
                "{:>12}   {:>10}  {:>10}  {:>10}",
                group_var, "Observed", "Expected", "Relative"
            );
            println!(
                "{:>12}   {:>10}  {:>10}  {:>10}",
                "", "events", "events", "hazard"
            );
            for (j, gk) in uniq.iter().enumerate() {
                let rh = (b_full[j] - k_shift).exp();
                let obs_s = if is_pw {
                    format!("{:>10.2}", obs_cnt[j])
                } else {
                    format!("{:>10.0}", obs_cnt[j])
                };
                println!("{gk:>12}   {obs_s}  {:>10.2}  {:>10.4}", lr.exp_events[j], rh);
            }
            let tot_s = if is_pw {
                format!("{:>10.2}", total_d)
            } else {
                format!("{:>10.0}", total_d)
            };
            println!("{:>12}   {tot_s}  {:>10.2}  {:>10.4}", "Total", total_d, 1.0);
            let test_lbl = if is_pw { "Wald" } else { "LR" };
            println!("  {test_lbl} chi2({p}) = {chi2:.2}");
            println!("  Pr>chi2      = {p_val:.4}");
            println!("Note: Reporting {test_lbl} model test from Cox regression on {group_var}.");
        }
        let _ = &mut g_keys;
        Ok((chi2, p, p_val))
    }
}
